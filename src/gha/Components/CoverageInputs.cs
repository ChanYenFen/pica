using System.Collections.Generic;
using Pica.Native;
using Grasshopper.Kernel;
using Grasshopper.Kernel.Parameters;
using Grasshopper.Kernel.Types;
using Rhino;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// The inputs Plan Coverage and Plan Coverage Outside share: their first seven, in the same
/// order, and the hidden two. Hatch Region shares the ring reading, and the along components
/// (<see cref="AlongInputs"/>) the ring and line reading and the hidden two.
/// </summary>
internal sealed class CoverageInputs
{
    private const string KicksName = "Kicks", ChordName = "Chord Tolerance";

    private CoverageInputs(List<Point2d[]> rings) => Rings = rings;

    public List<Point2d[]> Rings { get; }
    public Plane Plane { get; private init; }
    public double Spacing { get; private init; }
    public double Angle { get; private init; }  // radians
    public double Phase { get; private init; }
    public int Link { get; private init; }

    /// <summary>In the plane's coordinates; null when unconnected or invalid.</summary>
    public Point2d? Start { get; private init; }
    public int Kicks { get; private init; }

    /// <summary>For <see cref="OptionalInputs"/>: the hidden Kicks input.</summary>
    public static IGH_Param KicksParam()
        => OptionalInputs.Optional<Param_Integer>(KicksName, "K",
            "Restarts of the search from a shaken copy of its best order. 0 when absent. Each costs " +
            "about one more search; 20 found the best order on every small shape measured.");

    /// <summary>For <see cref="OptionalInputs"/>: the hidden Chord Tolerance input.</summary>
    public static IGH_Param ChordParam()
        => OptionalInputs.Optional<Param_Number>(ChordName, "Ct",
            "How far a curve may be straightened when it is flattened. Absent or 0, the document's tolerance.");

    /// <summary>Null when there is nothing to compute; the component says why.</summary>
    public static CoverageInputs? Read(GH_Component c, IGH_DataAccess da)
    {
        var curves = new List<Curve?>();
        if (!da.GetDataList(0, curves) || curves.Count == 0)
        {
            c.AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, "No curves to cover.");
            return null;
        }
        double spacing = 0.0, angle = 0.0, phase = 0.0;
        int link = 0;
        Plane plane = Plane.WorldXY;
        if (!da.GetData(1, ref spacing))
        {
            c.AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, Messages.NotConnected("Spacing"));
            return null;
        }
        da.GetData(2, ref angle);
        da.GetData(3, ref phase);
        da.GetData(4, ref link);
        // Read as GH_Point: a missing point must not arrive as the origin.
        GH_Point? startIn = null;
        da.GetData(5, ref startIn);
        da.GetData(6, ref plane);

        List<Point2d[]>? rings = ReadRings(c, da, curves, plane);
        if (rings == null)
            return null;

        Point2d? start = null;
        if (startIn != null && startIn.Value.IsValid)
        {
            Point3d s = plane.RemapToPlaneSpace(startIn.Value, out Point3d local) ? local : startIn.Value;
            start = new Point2d(s.X, s.Y);
        }

        return new CoverageInputs(rings)
        {
            Plane = plane,
            Spacing = spacing,
            Angle = RhinoMath.ToRadians(angle),
            Phase = phase,
            Link = link,
            Start = start,
            Kicks = OptionalInputs.Read(c, da, KicksName, 0),
        };
    }

    /// <summary>
    /// The region's rings in the plane, flattened by the hidden Chord Tolerance. One region is
    /// one input: a bad ring refuses the whole of it, with an error on the component.
    /// </summary>
    public static List<Point2d[]>? ReadRings(GH_Component c, IGH_DataAccess da,
                                             IReadOnlyList<Curve?> curves, Plane plane)
    {
        double chordTol = OptionalInputs.Read(c, da, ChordName, 0.0);
        if (!ChordTolerance.TryResolve(c, ref chordTol))
            return null;

        List<Point2d[]>? rings = CoverageCore.Rings(curves, plane, chordTol, out var rejected);
        if (rings == null)
            c.AddRuntimeMessage(GH_RuntimeMessageLevel.Error, Messages.BadRings(rejected));
        return rings;
    }

    /// <summary>
    /// Fill lines in the plane, in the order given, flattened by the hidden Chord Tolerance. Their
    /// order is their meaning: a bad one refuses them all, with an error on the component.
    /// </summary>
    public static List<Point2d[]>? ReadLines(GH_Component c, IGH_DataAccess da,
                                             IReadOnlyList<Curve?> curves, Plane plane)
    {
        double chordTol = OptionalInputs.Read(c, da, ChordName, 0.0);
        if (!ChordTolerance.TryResolve(c, ref chordTol))
            return null;

        List<Point2d[]>? lines = CoverageCore.Lines(curves, plane, chordTol, out var rejected);
        if (lines == null)
            c.AddRuntimeMessage(GH_RuntimeMessageLevel.Error, Messages.BadLines(rejected));
        return lines;
    }

    /// <summary>The hidden Kicks input: 0 when absent.</summary>
    public static int ReadKicks(GH_Component c, IGH_DataAccess da) => OptionalInputs.Read(c, da, KicksName, 0);
}
