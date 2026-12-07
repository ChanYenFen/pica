using System.Collections.Generic;
using Pica.Native;
using Grasshopper.Kernel;
using Grasshopper.Kernel.Types;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// The inputs the three along components share: Curves, Fill Curves and Reach first, in that
/// order, then Start where there is one, then Plane; Kicks and Chord Tolerance hidden.
/// </summary>
internal sealed class AlongInputs
{
    private AlongInputs(List<Point2d[]> rings, List<Point2d[]> lines)
    {
        Rings = rings;
        Lines = lines;
    }

    public List<Point2d[]> Rings { get; }

    /// <summary>The fill lines in the plane, in the order given.</summary>
    public List<Point2d[]> Lines { get; }
    public Plane Plane { get; private init; }
    public double Reach { get; private init; }

    /// <summary>In the plane's coordinates; null when unconnected, invalid, or not an input.</summary>
    public Point2d? Start { get; private init; }
    public int Kicks { get; private init; }

    // The first three inputs' descriptions; each component registers them itself, as
    // GH_InputParamManager is not reachable from here.
    public const string CurvesHelp = "Closed curves: the outer boundary and any holes, one region.";
    public const string FillCurvesHelp =
        "Open curves to fill along, in order from one side of the region to the other: each is laid " +
        "whole where it crosses the region, and the next in the list is joined to it by a zig-zag. " +
        "They may bend, but must not cross inside the region.";
    public const string ReachHelp =
        "How far an end that stops inside the region is carried straight on to the boundary. " +
        "0: every end must lie on or beyond the boundary.";

    /// <summary>Null when there is nothing to compute; the component says why.</summary>
    /// <param name="startIndex">The Start input's index, or -1 when there is none.</param>
    /// <param name="planeIndex">The Plane input's index.</param>
    public static AlongInputs? Read(GH_Component c, IGH_DataAccess da, int startIndex, int planeIndex)
    {
        var curves = new List<Curve?>();
        if (!da.GetDataList(0, curves) || curves.Count == 0)
        {
            c.AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, "No curves to cover.");
            return null;
        }
        var fillCurves = new List<Curve?>();
        if (!da.GetDataList(1, fillCurves) || fillCurves.Count == 0)
        {
            c.AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, "No fill curves to fill along.");
            return null;
        }
        double reach = 0.0;
        da.GetData(2, ref reach);
        // Read as GH_Point: a missing point must not arrive as the origin.
        GH_Point? startIn = null;
        if (startIndex >= 0)
            da.GetData(startIndex, ref startIn);
        Plane plane = Plane.WorldXY;
        da.GetData(planeIndex, ref plane);

        List<Point2d[]>? rings = CoverageInputs.ReadRings(c, da, curves, plane);
        if (rings == null)
            return null;
        List<Point2d[]>? lines = CoverageInputs.ReadLines(c, da, fillCurves, plane);
        if (lines == null)
            return null;

        Point2d? start = null;
        if (startIn != null && startIn.Value.IsValid)
        {
            Point3d s = plane.RemapToPlaneSpace(startIn.Value, out Point3d local) ? local : startIn.Value;
            start = new Point2d(s.X, s.Y);
        }

        return new AlongInputs(rings, lines)
        {
            Plane = plane,
            Reach = reach,
            Start = start,
            Kicks = CoverageInputs.ReadKicks(c, da),
        };
    }
}
