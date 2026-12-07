using System;
using System.Collections.Generic;
using System.Drawing;
using System.Linq;
using Pica.Native;
using Grasshopper;
using Grasshopper.Kernel;
using Grasshopper.Kernel.Data;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// Hatch Region along given fill lines: cuts a closed region into cells, each a run of the lines
/// one zig-zag walks, and joins each cell's lines into one polyline. No order between cells and
/// no travel: that is <see cref="PlanCoverageAlongComponent"/>.
/// </summary>
public sealed class HatchAlongComponent : GH_Component, IGH_VariableParameterComponent
{
    // Contract: never change. Saved .gh files find this component by it.
    private static readonly Guid Id = new("eed2d78f-44c0-42d6-b33f-5a733f42aee9");

    // Hidden until added with ⊕, after the five always shown.
    private static readonly OptionalInputs Extra = new(5, CoverageInputs.ChordParam);

    public HatchAlongComponent()
        : base("Hatch Along", "HatchAl",
               "Cuts a closed region into cells along given fill curves, and joins each cell's lines " +
               "into one zig-zag polyline.",
               "Pica", "Division")
    {
    }

    public override Guid ComponentGuid => Id;
    public override GH_Exposure Exposure => GH_Exposure.tertiary;
    protected override Bitmap Icon => Icons.HatchRegion;

    // Contract: Grasshopper saves wires by port index. New ports go at the end, never in between.
    protected override void RegisterInputParams(GH_InputParamManager p)
    {
        p.AddCurveParameter("Curves", "C", AlongInputs.CurvesHelp, GH_ParamAccess.list);
        p.AddCurveParameter("Fill Curves", "FC", AlongInputs.FillCurvesHelp, GH_ParamAccess.list);
        p.AddNumberParameter("Reach", "R", AlongInputs.ReachHelp, GH_ParamAccess.item, 0.0);
        p.AddIntegerParameter("Direction", "D",
            "How each cell's polyline is walked. 0 from the start of the cell's first line, 1 that " +
            "reversed, 2 from the end of its first line, 3 that reversed. First is in Fill Curves order; " +
            "each line is pointed so that the next is on its left.", GH_ParamAccess.item, 0);
        p.AddPlaneParameter("Plane", "Pl", "Working plane.", GH_ParamAccess.item, Plane.WorldXY);
        // Chord Tolerance follows, hidden until added: see Extra.

        p[0].Optional = true;
        p[1].Optional = true;
    }

    protected override void RegisterOutputParams(GH_OutputParamManager p)
    {
        p.AddCurveParameter("Cells", "C", "One closed polyline per cell.", GH_ParamAccess.list);
        p.AddCurveParameter("Lines", "L",
            "The lines as laid, branch i for cell i, in Fill Curves order, each pointed so that the next " +
            "is on its left.", GH_ParamAccess.tree);
        p.AddCurveParameter("Paths", "P", "One polyline per cell: its lines joined in a zig-zag, walked per D.",
            GH_ParamAccess.list);
    }

    bool IGH_VariableParameterComponent.CanInsertParameter(GH_ParameterSide side, int index) => Extra.CanInsert(this, side, index);
    bool IGH_VariableParameterComponent.CanRemoveParameter(GH_ParameterSide side, int index) => Extra.CanRemove(this, side, index);
    IGH_Param IGH_VariableParameterComponent.CreateParameter(GH_ParameterSide side, int index) => Extra.Create(index);
    bool IGH_VariableParameterComponent.DestroyParameter(GH_ParameterSide side, int index) => true;
    void IGH_VariableParameterComponent.VariableParameterMaintenance() { }

    protected override void SolveInstance(IGH_DataAccess da)
    {
        if (!NativeLibraryLoader.TryEnsureLoaded(out string loadError))
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Error, loadError);
            return;
        }

        int direction = 0;
        da.GetData(3, ref direction);
        if (direction < 0 || direction > 3)
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Error, "Direction must be 0, 1, 2 or 3.");
            return;
        }

        AlongInputs? input = AlongInputs.Read(this, da, startIndex: -1, planeIndex: 4);
        if (input == null)
            return;

        CoverageCore.Hatch hatch;
        try
        {
            hatch = CoverageCore.HatchAlong(input.Rings, input.Lines, input.Reach);
        }
        catch (Exception e) when (e is DllNotFoundException or EntryPointNotFoundException or BadImageFormatException)
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Error, Messages.LoadFailedPrefix + e.Message);
            return;
        }
        catch (Exception e) when (e is ArgumentException or InvalidOperationException)
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Error, e.Message);
            return;
        }

        Plane plane = input.Plane;
        Point3d At(Point2d q) => plane.PointAt(q.X, q.Y);

        // A cell no line crosses comes back as two points or more, closed here; one of no area
        // (a lone line through a hole) is still a closed polyline, out and back.
        var cells = new List<Curve>();
        foreach (Point2d[] outline in hatch.Cells)
        {
            var pts = outline.Select(At).ToList();
            pts.Add(pts[0]);
            cells.Add(new PolylineCurve(pts));
        }

        var lines = new DataTree<Curve>();
        var paths = new List<Curve?>();
        for (int c = 0; c < hatch.Lines.Count; c++)
        {
            var branch = new GH_Path(c);
            lines.EnsurePath(branch);
            foreach (Point2d[] line in hatch.Lines[c])
                lines.Add(new PolylineCurve(line.Select(At)), branch);
            Point2d[] walk = hatch.Walks[c][direction];
            paths.Add(walk.Length > 1 ? new PolylineCurve(walk.Select(At)) : null);
        }

        da.SetDataList(0, cells);
        da.SetDataTree(1, lines);
        da.SetDataList(2, paths);
    }
}
