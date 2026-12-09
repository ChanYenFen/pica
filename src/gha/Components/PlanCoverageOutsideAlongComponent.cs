using System;
using System.Drawing;
using Pica.Native;
using Grasshopper.Kernel;
using Rhino;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// Plan Coverage Outside along given fill lines: every travel outside the region, at least a
/// clearance from it. With no sweep direction, each travel leaves a fill straight on from the
/// last segment of its last line, and comes into the next fill along its first.
/// </summary>
public sealed class PlanCoverageOutsideAlongComponent : GH_Component, IGH_VariableParameterComponent
{
    // Contract: never change. Saved .gh files find this component by it.
    private static readonly Guid Id = new("66014135-8b81-48ec-b26e-e4fac1c64784");

    // Hidden until added with ⊕, in this order after the seven always shown.
    private static readonly OptionalInputs Extra = new(7, CoverageInputs.KicksParam, CoverageInputs.ChordParam);

    public PlanCoverageOutsideAlongComponent()
        : base("Plan Coverage Outside Along", "CoverOutAl",
               "One continuous path over a closed region, along given fill curves: cells in order, each " +
               "walked one of four ways, joined by travels that run outside the region, clear of it.",
               "Pica", "Path")
    {
    }

    public override Guid ComponentGuid => Id;
    public override GH_Exposure Exposure => GH_Exposure.secondary;
    protected override Bitmap Icon => Icons.PlanCoverageOutsideAlong;

    // Contract: Grasshopper saves wires by port index. New ports go at the end, never in between.
    // The first five are Plan Coverage Along's, in its order.
    protected override void RegisterInputParams(GH_InputParamManager p)
    {
        p.AddCurveParameter("Curves", "C", AlongInputs.CurvesHelp, GH_ParamAccess.list);
        p.AddCurveParameter("Fill Curves", "FC", AlongInputs.FillCurvesHelp, GH_ParamAccess.list);
        p.AddNumberParameter("Reach", "R", AlongInputs.ReachHelp, GH_ParamAccess.item, 0.0);
        p.AddPointParameter("Start", "St",
            "Where the path starts: outside the region, not in a hole, at least the clearance from it. " +
            "Unconnected, the plane's origin.", GH_ParamAccess.item);
        p.AddPlaneParameter("Plane", "Pl", "Working plane.", GH_ParamAccess.item, Plane.WorldXY);
        p.AddNumberParameter("Clearance", "Cl",
            "How far from the region every travel keeps. Greater than 0. A hole or gap narrower than " +
            "twice this has no room for travel.", GH_ParamAccess.item);
        p.AddNumberParameter("Extend Angle", "EA",
            "Degrees, between -90 and 90. Turns each travel's way out of a fill and into the next about " +
            "the end of the line, away from the cell's other lines. One that would then cross the region " +
            "goes straight.", GH_ParamAccess.item, 0.0);
        // Kicks and Chord Tolerance follow, hidden until added: see Extra.

        p[0].Optional = true;
        p[1].Optional = true;
        p[3].Optional = true;
        p[5].Optional = true;
    }

    protected override void RegisterOutputParams(GH_OutputParamManager p)
    {
        p.AddCurveParameter("Path", "P", "The whole path, one polyline.", GH_ParamAccess.item);
        p.AddCurveParameter("Fills", "F",
            "Each cell's fill, in the order filled. A cell filled in parts, so that the path can reach " +
            "every cell, gives one per part.", GH_ParamAccess.list);
        p.AddCurveParameter("Travels", "T",
            "One per fill: travel k leads into fill k, from Start for the first. Null where a fill " +
            "begins where the last one ended.", GH_ParamAccess.list);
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

        AlongInputs? input = AlongInputs.Read(this, da, startIndex: 3, planeIndex: 4);
        if (input == null)
            return;

        double clearance = 0.0, extendAngle = 0.0;
        if (!da.GetData(5, ref clearance))
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, Messages.NotConnected("Clearance"));
            return;
        }
        da.GetData(6, ref extendAngle);

        CoverageCore.Plan plan;
        try
        {
            // Unconnected, Start is the plane's origin.
            plan = CoverageCore.PlanCoverageOutsideAlong(input.Rings, input.Lines, input.Reach, clearance,
                                                         RhinoMath.ToRadians(extendAngle),
                                                         input.Start ?? Point2d.Origin, input.Kicks);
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

        if (plan.SplitCells > 0)
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark,
                $"{plan.SplitCells} cell(s) filled in parts, so that the path can reach every cell. No line " +
                "moves or is laid twice; each join between two parts becomes a travel.");

        var planned = new PlannedPath(plan, input.Plane);
        da.SetData(0, planned.Path);
        da.SetDataList(1, planned.Fills);
        da.SetDataList(2, planned.Travels);
    }
}
