using System;
using System.Drawing;
using Pica.Native;
using Grasshopper.Kernel;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// Plan Coverage along given fill lines: the cells Hatch Along cuts, in order, each walked one of
/// four ways, joined by travels kept under cells still to come wherever possible.
/// </summary>
public sealed class PlanCoverageAlongComponent : GH_Component, IGH_VariableParameterComponent
{
    // Contract: never change. Saved .gh files find this component by it.
    private static readonly Guid Id = new("233d556c-a305-449b-b1b1-67b8c44c0e12");

    // Hidden until added with ⊕, in this order after the five always shown.
    private static readonly OptionalInputs Extra = new(5, CoverageInputs.KicksParam, CoverageInputs.ChordParam);

    public PlanCoverageAlongComponent()
        : base("Plan Coverage Along", "CoverAl",
               "One continuous path over a closed region, along given fill curves: cells in order, each " +
               "walked one of four ways, joined by travels kept under cells still to come wherever possible.",
               "Pica", "Path")
    {
    }

    public override Guid ComponentGuid => Id;
    public override GH_Exposure Exposure => GH_Exposure.secondary;
    protected override Bitmap Icon => Icons.PlanCoverageAlong;

    // Contract: Grasshopper saves wires by port index. New ports go at the end, never in between.
    // The first three are every along component's, in their order.
    protected override void RegisterInputParams(GH_InputParamManager p)
    {
        p.AddCurveParameter("Curves", "C", AlongInputs.CurvesHelp, GH_ParamAccess.list);
        p.AddCurveParameter("Fill Curves", "FC", AlongInputs.FillCurvesHelp, GH_ParamAccess.list);
        p.AddNumberParameter("Reach", "R", AlongInputs.ReachHelp, GH_ParamAccess.item, 0.0);
        p.AddPointParameter("Start", "St",
            "Where the path starts. Unconnected, the plan picks the first cell and walk.", GH_ParamAccess.item);
        p.AddPlaneParameter("Plane", "Pl", "Working plane.", GH_ParamAccess.item, Plane.WorldXY);
        // Kicks and Chord Tolerance follow, hidden until added: see Extra.

        p[0].Optional = true;
        p[1].Optional = true;
        p[3].Optional = true;
    }

    protected override void RegisterOutputParams(GH_OutputParamManager p)
    {
        p.AddCurveParameter("Path", "P", "The whole path, one polyline.", GH_ParamAccess.item);
        p.AddCurveParameter("Fills", "F", "Each cell's fill, in the order filled.", GH_ParamAccess.list);
        p.AddCurveParameter("Travels", "T",
            "One per fill: travel k leads into fill k. Null where there is none: before the first fill " +
            "when Start is unconnected, or where a fill begins where the last one ended.", GH_ParamAccess.list);
        p.AddCurveParameter("Visible", "V",
            "The stretches of travel over cells already filled, which nothing later covers. Empty when " +
            "every travel is hidden.", GH_ParamAccess.list);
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

        CoverageCore.Plan plan;
        try
        {
            plan = CoverageCore.PlanCoverageAlong(input.Rings, input.Lines, input.Reach, input.Start, input.Kicks);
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

        var planned = new PlannedPath(plan, input.Plane);
        if (planned.VisibleLength > 0.0)
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark,
                $"{planned.VisibleLength:G4} of the travel lies over cells already filled: see Visible.");

        da.SetData(0, planned.Path);
        da.SetDataList(1, planned.Fills);
        da.SetDataList(2, planned.Travels);
        da.SetDataList(3, planned.Visible);
    }
}
