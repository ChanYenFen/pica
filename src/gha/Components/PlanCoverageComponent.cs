using System;
using System.Drawing;
using Pica.Native;
using Grasshopper.Kernel;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// One continuous path over a closed region: the cells in order, each walked one of four
/// ways, joined by travels. No trims: every travel is kept, and the order is chosen to leave
/// as little of them uncovered as possible, then to travel least.
/// </summary>
public sealed class PlanCoverageComponent : GH_Component, IGH_VariableParameterComponent
{
    // Contract: never change. Saved .gh files find this component by it.
    private static readonly Guid Id = new("5d1fb514-ae25-4c61-854f-65f643243b35");

    // Hidden until added with ⊕, in this order after the seven always shown.
    private static readonly OptionalInputs Extra = new(7, CoverageInputs.KicksParam, CoverageInputs.ChordParam);

    public PlanCoverageComponent()
        : base("Plan Coverage", "Cover",
               "One continuous path over a closed region: cells in order, each walked one of four " +
               "ways, joined by travels kept under cells still to come wherever possible.",
               "Pica", "Path")
    {
    }

    public override Guid ComponentGuid => Id;
    public override GH_Exposure Exposure => GH_Exposure.secondary;
    protected override Bitmap Icon => Icons.PlanCoverage;

    // Contract: Grasshopper saves wires by port index. New ports go at the end, never in between.
    protected override void RegisterInputParams(GH_InputParamManager p)
    {
        p.AddCurveParameter("Curves", "C", "Closed curves: the outer boundary and any holes, one region.",
            GH_ParamAccess.list);
        p.AddNumberParameter("Spacing", "S", "Distance between lines. Greater than 0.", GH_ParamAccess.item);
        p.AddNumberParameter("Angle", "A", "Line direction in degrees, in the plane.", GH_ParamAccess.item, 0.0);
        p.AddNumberParameter("Phase", "Ph", "Offset of the line grid, in the plane.", GH_ParamAccess.item, 0.0);
        p.AddIntegerParameter("Link", "L",
            "How a cell's lines are joined. 0 zig-zag: alternate directions, joined along the side. " +
            "1 one-way: one direction, joined across the cell. 2 one-way, plus a line through each " +
            "seam between cells.", GH_ParamAccess.item, 0);
        p.AddPointParameter("Start", "St",
            "Where the path starts. Unconnected, the plan picks the first cell and walk.", GH_ParamAccess.item);
        p.AddPlaneParameter("Plane", "Pl", "Working plane.", GH_ParamAccess.item, Plane.WorldXY);
        // Kicks and Chord Tolerance follow, hidden until added: see Extra.

        p[0].Optional = true;
        p[1].Optional = true;
        p[5].Optional = true;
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
        p.AddGenericParameter("Coverage", "Cv",
            "The path with the line grid it lies on: feed it to Resample On Lattice.", GH_ParamAccess.item);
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

        CoverageInputs? input = CoverageInputs.Read(this, da);
        if (input == null)
            return;

        CoverageCore.Plan plan;
        try
        {
            plan = CoverageCore.PlanCoverage(input.Rings, input.Spacing, input.Angle, input.Phase, input.Link,
                                             input.Start, input.Kicks);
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

        var planned = new PlannedPath(plan, input);
        if (planned.VisibleLength > 0.0)
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark,
                $"{planned.VisibleLength:G4} of the travel lies over cells already filled: see Visible.");

        da.SetData(0, planned.Path);
        da.SetDataList(1, planned.Fills);
        da.SetDataList(2, planned.Travels);
        da.SetDataList(3, planned.Visible);
        da.SetData(4, planned.Coverage);
    }
}
