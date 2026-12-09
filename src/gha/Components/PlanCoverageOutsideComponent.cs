using System;
using System.Drawing;
using Pica.Native;
using Grasshopper.Kernel;
using Rhino;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// Plan Coverage with every travel outside the region, at least a clearance from it: the cells
/// in order, each walked one of four ways, joined by travels that leave each fill straight on
/// along its last line and come into the next along its first. Every line lies on the grid.
/// </summary>
public sealed class PlanCoverageOutsideComponent : GH_Component, IGH_VariableParameterComponent
{
    // Contract: never change. Saved .gh files find this component by it.
    private static readonly Guid Id = new("278a1cf2-344d-421d-8c46-360818c63795");

    // Hidden until added with ⊕, in this order after the nine always shown.
    private static readonly OptionalInputs Extra = new(9, CoverageInputs.KicksParam, CoverageInputs.ChordParam);

    public PlanCoverageOutsideComponent()
        : base("Plan Coverage Outside", "CoverOut",
               "One continuous path over a closed region: cells in order, each walked one of four " +
               "ways, joined by travels that run outside the region, clear of it.",
               "Pica", "Path")
    {
    }

    public override Guid ComponentGuid => Id;
    public override GH_Exposure Exposure => GH_Exposure.secondary;
    protected override Bitmap Icon => Icons.PlanCoverageOutside;

    // Contract: Grasshopper saves wires by port index. New ports go at the end, never in between.
    // The first seven are Plan Coverage's, in its order.
    protected override void RegisterInputParams(GH_InputParamManager p)
    {
        p.AddCurveParameter("Curves", "C", "Closed curves: the outer boundary and any holes, one region.",
            GH_ParamAccess.list);
        p.AddNumberParameter("Spacing", "S",
            "Distance between lines, the same everywhere: a cell too thin to catch a line of the grid " +
            "is left empty. Greater than 0.", GH_ParamAccess.item);
        p.AddNumberParameter("Angle", "A", "Line direction in degrees, in the plane.", GH_ParamAccess.item, 0.0);
        p.AddNumberParameter("Phase", "Ph", "Offset of the line grid, in the plane.", GH_ParamAccess.item, 0.0);
        p.AddIntegerParameter("Link", "L",
            "How a cell's lines are joined. 0 zig-zag: alternate directions, joined along the side. " +
            "1 one-way: one direction, joined across the cell. 2 is refused: its seam lines are off the grid.",
            GH_ParamAccess.item, 0);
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
        p[5].Optional = true;
        p[7].Optional = true;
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

        double clearance = 0.0, extendAngle = 0.0;
        if (!da.GetData(7, ref clearance))
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, Messages.NotConnected("Clearance"));
            return;
        }
        da.GetData(8, ref extendAngle);

        CoverageCore.Plan plan;
        try
        {
            // Unconnected, Start is the plane's origin.
            plan = CoverageCore.PlanCoverageOutside(input.Rings, input.Spacing, input.Angle, input.Phase, input.Link,
                                                    clearance, RhinoMath.ToRadians(extendAngle),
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

        var planned = new PlannedPath(plan, input);
        da.SetData(0, planned.Path);
        da.SetDataList(1, planned.Fills);
        da.SetDataList(2, planned.Travels);
        da.SetData(3, planned.Coverage);
    }
}
