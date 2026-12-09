using System;
using System.Drawing;
using System.Linq;
using Pica.Native;
using Grasshopper.Kernel;
using Grasshopper.Kernel.Types;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// Resamples a planned path onto a staggered lattice, on the line grid it was planned
/// on. Fill pieces follow the lattice; travel pieces are split evenly by length.
/// </summary>
public sealed class ResampleOnLatticeComponent : GH_Component, IGH_VariableParameterComponent
{
    // Contract: never change. Saved .gh files find this component by it.
    private static readonly Guid Id = new("c30bf690-7bcf-4ae3-8d9f-e65071bef49b");

    private const string StaggerName = "Stagger";

    // Hidden until added with ⊕, after the four always shown.
    private static readonly OptionalInputs Extra = new(4,
        () => OptionalInputs.Optional<Grasshopper.Kernel.Parameters.Param_Number>(StaggerName, "Sg",
            "Rows before the lattice repeats; each row shifts by Step / Stagger. 4 when absent."));

    public ResampleOnLatticeComponent()
        : base("Resample On Lattice", "ResampleLat",
               "Resamples a Plan Coverage or Plan Coverage Outside path onto a staggered lattice: rows take the lattice's " +
               "points, joins between rows its columns, travels are split evenly by length.",
               "Pica", "Path")
    {
    }

    public override Guid ComponentGuid => Id;
    public override GH_Exposure Exposure => GH_Exposure.tertiary;
    protected override Bitmap Icon => Icons.ResampleOnLattice;

    // Contract: Grasshopper saves wires by port index. New ports go at the end, never in between.
    protected override void RegisterInputParams(GH_InputParamManager p)
    {
        p.AddGenericParameter("Coverage", "Cv",
            "From Plan Coverage or Plan Coverage Outside: the path, and the spacing, angle and plane it was laid with.",
            GH_ParamAccess.item);
        p.AddNumberParameter("Step", "St", "Point distance along a row. Greater than 0.", GH_ParamAccess.item);
        p.AddNumberParameter("Free Step", "F", "Longest step along a travel. 0 takes Step.", GH_ParamAccess.item, 0.0);
        p.AddNumberParameter("Min Step", "M",
            "Shortest step kept; a closer point is dropped, except that a row's point closer than this to " +
            "the row's end moves back to this distance from it. 0 takes Spacing (drops a half-spacing " +
            "climb, keeps a zig-zag turn); negative keeps every point.", GH_ParamAccess.item, 0.0);
        // Stagger follows, hidden until added: see Extra.

        p[0].Optional = true;
        p[1].Optional = true;
    }

    protected override void RegisterOutputParams(GH_OutputParamManager p)
    {
        p.AddPointParameter("Points", "P", "The resampled points, in order.", GH_ParamAccess.list);
        p.AddCurveParameter("Polyline", "L", "One polyline through them.", GH_ParamAccess.item);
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

        IGH_Goo? goo = null;
        if (!da.GetData(0, ref goo) || goo == null)
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, "No coverage to resample.");
            return;
        }
        if (goo is not CoverageGoo { Value: Coverage cov })
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Error,
                $"Coverage takes the Cv output of Plan Coverage or Plan Coverage Outside, not {goo.TypeName}.");
            return;
        }

        double step = 0.0, freeStep = 0.0, minStep = 0.0;
        if (!da.GetData(1, ref step))
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, Messages.NotConnected("Step"));
            return;
        }
        da.GetData(2, ref freeStep);
        da.GetData(3, ref minStep);
        double stagger = OptionalInputs.Read(this, da, StaggerName, 4.0);

        // The runs are in the coverage's plane, on its line grid: line k at
        // phase + k * spacing across the angle, as the plan laid them.
        double spacing = cov.Spacing;
        Point2d[] resampled;
        try
        {
            resampled = CoverageCore.ResampleOnLattice(
                cov.Runs, spacing, step, cov.Angle, cov.Phase, stagger,
                freeStep == 0.0 ? step : freeStep, minStep == 0.0 ? spacing : Math.Max(minStep, 0.0));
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

        var points = resampled.Select(q => cov.Plane.PointAt(q.X, q.Y)).ToList();
        da.SetDataList(0, points);
        da.SetData(1, points.Count > 1 ? new PolylineCurve(points) : null);
    }
}
