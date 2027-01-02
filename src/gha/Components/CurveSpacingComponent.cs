using System;
using System.Drawing;
using Pica.Native;
using Grasshopper.Kernel;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// How far each point along polyline A is from polyline B: A sampled evenly by arc
/// length, each sample measured in a straight line to the nearest point of B.
/// </summary>
/// <remarks>
/// One way, A to B; call it twice for both sides. The distance is a chord: on a curved
/// surface it is never longer than the distance along the surface. See curve_spacing.py.
/// </remarks>
public sealed class CurveSpacingComponent : GH_Component
{
    // Contract: never change. Saved .gh files find this component by it.
    private static readonly Guid Id = new("8c2a7e50-bc20-4108-acab-7851d4407f17");

    public CurveSpacingComponent()
        : base("Curve Spacing", "CrvSpace",
               "How far each point along polyline A is from polyline B. A is sampled evenly by arc length, " +
               "and each sample is measured in a straight line to the nearest point of B: one way, A to B.",
               "Pica", "Analysis")
    {
    }

    public override Guid ComponentGuid => Id;
    public override GH_Exposure Exposure => GH_Exposure.secondary;
    protected override Bitmap Icon => Icons.CurveSpacing;

    // Contract: Grasshopper saves wires by port index. New ports go at the end, never in between.
    protected override void RegisterInputParams(GH_InputParamManager p)
    {
        p.AddCurveParameter("A", "A",
            "The polyline sampled. A curve that is not a polyline is refused: make it one first with " +
            "Grasshopper's own components.", GH_ParamAccess.item);
        p.AddCurveParameter("B", "B", "The polyline measured to. As for A.", GH_ParamAccess.item);
        p.AddNumberParameter("Step", "St",
            "Longest interval between samples along A, in model units. Greater than 0. The actual interval " +
            "is A's length / ceil(length / Step); both ends of A are always sampled.", GH_ParamAccess.item);
        p.AddNumberParameter("Max Spacing", "MS",
            "Largest spacing allowed. A distance over it is flagged in X; one equal to it is not.",
            GH_ParamAccess.item);

        // No defaults: Optional, so an unconnected input reaches SolveInstance and gets a
        // Remark rather than Grasshopper's own missing-input warning.
        for (int i = 0; i < 4; i++)
            p[i].Optional = true;
    }

    protected override void RegisterOutputParams(GH_OutputParamManager p)
    {
        p.AddPointParameter("Samples", "P", "The points along A, first and last included.", GH_ParamAccess.list);
        p.AddPointParameter("Closest", "Cp", "The nearest point of B to each sample.", GH_ParamAccess.list);
        p.AddNumberParameter("Distance", "D",
            "Straight-line distance from each sample to its nearest point of B. On a curved surface, never " +
            "longer than the distance along it.", GH_ParamAccess.list);
        p.AddBooleanParameter("Over", "X", "True where D is over Max Spacing.", GH_ParamAccess.list);
        p.AddNumberParameter("Min", "Min", "The smallest D.", GH_ParamAccess.item);
        p.AddNumberParameter("Max", "Max", "The largest D.", GH_ParamAccess.item);
        p.AddNumberParameter("Mean", "Mean", "The mean of D over the samples, which are evenly spaced along A.",
            GH_ParamAccess.item);
    }

    protected override void SolveInstance(IGH_DataAccess da)
    {
        if (!NativeLibraryLoader.TryEnsureLoaded(out string loadError))
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Error, loadError);
            return;
        }

        Curve? curveA = null, curveB = null;
        if (!da.GetData(0, ref curveA) || curveA == null)
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, "No polyline A to sample.");
            return;
        }
        if (!da.GetData(1, ref curveB) || curveB == null)
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, "No polyline B to measure to.");
            return;
        }
        if (!TryPolyline(curveA, "A", out Polyline a) || !TryPolyline(curveB, "B", out Polyline b))
            return;

        double step = 0.0, maxSpacing = 0.0;
        if (!da.GetData(2, ref step))
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, Messages.NotConnected("Step"));
            return;
        }
        if (!da.GetData(3, ref maxSpacing))
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, Messages.NotConnected("Max Spacing"));
            return;
        }

        PicaCore.SpacingResult r;
        try
        {
            r = PicaCore.CurveSpacing(a, b, step, maxSpacing);
        }
        catch (Exception e) when (e is DllNotFoundException or EntryPointNotFoundException or BadImageFormatException)
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Error, Messages.LoadFailedPrefix + e.Message);
            return;
        }
        catch (ArgumentException e)
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Error, e.Message);
            return;
        }

        da.SetDataList(0, r.Samples);
        da.SetDataList(1, r.Closest);
        da.SetDataList(2, r.Distances);
        da.SetDataList(3, r.Over);
        da.SetData(4, r.Min);
        da.SetData(5, r.Max);
        da.SetData(6, r.Mean);
    }

    private bool TryPolyline(Curve curve, string name, out Polyline polyline)
    {
        if (curve.TryGetPolyline(out polyline))
            return true;
        AddRuntimeMessage(GH_RuntimeMessageLevel.Error,
            $"{name} is not a polyline. Make it one first with Grasshopper's own components, " +
            "for example Divide Curve and then PolyLine.");
        return false;
    }
}
