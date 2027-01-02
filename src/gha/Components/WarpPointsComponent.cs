using System;
using System.Collections.Generic;
using System.Drawing;
using Pica.Native;
using Grasshopper.Kernel;
using Grasshopper.Kernel.Types;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// Moves points by the thin-plate spline through paired control points: each source point
/// lands exactly on its target, and everything else follows smoothly.
/// </summary>
/// <remarks>
/// Only points: a curve or a mesh is warped through its points or vertices, and projected
/// onto a surface afterwards with Grasshopper's own components. See warp_points.py.
/// </remarks>
public sealed class WarpPointsComponent : GH_Component
{
    // Contract: never change. Saved .gh files find this component by it.
    private static readonly Guid Id = new("03796b6a-c157-40e8-a6a0-c88e03b8d6d7");

    public WarpPointsComponent()
        : base("Warp Points", "Warp",
               "Moves points by the thin-plate spline through paired control points: each source point " +
               "lands exactly on its target, and the points around them follow smoothly.",
               "Pica", "Transform")
    {
    }

    public override Guid ComponentGuid => Id;
    public override GH_Exposure Exposure => GH_Exposure.primary;
    protected override Bitmap Icon => Icons.WarpPoints;

    // Contract: Grasshopper saves wires by port index. New ports go at the end, never in between.
    protected override void RegisterInputParams(GH_InputParamManager p)
    {
        p.AddPointParameter("Source", "S", "Control points where they are.", GH_ParamAccess.list);
        p.AddPointParameter("Target", "T", "Where each source point goes: same count, same order.",
            GH_ParamAccess.list);
        p.AddPointParameter("Points", "P", "The points to warp.", GH_ParamAccess.list);
        p.AddIntegerParameter("Dim", "D",
            "3 warps all of space; the source points must not all lie on one plane. 2 warps over the " +
            "plane Pl: the targets may leave it, which warps the plane into a surface, and each point " +
            "keeps its height above it.", GH_ParamAccess.item, 3);
        p.AddPlaneParameter("Plane", "Pl",
            "For Dim 2: the plane the warp is fitted over. Give it when the control points lie on another " +
            "plane. Dim 3 ignores it.", GH_ParamAccess.item, Plane.WorldXY);

        // Lists Optional, so empty input reaches SolveInstance and gets a Remark rather than
        // Grasshopper's own missing-input warning.
        p[0].Optional = true;
        p[1].Optional = true;
        p[2].Optional = true;
    }

    protected override void RegisterOutputParams(GH_OutputParamManager p)
    {
        p.AddPointParameter("Warped", "W",
            "The points, warped: same count and order as P, null where P held a null.", GH_ParamAccess.list);
    }

    protected override void SolveInstance(IGH_DataAccess da)
    {
        if (!NativeLibraryLoader.TryEnsureLoaded(out string loadError))
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Error, loadError);
            return;
        }

        // Read as GH_Point, not Point3d: a null item in a Point3d list arrives as the
        // origin, indistinguishable from a real point there.
        var sourceIn = new List<GH_Point>();
        var targetIn = new List<GH_Point>();
        var pointsIn = new List<GH_Point>();
        da.GetDataList(0, sourceIn);
        da.GetDataList(1, targetIn);
        da.GetDataList(2, pointsIn);
        if (sourceIn.Count == 0 || targetIn.Count == 0)
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, "Connect Source and Target to compute.");
            return;
        }
        if (pointsIn.Count == 0)
        {
            AddRuntimeMessage(GH_RuntimeMessageLevel.Remark, "No points to warp.");
            return;
        }

        // A control point has a partner: one cannot be skipped without the other, so a null
        // or invalid one stops the solve instead.
        if (!TryControlPoints(sourceIn, "Source", out List<Point3d> source) ||
            !TryControlPoints(targetIn, "Target", out List<Point3d> target))
            return;

        int dim = 3;
        da.GetData(3, ref dim);
        Plane plane = Plane.WorldXY;
        da.GetData(4, ref plane);

        // A skipped point keeps its slot in the output, so the results stay lined up with
        // whatever the points were paired against upstream.
        var points  = new List<Point3d>(pointsIn.Count);
        var slotOf  = new List<int>(pointsIn.Count);
        var skipped = new List<int>();
        for (int k = 0; k < pointsIn.Count; k++)
        {
            GH_Point? g = pointsIn[k];
            if (g == null || !g.Value.IsValid)
            {
                skipped.Add(k);
                continue;
            }
            points.Add(g.Value);
            slotOf.Add(k);
        }
        if (skipped.Count > 0)
            AddRuntimeMessage(GH_RuntimeMessageLevel.Warning,
                Messages.Skipped(skipped, "null or invalid point", "warped"));

        Point3d[] moved;
        try
        {
            moved = PicaCore.WarpPoints(source, target, points, dim, plane);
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

        var warped = new GH_Point?[pointsIn.Count];
        for (int k = 0; k < moved.Length; k++)
            warped[slotOf[k]] = new GH_Point(moved[k]);
        da.SetDataList(0, warped);
    }

    private bool TryControlPoints(List<GH_Point> wrapped, string name, out List<Point3d> points)
    {
        points = new List<Point3d>(wrapped.Count);
        var bad = new List<int>();
        for (int k = 0; k < wrapped.Count; k++)
        {
            GH_Point? g = wrapped[k];
            if (g == null || !g.Value.IsValid)
                bad.Add(k);
            else
                points.Add(g.Value);
        }
        if (bad.Count == 0)
            return true;
        AddRuntimeMessage(GH_RuntimeMessageLevel.Error,
            $"{name} has null or invalid point(s) at input index {Messages.Listed(bad)}. A control point " +
            "has a partner, so none can be skipped: nothing was computed.");
        return false;
    }
}
