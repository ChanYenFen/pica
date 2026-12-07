using System.Collections.Generic;
using System.Linq;
using Pica.Native;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>A plan placed in its working plane, as the Plan Coverage components output it.</summary>
internal sealed class PlannedPath
{
    /// <summary>The whole path; null when it has no length.</summary>
    public PolylineCurve? Path { get; }

    /// <summary>One per cell or part filled, in the order filled.</summary>
    public List<Curve?> Fills { get; } = new();

    /// <summary>Travel k leads into fill k; null where there is none.</summary>
    public List<Curve?> Travels { get; } = new();

    /// <summary>The stretches of travel no later fill covers, and their total length.</summary>
    public List<Curve?> Visible { get; } = new();
    public double VisibleLength { get; }

    /// <summary>The path with the line grid it lies on; null for a plan along given fill lines.</summary>
    public CoverageGoo? Coverage { get; }

    public PlannedPath(CoverageCore.Plan plan, CoverageInputs input) : this(plan, input.Plane)
    {
        Coverage = new CoverageGoo(new Coverage(input.Plane, input.Spacing, input.Angle, input.Phase,
                                                plan.Pieces.Select(p => (p.Points, p.IsTravel)).ToList()));
    }

    /// <summary>A plan with no line grid: along given fill lines.</summary>
    public PlannedPath(CoverageCore.Plan plan, Plane plane)
    {
        Point3d At(Point2d q) => plane.PointAt(q.X, q.Y);

        PolylineCurve? Curve(IReadOnlyCollection<Point2d> pts) => pts.Count > 1 ? new PolylineCurve(pts.Select(At)) : null;

        // The pieces end to end, as coverage_path.Plan.path: a piece starts where the last
        // ended, and that point is not repeated.
        var path = new List<Point2d>();
        Curve? into = null;  // the travel into the next fill, if any
        foreach (CoverageCore.Piece piece in plan.Pieces)
        {
            Point2d[] pts = piece.Points;
            bool joined = path.Count > 0 && pts.Length > 0 && path[path.Count - 1].DistanceTo(pts[0]) <= 1e-9;
            path.AddRange(joined ? pts.Skip(1) : pts);
            if (piece.IsTravel)
            {
                into = Curve(pts);
                VisibleLength += piece.Visible;
                Visible.AddRange(piece.VisibleParts.Select(Curve));
            }
            else
            {
                Fills.Add(Curve(pts));
                Travels.Add(into);
                into = null;
            }
        }

        Path = Curve(path);
    }
}
