using System.Drawing;
using System.IO;

namespace Pica;

/// <summary>24x24 icons embedded from Resources/, decoded once.</summary>
internal static class Icons
{
    public static readonly Bitmap Library     = Load("pica.png");
    public static readonly Bitmap SortCurves  = Load("sort_curves.png");
    public static readonly Bitmap SortPoints  = Load("sort_points.png");

    public static readonly Bitmap RedistributeArcLengths = Load("redistribute_arc_lengths.png");
    public static readonly Bitmap SampleCurvePoints   = Load("sample_curve_points.png");
    public static readonly Bitmap DivideCurves        = Load("divide_curves.png");
    public static readonly Bitmap BuildTurnWaypoints  = Load("build_turn_waypoints.png");
    public static readonly Bitmap ShatterCrossings    = Load("shatter_crossings.png");

    public static readonly Bitmap PointInCurve        = Load("point_in_curve.png");
    public static readonly Bitmap PointInCurves       = Load("point_in_curves.png");
    public static readonly Bitmap CurveSpacing        = Load("curve_spacing.png");
    public static readonly Bitmap WarpPoints          = Load("warp_points.png");
    public static readonly Bitmap BuildWaypoints      = Load("build_waypoints.png");

    public static readonly Bitmap HatchRegion         = Load("hatch_region.png");
    public static readonly Bitmap PlanCoverage        = Load("plan_coverage.png");
    public static readonly Bitmap PlanCoverageOutside = Load("plan_coverage_outside.png");
    public static readonly Bitmap ResampleOnLattice   = Load("resample_on_lattice.png");

    public static readonly Bitmap HatchAlong               = Load("hatch_along.png");
    public static readonly Bitmap PlanCoverageAlong        = Load("plan_coverage_along.png");
    public static readonly Bitmap PlanCoverageOutsideAlong = Load("plan_coverage_outside_along.png");

    private static Bitmap Load(string file)
    {
        using Stream? stream = typeof(Icons).Assembly.GetManifestResourceStream("Pica.Resources." + file);
        if (stream == null)
            return null!;  // Grasshopper draws its default icon for null

        // GDI+ may keep reading the source stream for the Bitmap's lifetime; copy so the stream can close.
        using var decoded = new Bitmap(stream);
        return new Bitmap(decoded);
    }
}
