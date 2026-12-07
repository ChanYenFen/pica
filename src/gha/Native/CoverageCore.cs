using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using Rhino.Geometry;

namespace Pica.Native;

/// <summary>
/// The coverage path and lattice resampling around <see cref="NativeMethods"/>: Rhino
/// curves into plane coordinates and back. The C# counterpart of hatch_region_native,
/// plan_coverage_native, plan_coverage_outside_native, their three along twins and
/// resample_on_lattice_native in geometry_utils.py.
/// </summary>
/// <remarks>
/// Everything native is 2D: rings and paths are remapped into the working plane here, and
/// results come back as plane coordinates for the component to place with Plane.PointAt.
/// </remarks>
internal static class CoverageCore
{
    // As the Python wrappers: within this, vertex heights are one level.
    private const double Tol = 1e-9;

    // Field numbers of a coverage result, as coverage_path.cpp defines them.
    private const int FCellCounts = 0, FCellPoints = 1, FLineCounts = 2, FLinePoints = 3,
                      FWalkCounts = 4, FWalkPoints = 5, FPieceKinds = 7,
                      FPieceCounts = 8, FPiecePoints = 9, FPieceVisible = 10,
                      FPieceParts = 11, FPartCounts = 12, FPartPoints = 13, FSplits = 14, FStuck = 15,
                      FLineSizes = 16, FDetail = 17;

    internal sealed class Hatch
    {
        /// <summary>Per cell: its closed outline, first vertex not repeated.</summary>
        public List<Point2d[]> Cells { get; } = new();

        /// <summary>
        /// Per cell: its lines, bottom to top. Hatch Region's are two points, left end to right
        /// end; Hatch Along's are polylines, pointed so that the next line is on their left.
        /// </summary>
        public List<Point2d[][]> Lines { get; } = new();

        /// <summary>Per cell: its four walks (forward, reverse, mirrored, mirrored reverse).</summary>
        public List<Point2d[][]> Walks { get; } = new();
    }

    internal sealed class Piece
    {
        public bool IsTravel { get; init; }       // else a fill
        public Point2d[] Points { get; init; } = Array.Empty<Point2d>();
        public double Visible { get; init; }      // travel no later fill covers; 0 for a fill

        /// <summary>The stretches Visible measures, in path order; empty for a fill.</summary>
        public List<Point2d[]> VisibleParts { get; init; } = new();
    }

    internal sealed class Plan
    {
        public List<Piece> Pieces { get; } = new();

        /// <summary>Plan Coverage Outside only: how many cells were filled in parts.</summary>
        public int SplitCells { get; set; }
    }

    /// <summary>
    /// The region's rings in plane coordinates. Every curve must be closed; a curve that is
    /// not already a polyline is flattened to within <paramref name="chordTol"/>.
    /// </summary>
    /// <returns>
    /// Null if any curve is unusable, with <paramref name="rejected"/> saying which and why
    /// (index, reason).
    /// </returns>
    public static List<Point2d[]>? Rings(IReadOnlyList<Curve?> curves, Plane plane, double chordTol,
                                         out List<(int index, string why)> rejected)
    {
        rejected = new List<(int, string)>();
        var rings = new List<Point2d[]>();
        for (int i = 0; i < curves.Count; i++)
        {
            Curve? c = curves[i];
            string? why = c == null ? "null (not a curve?)"
                        : !c.IsValid ? "invalid"
                        : !c.IsClosed ? "open"
                        : null;
            Polyline? pl = c != null && why == null ? PicaCore.Flatten(c, chordTol, out _) : null;
            if (why == null)
                why = pl == null ? "could not be flattened"
                    : pl.Count < 4 ? $"flattened to {pl.Count} vertices"
                    : null;
            if (why != null || pl == null)
            {
                rejected.Add((i, why ?? "could not be flattened"));
                continue;
            }
            var ring = new Point2d[pl.Count];
            for (int k = 0; k < pl.Count; k++)
            {
                Point3d p = plane.RemapToPlaneSpace(pl[k], out Point3d local) ? local : pl[k];
                ring[k] = new Point2d(p.X, p.Y);
            }
            rings.Add(ring);
        }
        return rejected.Count == 0 ? rings : null;
    }

    /// <summary>
    /// Fill lines in plane coordinates, as open polylines in the order given. A curve that is not
    /// already a polyline is flattened to within <paramref name="chordTol"/>. Whether one is closed
    /// is the native side's to judge, with a message that names it.
    /// </summary>
    /// <returns>
    /// Null if any curve is unusable, with <paramref name="rejected"/> saying which and why: their
    /// order is their meaning, and leaving one out would renumber the rest.
    /// </returns>
    public static List<Point2d[]>? Lines(IReadOnlyList<Curve?> curves, Plane plane, double chordTol,
                                         out List<(int index, string why)> rejected)
    {
        rejected = new List<(int, string)>();
        var lines = new List<Point2d[]>();
        for (int i = 0; i < curves.Count; i++)
        {
            Curve? c = curves[i];
            string? why = c == null ? "null (not a curve?)" : !c.IsValid ? "invalid" : null;
            Polyline? pl = c != null && why == null ? PicaCore.Flatten(c, chordTol, out _) : null;
            if (why == null)
                why = pl == null ? "could not be flattened"
                    : pl.Count < 2 ? $"flattened to {pl.Count} vertex"
                    : null;
            if (why != null || pl == null)
            {
                rejected.Add((i, why ?? "could not be flattened"));
                continue;
            }
            var line = new Point2d[pl.Count];
            for (int k = 0; k < pl.Count; k++)
            {
                Point3d p = plane.RemapToPlaneSpace(pl[k], out Point3d local) ? local : pl[k];
                line[k] = new Point2d(p.X, p.Y);
            }
            lines.Add(line);
        }
        return rejected.Count == 0 ? lines : null;
    }

    public static unsafe Hatch HatchRegion(List<Point2d[]> rings, double spacing, double angle, double phase, int link)
    {
        (double[] xy, int[] counts) = Pack(rings);
        IntPtr handle;
        int status;
        fixed (double* xp = xy)
        fixed (int* cp = counts)
        {
            status = NativeMethods.CoverageHatchRegion(xp, cp, counts.Length, spacing, angle, phase, link, Tol, &handle);
        }
        Check(status);
        try
        {
            var hatch = new Hatch();
            ReadHatch(handle, hatch);
            return hatch;
        }
        finally
        {
            NativeMethods.CoverageResultFree(handle);
        }
    }

    public static unsafe Plan PlanCoverage(List<Point2d[]> rings, double spacing, double angle, double phase,
                                           int link, Point2d? start, int kicks)
    {
        (double[] xy, int[] counts) = Pack(rings);
        double[] s = start is Point2d p ? new[] { p.X, p.Y } : new double[2];
        IntPtr handle;
        int status;
        fixed (double* xp = xy)
        fixed (int* cp = counts)
        fixed (double* sp = s)
        {
            status = NativeMethods.CoveragePlan(xp, cp, counts.Length, spacing, angle, phase, link,
                                                start.HasValue ? sp : null, kicks, Tol, &handle);
        }
        Check(status);
        return ReadPlan(handle);
    }

    /// <summary>
    /// The plan with every travel outside the region, at least <paramref name="clearance"/>
    /// from it; every line on the grid.
    /// </summary>
    public static unsafe Plan PlanCoverageOutside(List<Point2d[]> rings, double spacing, double angle,
                                                  double phase, int link, double clearance,
                                                  double extendAngle, Point2d start, int kicks)
    {
        (double[] xy, int[] counts) = Pack(rings);
        double[] s = { start.X, start.Y };
        IntPtr handle;
        int status;
        fixed (double* xp = xy)
        fixed (int* cp = counts)
        fixed (double* sp = s)
        {
            status = NativeMethods.CoveragePlanOutside(xp, cp, counts.Length, spacing, angle, phase, link,
                                                       clearance, extendAngle, sp, kicks, Tol, &handle);
        }
        Refuse(status, handle);
        return ReadPlan(handle);
    }

    /// <summary>
    /// Cells cut along given fill lines, each with its lines and four walks: the lines as given,
    /// clipped to the region, every one whole. No order between cells and no travel.
    /// </summary>
    public static unsafe Hatch HatchAlong(List<Point2d[]> rings, List<Point2d[]> lines, double reach)
    {
        (double[] xy, int[] counts) = Pack(rings);
        (double[] lxy, int[] lcounts) = Pack(lines);
        IntPtr handle = IntPtr.Zero;
        int status;
        fixed (double* xp = xy)
        fixed (int* cp = counts)
        fixed (double* lp = lxy)
        fixed (int* lc = lcounts)
        {
            status = NativeMethods.CoverageHatchAlong(xp, cp, counts.Length, lp, lc, lcounts.Length, reach, Tol,
                                                      &handle);
        }
        Refuse(status, handle);
        try
        {
            var hatch = new Hatch();
            ReadHatch(handle, hatch);
            return hatch;
        }
        finally
        {
            NativeMethods.CoverageResultFree(handle);
        }
    }

    /// <summary>The plan over cells cut along given fill lines, as <see cref="PlanCoverage"/>.</summary>
    public static unsafe Plan PlanCoverageAlong(List<Point2d[]> rings, List<Point2d[]> lines, double reach,
                                                Point2d? start, int kicks)
    {
        (double[] xy, int[] counts) = Pack(rings);
        (double[] lxy, int[] lcounts) = Pack(lines);
        double[] s = start is Point2d p ? new[] { p.X, p.Y } : new double[2];
        IntPtr handle = IntPtr.Zero;
        int status;
        fixed (double* xp = xy)
        fixed (int* cp = counts)
        fixed (double* lp = lxy)
        fixed (int* lc = lcounts)
        fixed (double* sp = s)
        {
            status = NativeMethods.CoveragePlanAlong(xp, cp, counts.Length, lp, lc, lcounts.Length, reach,
                                                     start.HasValue ? sp : null, kicks, Tol, &handle);
        }
        Refuse(status, handle);
        return ReadPlan(handle);
    }

    /// <summary>
    /// The plan over cells cut along given fill lines with every travel outside the region, as
    /// <see cref="PlanCoverageOutside"/>. With no sweep direction, each travel leaves a fill
    /// straight on from the last segment of its last line.
    /// </summary>
    public static unsafe Plan PlanCoverageOutsideAlong(List<Point2d[]> rings, List<Point2d[]> lines,
                                                       double reach, double clearance, double extendAngle,
                                                       Point2d start, int kicks)
    {
        (double[] xy, int[] counts) = Pack(rings);
        (double[] lxy, int[] lcounts) = Pack(lines);
        double[] s = { start.X, start.Y };
        IntPtr handle = IntPtr.Zero;
        int status;
        fixed (double* xp = xy)
        fixed (int* cp = counts)
        fixed (double* lp = lxy)
        fixed (int* lc = lcounts)
        fixed (double* sp = s)
        {
            status = NativeMethods.CoveragePlanOutsideAlong(xp, cp, counts.Length, lp, lc, lcounts.Length, reach,
                                                            clearance, extendAngle, sp, kicks, Tol, &handle);
        }
        Refuse(status, handle);
        return ReadPlan(handle);
    }

    /// <summary>
    /// Throws for a failed call. A refusal that says where (stuck, or an along refusal) comes
    /// with a result of its own, read and freed here.
    /// </summary>
    private static void Refuse(int status, IntPtr handle)
    {
        if (status == 0)
            return;
        if (handle != IntPtr.Zero)
        {
            double[] stuck, detail;
            try
            {
                stuck = Doubles(handle, FStuck);
                detail = Doubles(handle, FDetail);
            }
            finally
            {
                NativeMethods.CoverageResultFree(handle);
            }
            if (status == -14 || status == -15)
                throw new ArgumentException(StuckMessage(status, stuck));
            throw new ArgumentException(AlongMessage(status, detail));
        }
        throw new ArgumentException(status <= -20 ? AlongMessage(status, Array.Empty<double>()) : CoverageMessage(status));
    }

    // As coverage_along's message helpers, in plane coordinates, with indices into the inputs.
    private static string AlongMessage(int status, double[] v)
    {
        IFormatProvider inv = CultureInfo.InvariantCulture;
        string G(double x) => x.ToString("G6", inv);
        string At(int k) => $"({G(v[k])}, {G(v[k + 1])})";
        int I(int k) => (int)v[k];
        bool has(int n) => v.Length >= n;
        return status switch
        {
            -20 => "Reach cannot be negative.",
            -21 when has(1) => $"Curve {I(0)} has fewer than 3 points.",
            -22 when has(1) => $"Fill curve {I(0)} has fewer than 2 points.",
            -23 when has(1) => $"Fill curve {I(0)} is closed: a fill line must be open.",
            -24 when has(6) => $"Fill curve {I(0)} {(v[1] != 0.0 ? "ends" : "starts")} inside the region at {At(2)}, " +
                               (double.IsNaN(v[4]) ? "never reaching" : G(v[4]) + " from") +
                               $" the boundary the way it points: more than Reach ({G(v[5])}).",
            -25 when has(4) => I(0) == I(1)
                ? $"Fill curve {I(0)} crosses itself inside the region at {At(2)}."
                : $"Fill curves {I(0)} and {I(1)} cross inside the region at {At(2)}.",
            -26 when has(2) => $"The fill lines about {At(0)} reach no boundary of the region around them.",
            -27 when has(2) => $"The fill lines about {At(0)} lie inside a hole that no fill line reaches.",
            -28 when has(4) => $"Fill curves are out of order: {I(0)} and {I(1)} face each other across the region " +
                               $"near {At(2)}, with no line between them there.",
            -29 when has(2) => $"Fill curves are out of order: fill curve {I(0)} lies on both sides of fill curve {I(1)}.",
            -30 => "Fill curves are out of order: their rows close in a ring.",
            -31 => "Internal: a cell's faces do not join into one outline.",
            _ => CoverageMessage(status),
        };
    }

    // As coverage_path._unreachable_message and _blocked_message, in plane coordinates.
    private static string StuckMessage(int status, double[] at)
    {
        const string head = "No order keeps every travel outside the region: ";
        IFormatProvider inv = CultureInfo.InvariantCulture;
        string Hint(double c) => c > 0.0
            ? " A clearance of " + c.ToString("G6", inv) + " works."
            : " No smaller clearance was found that works.";
        if (status == -15 && at.Length >= 3)
            return head + string.Format(inv, "the cell at ({0:F2}, {1:F2}) has no way in that keeps the clearance.", at[0], at[1]) +
                   Hint(at[2]);
        if (status == -14 && at.Length >= 5)
            return head + string.Format(inv, "none joins ({0:F2}, {1:F2}) to ({2:F2}, {3:F2}).", at[0], at[1], at[2], at[3]) +
                   Hint(at[4]);
        return CoverageMessage(status);
    }

    // Reads a plan result and frees it.
    private static Plan ReadPlan(IntPtr handle)
    {
        try
        {
            var plan = new Plan();
            int[] kinds = Ints(handle, FPieceKinds);
            List<Point2d[]> points = Split(Points(handle, FPiecePoints), Ints(handle, FPieceCounts));
            double[] visible = Doubles(handle, FPieceVisible);
            int[] partsPer = Ints(handle, FPieceParts);
            List<Point2d[]> parts = Split(Points(handle, FPartPoints), Ints(handle, FPartCounts));
            for (int k = 0, at = 0; k < kinds.Length; k++)
            {
                plan.Pieces.Add(new Piece
                {
                    IsTravel = kinds[k] == 1, Points = points[k], Visible = visible[k],
                    VisibleParts = parts.GetRange(at, partsPer[k]),
                });
                at += partsPer[k];
            }
            // Four per part: its index, its cell, its first line and line count.
            int[] splits = Ints(handle, FSplits);
            plan.SplitCells = splits.Where((_, k) => k % 4 == 1).Distinct().Count();
            return plan;
        }
        finally
        {
            NativeMethods.CoverageResultFree(handle);
        }
    }

    /// <summary>
    /// Resamples runs, given in plane coordinates, onto the lattice. freeStep and minStep
    /// are already resolved: freeStep &gt; 0, minStep &gt;= 0.
    /// </summary>
    public static unsafe Point2d[] ResampleOnLattice(
        IReadOnlyList<(Point2d[] points, bool free)> runs, double spacing, double step, double angle,
        double phase, double stagger, double freeStep, double minStep)
    {
        (double[] flat, int[] counts) = Pack(runs.Select(r => r.points).ToList());
        int[] free = runs.Select(r => r.free ? 1 : 0).ToArray();
        int capacity = flat.Length + 16;
        while (true)
        {
            var output = new double[2 * capacity];
            int need, status;
            fixed (double* xp = flat)
            fixed (int* cp = counts)
            fixed (int* fp = free)
            fixed (double* op = output)
            {
                status = NativeMethods.ResampleOnLattice(xp, cp, fp, runs.Count, spacing, step, angle, phase,
                                                         stagger, freeStep, skipRowEnds: 0, minStep, Tol,
                                                         op, capacity, &need);
            }
            if (status != 0)
                throw new ArgumentException(ResampleMessage(status));
            if (need <= capacity)
            {
                return Pairs(output, need);
            }
            capacity = need;
        }
    }

    private static (double[] xy, int[] counts) Pack(IReadOnlyList<Point2d[]> runs)
    {
        var counts = new int[runs.Count];
        var xy = new List<double>();
        for (int i = 0; i < runs.Count; i++)
        {
            counts[i] = runs[i].Length;
            foreach (Point2d p in runs[i])
            {
                xy.Add(p.X);
                xy.Add(p.Y);
            }
        }
        return (xy.ToArray(), counts);
    }

    private static void ReadHatch(IntPtr handle, Hatch hatch)
    {
        hatch.Cells.AddRange(Split(Points(handle, FCellPoints), Ints(handle, FCellCounts)));

        // Every line's points (F_LINE_SIZES), then how many lines each cell has.
        List<Point2d[]> lines = Split(Points(handle, FLinePoints), Ints(handle, FLineSizes));
        int at = 0;
        foreach (int n in Ints(handle, FLineCounts))
        {
            hatch.Lines.Add(lines.GetRange(at, n).ToArray());
            at += n;
        }

        List<Point2d[]> walks = Split(Points(handle, FWalkPoints), Ints(handle, FWalkCounts));
        for (int c = 0; c + 3 < walks.Count; c += 4)
            hatch.Walks.Add(new[] { walks[c], walks[c + 1], walks[c + 2], walks[c + 3] });
    }

    private static unsafe int[] Ints(IntPtr handle, int field)
    {
        int n = NativeMethods.CoverageResultSize(handle, field);
        var values = new int[Math.Max(n, 0)];
        fixed (int* vp = values)
        {
            if (n > 0 && NativeMethods.CoverageResultInts(handle, field, vp, n) != n)
                throw new InvalidOperationException($"Reading coverage result field {field} failed.");
        }
        return values;
    }

    private static unsafe double[] Doubles(IntPtr handle, int field)
    {
        int n = NativeMethods.CoverageResultSize(handle, field);
        var values = new double[Math.Max(n, 0)];
        fixed (double* vp = values)
        {
            if (n > 0 && NativeMethods.CoverageResultDoubles(handle, field, vp, n) != n)
                throw new InvalidOperationException($"Reading coverage result field {field} failed.");
        }
        return values;
    }

    private static Point2d[] Points(IntPtr handle, int field)
    {
        double[] v = Doubles(handle, field);
        return Pairs(v, v.Length / 2);
    }

    private static Point2d[] Pairs(double[] xy, int count)
    {
        var pts = new Point2d[count];
        for (int i = 0; i < count; i++)
            pts[i] = new Point2d(xy[2 * i], xy[2 * i + 1]);
        return pts;
    }

    private static List<Point2d[]> Split(Point2d[] items, int[] counts)
    {
        var out_ = new List<Point2d[]>(counts.Length);
        int at = 0;
        foreach (int c in counts)
        {
            var part = new Point2d[c];
            Array.Copy(items, at, part, 0, c);
            out_.Add(part);
            at += c;
        }
        return out_;
    }

    private static void Check(int status)
    {
        if (status != 0)
            throw new ArgumentException(CoverageMessage(status));
    }

    // The messages coverage_path.py raises, as geometry_utils.py maps them.
    private static string CoverageMessage(int status) => status switch
    {
        -1 => "Bad argument to the native coverage path.",
        -2 => "Tolerance cannot be negative.",
        -3 => "A ring needs at least three distinct vertices.",
        -4 => "The region has no height across the line direction.",
        -5 => "A scanline crossed the boundary an odd number of times: the curves are not closed, or they cross each other.",
        -6 => "Spacing must be greater than 0.",
        -7 => "Link must be 0 (zig-zag), 1 (one-way) or 2 (one-way with seam lines).",
        -8 => "Kicks cannot be negative.",
        -9 => "The cells left lie in another piece of the region: give one connected region at a time.",
        -10 => "Link 2 lays seam lines off the line grid, and every line here stays on it: use 0 or 1.",
        -11 => "Clearance must be greater than 0.",
        -12 => "Extend Angle must lie strictly between -90 and 90 degrees.",
        -13 => "Start must lie outside the region, not in a hole, and at least the clearance from it.",
        -14 or -15 => "No order keeps every travel outside the region: a smaller clearance leaves more room.",
        _  => $"The native coverage path failed (status {status}).",
    };

    private static string ResampleMessage(int status) => status switch
    {
        -2 => "Spacing must be greater than 0.",
        -3 => "Step must be greater than 0.",
        -4 => "Stagger must be greater than 0.",
        -5 => "Free step must be greater than 0.",
        -6 => "Min step cannot be negative.",
        _  => $"The native resample_on_lattice failed (status {status}).",
    };
}
