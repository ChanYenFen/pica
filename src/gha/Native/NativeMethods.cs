using System;
using System.Runtime.InteropServices;

namespace Pica.Native;

/// <summary>
/// Raw pica_core entry points. Each signature mirrors the <c>extern "C"</c> definition in
/// src/pica_core/native/*.cpp and its ctypes argtypes in native_bridge.py.
/// </summary>
/// <remarks>
/// The ABI is double, int, and pointers to them, nothing else: every argument is blittable,
/// so the runtime passes it through untouched. The caller allocates and pins every buffer;
/// the native side only writes into them. The one exception is the coverage path, whose
/// result sizes are unknown until it has run: it hands back an opaque handle, read with
/// coverage_result_* and released with coverage_result_free, always in a finally.
/// Call <see cref="NativeLibraryLoader.TryEnsureLoaded"/> first.
/// </remarks>
internal static unsafe class NativeMethods
{
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "sort_curves",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern void SortCurves(
        double* endpoints,        // 6n: sx,sy,sz, ex,ey,ez per curve
        int     n,
        double* startPt,          // 3
        int     useTwoOpt,        // 0/1
        int     twoOptMaxPasses,
        int     knnK,
        int     ifFlip,           // 0/1
        int*    outOrder,         // n: original curve index per position
        int*    outReversal,      // n: 0/1
        double* outTravelPoints); // 6n: segment k runs from curve k-1's exit (or startPt) to curve k's entry

    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "sort_points",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern void SortPoints(
        double* points,           // 3n: x,y,z per point
        int     n,
        double* startPt,          // 3
        int     useTwoOpt,        // 0/1
        int     twoOptMaxPasses,
        int     knnK,
        int*    outOrder);        // n: original point index per position

    // Unlike the sort entry points, the output length is not known from the input:
    // outArcLengths is sized by the caller from a bound (see PicaCore) and outCount
    // says how much of it was actually written.
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "redistribute_arc_lengths",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern void RedistributeArcLengths(
        double  totalLength,      // arc length of the whole curve
        double  low,              // smallest step, at the density peak; must be > 0 or the march never advances
        double  high,             // largest step, at the sparsest point
        int     mode,             // 0 = dense_center, 1 = dense_sides
        double  flatPct,          // percent of totalLength held at constant density, centred
        double* cornerLengths,    // numCorners, ascending; may be null when numCorners == 0
        int     numCorners,
        double* outArcLengths,       // caller-sized; see PicaCore.RedistributeArcLengths
        int*    outCount);        // entries actually written

    // 2D only: every coordinate here is x/y, with no z anywhere in the signature.
    // Both output buffers are caller-sized the same way -- see PicaCore.
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "build_turn_waypoints",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern void BuildTurnWaypoints(
        double  ex, double ey,        // end of the current path
        double  avx, double avy,      // heading leaving E, any length
        double  sx, double sy,        // start of the next path
        double  bvx, double bvy,      // desired heading into S, any length
        double  thetaMaxDeg,          // max turn per waypoint
        double  stepLen,              // fillet step; must be > 0
        double  extendLen,            // how far past E / before S the corners sit
        double* outExitPts,  int* outExitCount,    // 2 doubles per waypoint, leaving E
        double* outEntryPts, int* outEntryCount);  // 2 doubles per waypoint, arriving at S

    // outTotal reports the pieces REQUIRED, not written: when it is above outCapacity,
    // nothing past the capacity was written and the caller repeats with a bigger buffer.
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "shatter_at_crossings",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern void ShatterAtCrossings(
        double* segments,         // 6n: x0,y0,z0, x1,y1,z1 per segment
        int     n,
        double  gapD,             // the whole gap; gapD/2 comes off either side of a contact
        double  touchTol,         // model units; how close counts as touching rather than missing
        int*    segmentOwner,     // n: which source curve each segment came from; may be null
        int     testSelf,         // 0/1: test pairs sharing an owner (joints are skipped either way)
        double* outSegments,      // 6 per surviving piece, grouped in input order
        int     outCapacity,      // how many pieces outSegments has room for
        int*    outPieceCounts,   // n: pieces produced per input segment; 0 means swallowed whole
        int*    outTotal);        // pieces REQUIRED -- above outCapacity means retry

    // Returns a PIC_* status, where below zero nothing was written. point_in_curve.cpp lists the codes; PicaCore maps
    // them. Everything here is already in the plane the containment is measured
    // in -- no z appears in the signature, and no Plane either.
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "point_in_curve",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int PointInCurve(
        double* polylines,        // 2 doubles per vertex, polylines laid end to end
        int*    vertexCounts,     // numPolylines: vertices in each, first repeated as last
        int     numPolylines,     // exactly 1; several is PointInCurves
        double* queryPts,         // 2n: x,y per query point
        int     numQuery,
        double  tol,              // model units; within this of the boundary is coincident
        int*    outRelationship); // n: 0 outside, 1 coincident, 2 inside

    // As above for one or more polylines, and also which one: the first in
    // input order to contain the point, or -1.
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "point_in_curves",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int PointInCurves(
        double* polylines,
        int*    vertexCounts,
        int     numPolylines,     // 1 or more
        double* queryPts,
        int     numQuery,
        double  tol,
        int*    outRelationship,  // n: 0 outside, 1 coincident, 2 inside
        int*    outIndex);        // n: containing polyline, or -1

    // Coverage path: status codes and field numbers are listed in coverage_path.cpp,
    // and mapped to messages in CoverageCore. 2D: rings are x/y in the working plane.
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "coverage_hatch_region",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int CoverageHatchRegion(
        double* ringXy,           // x,y per vertex, ring after ring
        int*    ringCounts,       // numRings
        int     numRings,
        double  spacing,
        double  angle,            // radians
        double  phase,
        int     link,             // 0 zig-zag, 1 one-way, 2 one-way with seam lines
        double  tol,
        IntPtr* outHandle);       // free with CoverageResultFree

    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "coverage_plan",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int CoveragePlan(
        double* ringXy,
        int*    ringCounts,
        int     numRings,
        double  spacing,
        double  angle,
        double  phase,
        int     link,
        double* start,            // x,y, or null to let the plan choose
        int     kicks,
        double  tol,
        IntPtr* outHandle);

    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "coverage_plan_outside",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int CoveragePlanOutside(
        double* ringXy,
        int*    ringCounts,
        int     numRings,
        double  spacing,
        double  angle,
        double  phase,
        int     link,             // 0 zig-zag, 1 one-way; 2 is refused
        double  clearance,        // > 0
        double  extendAngle,      // radians, |angle| < pi/2
        double* start,            // x,y, not null
        int     kicks,
        double  tol,
        IntPtr* outHandle);

    // Coverage along given fill lines: the region's rings, then the fill lines as
    // polylines, x,y per point, line after line, in the order they are given.
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "coverage_hatch_along",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int CoverageHatchAlong(
        double* ringXy,
        int*    ringCounts,
        int     numRings,
        double* lineXy,
        int*    lineCounts,       // numLines
        int     numLines,
        double  reach,
        double  tol,
        IntPtr* outHandle);

    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "coverage_plan_along",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int CoveragePlanAlong(
        double* ringXy,
        int*    ringCounts,
        int     numRings,
        double* lineXy,
        int*    lineCounts,
        int     numLines,
        double  reach,
        double* start,            // x,y; null lets the plan pick
        int     kicks,
        double  tol,
        IntPtr* outHandle);

    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "coverage_plan_outside_along",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int CoveragePlanOutsideAlong(
        double* ringXy,
        int*    ringCounts,
        int     numRings,
        double* lineXy,
        int*    lineCounts,
        int     numLines,
        double  reach,
        double  clearance,
        double  extendAngle,
        double* start,            // x,y, outside the region
        int     kicks,
        double  tol,
        IntPtr* outHandle);

    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "coverage_result_size",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int CoverageResultSize(IntPtr handle, int field);

    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "coverage_result_ints",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int CoverageResultInts(IntPtr handle, int field, int* output, int capacity);

    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "coverage_result_doubles",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int CoverageResultDoubles(IntPtr handle, int field, double* output, int capacity);

    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "coverage_result_free",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern void CoverageResultFree(IntPtr handle);

    // outCount reports the points REQUIRED: above outCapacity nothing was written,
    // and the caller repeats with that much room.
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "resample_on_lattice",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int ResampleOnLattice(
        double* xy,               // x,y per vertex, run after run
        int*    runCounts,        // numRuns
        int*    runFree,          // numRuns: 0 on the lattice, 1 free
        int     numRuns,
        double  spacing,
        double  step,
        double  angle,            // radians
        double  phase,
        double  stagger,
        double  freeStep,         // > 0
        int     skipRowEnds,      // 0/1
        double  minStep,          // >= 0
        double  tol,
        double* outXy,
        int     outCapacity,
        int*    outCount);

    // Returns a CS_* status, where below zero nothing was written; curve_spacing.cpp
    // lists the codes and PicaCore maps them. outCount reports the samples REQUIRED:
    // above outCapacity nothing else was written and the buffers may be null, so a
    // first call with outCapacity 0 learns the count.
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "curve_spacing",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int CurveSpacing(
        double* a,                // 3 per vertex: x,y,z
        int     numA,             // 2 or more
        double* b,                // likewise
        int     numB,
        double  step,             // > 0
        double  maxSpacing,       // > 0
        double* outSamples,       // 3 per sample
        double* outClosest,       // 3 per sample: the nearest point of B
        double* outDistances,     // 1 per sample
        int*    outOver,          // 1 per sample: 0/1
        double* outSummary,       // 3: min, max, mean
        int     outCapacity,      // in samples
        int*    outCount);

    // Returns a WP_* status, where below zero outPoints is untouched; warp_points.cpp
    // lists the codes and PicaCore maps them. outDetail names the points, and the
    // distance, that some of those messages need.
    [DllImport(NativeLibraryLoader.LibraryName, EntryPoint = "warp_points",
               CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    internal static extern int WarpPoints(
        double* source,           // 3 per control point
        int     numSource,
        double* target,           // 3 per control point, same order
        int     numTarget,
        double* points,           // 3 per point to warp
        int     numPoints,
        int     dim,              // 2 or 3
        double* plane,            // 9: origin, x axis, y axis; null is World XY; dim 3 ignores it
        double* outPoints,        // 3 per point
        double* outDetail);       // 3, nullable
}
