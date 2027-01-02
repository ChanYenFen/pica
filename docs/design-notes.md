# Design notes

The *why* behind decisions that the code and the other docs do not explain on
their own: what was measured, what was tried and dropped, and what is still
open. Written for whoever maintains this next, human or otherwise.

This is the long version. The rules that fall out of it are in
[CLAUDE.md](../CLAUDE.md); results are in [benchmarks.md](benchmarks.md), and
how to run anything is in [benchmarks/README.md](../benchmarks/README.md).

Read a section when you are about to touch what it covers. Nothing here needs
reading front to back.

## Benchmark design rationale

### Why benchmarks are not tests

Tests answer "is it correct"; benchmarks answer "what does it cost, and where".
Timings are machine- and load-dependent, so they make bad assertions — nothing
under `benchmarks/` runs in `pytest` and nothing there can fail a build. The
correctness suite stays quick (546 tests in about 20 s on windows-amd64, 2026-11-24) because
no large dataset is allowed into `tests/fixtures/`.

### Why two harnesses

The Python harness measures what a caller waits for; the native harness
measures the algorithm. Their difference is the bridge, and for the
microsecond-scale functions that difference *is* the finding — `redistribute`
and `build_turn_waypoints` both turned out to be 97–98% bridge. Without the C++
harness the Python one is largely measuring itself, and real scaling behaviour
(`redistribute`'s clean 4.6 ns per output point) stays invisible under ctypes
overhead.

The native harness adds no timing entry points to the shipped DLL. It compiles
the same sources a second time into its own executable, so the production API is
never shaped by measurement.

### Why each function gets a different axis

Not one table copied four times — the parameter that drives cost differs:

| Function | Axis swept | Why |
|---|---|---|
| `sort_points` | n × 2-opt on/off × dataset | Sizes and `knn_k`/`max_passes` kept fixed across runs so tables stay comparable |
| `sort_curves` | n straddling 10,000, plus `if_flip` | 10,000 was where the 2-opt implementation used to switch; the sizes are kept so the rows stay comparable with baselines recorded while it did. `if_flip=False` makes the native side skip 2-opt entirely |
| `redistribute_arc_lengths` | input n, output density, corner count | Pure 1D marching, no kd-tree — which axis dominates was an open question |
| `build_turn_waypoints` | `theta_max_deg` × turn geometry | One call is microseconds, below timer resolution, so it is timed in batches of 2,000 |

The sort groups carry a further `data` column naming the input distribution.
That axis is orthogonal to n: it varies what the input *looks like* rather than
how much of it there is, which is what makes the greedy phase's kd-tree
behaviour visible at all. Uniform scatter is the friendliest case a kd-tree can
get, so a sweep over n alone cannot tell you whether the algorithm degrades on
real geometry.

Tables report the **observed** `out_n`, measured outside the timed region,
because the declared knob and the actual work can diverge: `theta_max_deg` only
*caps* the per-waypoint turn, so a straight run produces 2 waypoints whether the
cap is 30° or 1°.

### Why `redistribute_arc_lengths` sweeps input and output separately

The design guess was that output density dominates. The first run said input
size did, by a wide margin — which is what exposed that the wrapper was
marshaling an array the native side then ignored. Two independent sweeps are
what made that separable: one holds the band fixed so `out_n` stays constant
while input grows, the other holds input constant while the band moves `out_n`.
The observed `out_n` column is how you check each control actually held.

### Why fixtures are sampled, not sliced

A slice of a design is one *region* of it, so n=1,000 and n=64,000 would have
different characters and the scaling exponent would be meaningless. Seeded
sampling keeps the distribution — clustering included — comparable across n.
Sampling also preserves the file's own order, because input order is itself
under test; `random.sample` returns picks in random order, which would silently
turn `points_zigzag` into `points_grid` at every n below the file's length.
This is implemented and commented in `sample()` in `benchmarks/python/cases.py`.

### Why `uniform` stays the control

When a measurement moves, you need to be able to tell whether the algorithm
changed or the data did. Uniform scatter is the reference every other dataset is
read against, so it is never replaced — only added to. `points_uniform.json`
exists so the control is the same bytes on every machine rather than depending
on `random.Random`'s implementation, and `uniform` is a reserved label so a
fixture and the generator can never both claim it.

### Why the synthetic set varies two axes independently

A generator that changes spatial distribution and input order at once cannot
tell you which one moved the number. `points_grid` and `points_zigzag` share one
lattice and one seed and differ *only* in output order, so the time between them
is attributable to order alone; measuring `zigzag` on its own would confound
order with lattice structure. `points_zigzag_s10` (10% of positions permuted)
sits between them, so the three give a curve rather than two endpoints.

An already-sorted input is a deliberate measurement, not a mistake: it is the
lower bound, and it asks whether existing order is detected at all. It is only
misleading when unlabelled, and the `data` column names it.

The generator parameters and the density-contrast formula live in
`benchmarks/synth/make_fixtures.py`, and every generated file repeats its own
settings in a `params` block, so the datasets stay interpretable if the script
goes away.

### Why the windowed 2-opt was removed

`sort_curves.cpp` used to carry two 2-opt implementations: the exhaustive O(n²)
pass, and a windowed one that tested only the `WINDOW_K = 500` spatially nearest
candidate edges per edge, via a second kd-tree over tour-edge midpoints. It
switched between them on a hardcoded `TWO_OPT_WINDOW_THRESHOLD = 10000`, with no
override, which also meant the two could never be measured at the same n — the
threshold was unfalsifiable. A `two_opt_mode` parameter (0 = auto, 1 = forced
exhaustive, 2 = forced windowed) was added to make the comparison possible, and
that comparison is what retired the whole thing.

**What was measured.** All from `benchmarks/results/`, all uniform data, one
seed. Windowed's tour against exhaustive's at the same n, both at 10 passes:
+6.4% at n=12,000, +12.9% at 25,000, +18.6% at 50,000, for speedups of 1.21×,
2.59× and 4.74×. The shipped comment claimed K=500 held the loss to ~2%; it was
wrong at every size measured, and wrong by an order of magnitude at 50,000, the
size it was written for.

**Two candidate explanations, both tested.**

The first was that the comparison was unfair: `max_passes` is a cap, not a
count, so "10 passes each" might mean different things. It did.
`sort_curves_passes` showed exhaustive converging on its own near pass 13-16
while windowed was still gaining 4.4% between passes 10 and 20 — it was being
cut off less than half way. But equalising does not rescue it. Compared by wall
time instead of by passes, exhaustive still dominates: at n=50,000 windowed
needs 20 passes and 77 s to reach a tour exhaustive reaches in **one** pass and
19 s. Twenty times the passes to match one, at five times cheaper per pass, is a
4× net loss.

The second was density, and it is the more interesting one. Every sweep packed
more segments into the same 1000×1000 square, so n and density rose together —
and windowed's window is the K *nearest* edges, whose physical reach shrinks as
density rises. `sort_curves_density` grew the extent as √n instead, holding
segments per unit area fixed (also the realistic case: more fills usually
means a bigger design, not a tighter one). Density explained about a third of
the degradation at 50,000 — 18.6% became 13.3% — and no more. The gap still
roughly doubles from 12,000 to 50,000 with density held constant.

**The structural reason, which is why no tuning was attempted.** K is fixed
while n is not, so K's *coverage* falls as the problem grows: 500 candidates out
of 2,000 edges is 25%, out of 50,000 it is 1%. Tour quality tracks that fraction
almost monotonically across all six sizes measured. Degrading with scale is
therefore the design, not a mis-set constant.

**And an inference, not a measurement:** widening K would buy quality back only
by giving up the speed that was the entire point. Each pass does one k-NN query
per edge, so cost grows with K — at n=50,000 windowed already tests 50× fewer
pairs than exhaustive while running only 5× faster, meaning query overhead
already dominates. A K large enough to matter would plausibly make it slower
than exhaustive *and* worse. That was not measured, because the outcome it
predicts is a path that is dominated either way.

**What was kept.** The removal cost nothing in capability: the fast end belongs
to `use_two_opt=False`, which answers in 1.37 s at n=50,000 where windowed's
first pass takes 4.95 s, and the quality end belongs to exhaustive. Windowed
owned only a narrow band between them, reachable only by a caller who already
knows both their tour size and their time budget — which a shipped plug-in
cannot ask of anyone. The code is in
`native/archive/sort_curves_v2_with_windowed_2opt.cpp`; the groups that judged
it (`sort_curves_crossover`, `_density`, `_passes`) have been retired from
`cases.py`, and their results remain in `benchmarks/results/`.

**The defect underneath all of this**, worth naming separately from the numbers:
a constant in the source was choosing speed over quality on the caller's behalf,
in a range where the caller could neither see the choice nor decline it. That
would have been wrong even if windowed had been good.

### Why the 2-opt search is pruned, and why that is not windowing again

Having just removed one scheme that skipped candidate pairs, the obvious
question about the one that replaced the exhaustive scan is what makes it
different. The answer is that this one skips only pairs it can *prove* are not
improving.

A 2-opt move removes the gaps after positions i and j and reconnects them, so it
pays only when the two new edges are together shorter than the two old ones. If
both new edges were longer than the old edge each is measured against, their sum
would be too. So every improving move satisfies

    d(exit_i, exit_j) < gap_i    OR    d(entry_i+1, entry_j+1) < gap_j

and each half is a ball query the endpoint kd-tree — already built for the
greedy phase — can answer. Two scans are needed rather than one, because the two
radii belong to opposite ends of the move and neither alone is complete.

**The difference from windowing is where the number comes from.** `WINDOW_K =
500` was a constant, so its coverage fell from 25% of candidates to 1% as n
grew, and the moves it dropped were real ones. Here there is no constant: the
radius is the tour's own gap length. Nothing is dropped that could have helped,
and the search narrows only as the gaps shorten — which is the objective, not a
sacrifice.

**Verified, not argued.** A tour the pass has *converged* on must contain no
improving move at all, which an exhaustive O(n²) scan can check directly. Across
uniform, clustered and zigzag inputs at n = 500, 4,000 and 16,000, the scan
finds zero remaining in all nine tours. The check must raise the pass cap high
enough that the loop ends on convergence — a tour cut off at `max_passes`
legitimately still has improving moves and would fail for the wrong reason.

**What it costs and buys.** At n=16,000, 10 passes: 17.15 s to 380 ms on uniform
(45×), 17.06 s to 400 ms on clustered (43×), and 26× on already-sorted zigzag.
The ratio grows with passes — 8× at one pass, 45× at ten, 54× at twenty —
because the radii tighten as the tour improves while exhaustive pays the same
O(n²) every pass. Tour quality at the shipped cap came out slightly *better*
(0.56% and 0.80% shorter), which is luck of a different search order, not a
claim of the method.

**Two things it does not preserve, both worth knowing before quoting old
numbers.** The tour is not the same: both versions take the first improving move
they meet and the kd-tree meets them in a different order, so the two walk to
different local optima and no recorded travel figure reproduces to the digit.
And low pass counts got worse, not better — 7.7% worse at one pass, 3.1% at
three, 0.6% at five — because each position now applies at most one move per
scan, so a pass pushes less far while costing far less.

### Why the greedy walk keeps live counts in the static tree

Once 2-opt was pruned, the greedy walk was most of both sort functions, and it
scaled worst: placed points stayed in the kd-tree, so a query near a used-up
region fetched them by the thousand only to skip them. The fix is the same kind
of pruning as 2-opt's: each node counts its unplaced points, and a subtree
whose count is zero is skipped, because it provably cannot hold the answer.

**Why not nanoflann's own removable trees.** The vendored nanoflann has two.
`KDTreeSingleIndexDynamicAdaptor` hides removed points only inside leaves, so it
still walks into subtrees that are empty. `KDTreeSingleIndexIncrementalAdaptor`
does skip dead subtrees, but it is a second tree (2-opt still needs one holding
every point), it stores one point per node behind pointers, and its different
shape would break ties differently. Counts beside the existing static tree keep
one tree, keep its leaf-of-10 layout, and walk it in nanoflann's own order —
which is what makes the output bit-identical rather than merely as good.

**Verified two ways.** Old and new DLLs were run side by side on 1,200
`sort_points` and 912 `sort_curves` configurations (every fixture, a 3D
lattice, heavy duplicates, n from 1 to 64,000, both start points, 2-opt on and
off, `knn_k` 12 and 1): zero differences. Ad hoc, not committed. The committed
guard is `test_greedy_step_*`, which checks every step against a brute-force
nearest; breaking the zero-count skip makes all of its cases fail.

`knn_k` now sizes nothing. It stays in both signatures so the ABI and every
caller are unchanged.

### Why shatter's broad phase is sweep and prune, not Bentley–Ottmann

`shatter_at_crossings` used to test every pair, and almost every test was
wasted: 0.15% of pairs at n=2,000 produced anything. The replacement only
changes *which* pairs reach `segment_contact_param` — boxes sorted along one
axis, an active list, a box-overlap test on the other — and leaves the
predicate, its arguments and the output stage alone.

**The pruning is the same kind as 2-opt's: provable, not tuned.** Every contact
the predicate can accept puts a point of one segment inside the other's box
widened by `max(touch_tol, EPS)`, the widening `on_segment` itself applies. The
boxes are widened by twice that plus a rounding margin scaled to coordinate
magnitude. Too wide costs a few predicate calls; too narrow would drop contacts
silently, so the margin errs one way only.

**Verified, not argued.** The output is not merely close to the pair loop's, it
is the same bytes: the higher index is always passed as `AB`, so each contact
gets the same `t`, and the caller sorts each segment's contacts anyway. An
ad-hoc run built both DLLs and compared them across 675 configurations —
random, polylines with owners and `test_self` both ways, hatching, exact
T-junction lattices, seven lines through one point exactly and 1e-7 apart,
zero-length and collinear segments, coordinates near 1e7, three gaps and three
tolerances — with zero mismatches. The committed guard is
`test_native_broad_phase_finds_every_contact_the_pair_loop_does`, and it was
checked against a deliberately broken pad: the lattice cases fail, the random
ones do not. Float-random input almost never touches exactly, which is why the
lattice cases are there.

**Why not Bentley–Ottmann**, which is output-sensitive at O((n+k) log n) and
the textbook answer. Its status structure must order segments strictly by their
height at the sweep position, and this function deliberately accepts contacts
within `touch_tol`, three or more lines through one point, and endpoints resting
on segments — each a place where that order is undefined, and each a separate
event-handling case to get right. Sweep and prune needs none of that, because
the exact question is still answered by the predicate it already trusts. B–O
would only win where many boxes overlap without their segments meeting — long
segments at shallow angles — and no such input has been measured.

**One mistake worth not repeating.** The first version collected every contact
in one list and sorted it. On a 4,000 × 4,000 cross-hatch, where the contact
count is itself quadratic, that sort made the broad phase *slower* than the pair
loop it replaced (ad hoc, windows-amd64: 1,148 ms against 690 ms). A bucket per segment
brought it back to parity, which is the most any method can do when the output
is O(n²). Uniform scatter cannot reveal this, and the committed group still has
no such case.

### Point in curve, and where it cannot match Rhino's

A cheaper answer for the case that actually comes up: many query points against
a closed curve, all of them already in one plane. Grasshopper's own Point In
Curve stays more general — it detects a plane per curve and decides the boundary
analytically against the NURBS — and this does not cover those; it aims at the
same semantics inside that narrower case, at a far lower cost per query point.
This takes one closed curve and always will. Several curves is a *separate*
function, the way Grasshopper splits Point In Curve from Point In Curves, and
not a restriction to be lifted here: that one also reports which curve contains
each point, and this export has no output for it. So it got its own export,
`point_in_curves`, its own component and ABI 4, and `point_in_curve` refuses a
polyline count other than 1 permanently rather than pretending the generality
is there.

**`point_in_curves` stops at the first containing curve in input order.** The
two exports share one classification core and one validation path; the plural
adds a loop over the polylines per point and an index output. A point several
curves contain — nested curves, or two sharing an edge — answers for whichever
is listed first, on the boundary or inside, and the loop stops there. That is
the cheapest rule, since a hit ends the scan, and it is Rhino's: checked
side by side on 2026-11-16 with a donut, outer at index 0 and hole at 1. A
point in the hole is inside with index 0 from both components; a point in the
ring, inside, index 0; a point on the outer, coincident, from both. Nothing
combines parities across curves — Rhino treats every closed curve as its own
test and answers inside when any one contains the point, and so does this.

**The curve never crosses the boundary.** `point_in_curve` takes 2D vertices and
2D query points, nothing else; the C# layer discretizes the curve and projects
both into the working plane first. That keeps the native side free of CAD types,
as every other export is, and means the projection is done once for all query
points instead of once per test.

**Discretization is by chord height, not by count.** `Curve.TryGetPolyline`
first — a curve that is already a polyline gives its exact vertices and the
discretization error is zero — otherwise `Curve.ToPolyline` with a chord-height
tolerance. `DivideByCount` was rejected: equal spacing has no error bound, so
nothing could be claimed about how far a classification near the boundary might
be wrong. Chord height bounds it directly, which is what makes the tolerance
argument meaningful.

**The bounding-box rejection gives up nothing.** `dist_to_box` is a lower bound
on the distance from a query point to every point of the polyline, because the
polyline lies inside the box. Past `tol` the point can therefore be neither
coincident with the boundary nor inside it, and the box decides it outright. The
answer is the one a full scan would give — not a constant traded for speed, in
the sense *Pruning must be provable* means.

**`P'` is the point on the plane, not the point on the curve.** Rhino's own
component outputs the query point projected onto the curve's plane, and this one
matches it. A first version returned the nearest point on the *boundary*
instead — a third, unrelated location — on the theory that it would serve the
conformance test's "how far off the boundary was each disagreement". Two things
were wrong with that. The reference for a disagreement with Rhino is the
distance to the real NURBS curve, which `Curve.ClosestPoint` gives and the
discretized polyline does not, so the number it produced was the one carrying
the very error being explained. And it cost: the nearest point needs the full
edge scan whether or not the bounding box had already answered, which disabled
the rejection above for every query point. `P'` as the plane projection costs
nothing — the C# layer computes it to call the native side at all — so
`point_in_curve` returns only the classification, and the box rejection is live.

**Tree matching differs from Rhino's with a flat list of curves.** `C` is item
access and `P` is list access (the points are batched into one native call), so
two flat curves give two branches, each testing every point. Rhino's component
takes both as items, so its longest-list matching tests most points against the
last curve only. Graft `C` and the two line up branch for branch — do that in
any conformance comparison.

**No per-curve plane.** Rhino's component detects a plane per curve. This one
takes an optional `Plane` input and defaults to world XY, because
`point_in_curves` has to measure every curve in one plane for containment
between them to mean anything, and a per-curve plane would make that incoherent.

**Where the answers will differ.** Two gaps, both known and neither fixable
within this design:

- *Coincident.* Rhino decides it analytically against the NURBS; here it is
  "within the band of the discretized polyline". **The band is never narrower
  than the chord tolerance** for a curve that had to be flattened. That floor
  was added on 2026-11-16 after the first side-by-side in Rhino: a point placed
  exactly on a circle came back *outside* with `T` at its default of 0, because
  the arc bulges outward from the chord it was flattened to, and a 1e-9 band
  around the chord does not reach it. The polygon is only known to within `Ct`
  of the real boundary, so a point nearer than that cannot honestly be called
  inside or outside, and calling it coincident is the one answer that is true.
  A curve that is already a polyline has exact vertices and keeps `T` as given.
  Past the band, inside and outside should agree with Rhino everywhere, so the
  disagreements are expected to be points lying nearer the true boundary than
  the discretization error — which is what the conformance test measures,
  recording each disagreement's distance to the boundary rather than a bare
  pass rate.
- *Per-curve planes*, as above.

**A collapsed projection is reported, not refused.** When the curve's plane is
near perpendicular to the working plane, the projected polygon encloses almost
no area and containment stops meaning anything. The export returns
`PIC_WARN_FLAT_AREA` and still answers, rather than failing a whole solve over
one degenerate curve. The threshold is relative to the polygon's own bounding
diagonal, so it is scale free, and it can only raise a warning — never change a
classification.

**Why the crossing count is half open.** The span test is
`(y0 > q.y) != (y1 > q.y)`, and neither comparison may be relaxed to `>=`. A
ray through a vertex meets two edges there; an inclusive test counts both,
flips the parity twice, and reports an interior point as outside. Half open
gives the vertex to whichever edge has it as its lower end, so exactly one of
the two counts. `test_ray_through_a_vertex_is_not_double_counted` is what holds
this in place.

The boundary is decided before the parity, by `nearest_on_polyline` against
`tol`, so a point lying *on* an edge never reaches the crossing count and those
strict comparisons are never asked to settle it.

**Current state.** Both exports ship with their components, checked side by
side against Rhino's pair on 2026-11-16, and their tests pass —
`test_point_in_curve.py` for the core (validation, the box rejection, the
boundary within the band, a ray through a vertex, a concave shape) and
`test_point_in_curves.py` for what the plural adds (the index, input order,
nesting, a shared edge). What is outstanding is in *Still open* below, not
here — this section says how the thing works, and a second copy of the todo
list is what let `src/gha/README.md` claim two shipped components while seven
did.

**Where the speed comes from.** Two things, and the second arrived a few hours
after the first was measured. The plane transform happens once for the whole
list rather than per test, and no per-curve plane is detected — that was the
whole claim up to `20261116-point_in_curve-heavy`, where the classification
itself was brute force: every query point inside the bounding box scanned all
V edges twice, O(n·V), 35.8 ms natively at n=8,000 against V=1,000. The sweep
below replaced that the same day; `20261116-point_in_curve-yindex-heavy` is
the reading after it, 0.72 ms for the same row.

### Why the point-in-curve scan is swept in y

Both per-edge tests only ever care about edges near the query's height. The
ray crosses an edge only if the edge's y-span contains `q.y`; an edge within
`span` of `q` has `|dy| <= span`, so its y-span widened by `span` contains
`q.y`. The widened condition covers both, so one active set serves both scans:
query points are sorted by y, edges enter the set at `ymin - span` and leave
past `ymax + span`, and each query runs the unchanged per-edge tests over the
set alone. An edge never in the set could not have crossed the ray or come
within the band, so the answer is the every-edge scan's, edge for edge — this
is *Pruning must be provable*, not a heuristic. The coincident test also stops
at the first edge within the band, because it answers yes or no, not a
distance.

A sweep rather than an interval tree or a y-bucketed grid for the reason
shatter's broad phase is one: it is the idiom already in the repo, it has no
tuning constant, and a grid's memory is V times the bins for an edge that
spans them all — exactly the comb's edges.

**Verified, not argued.** `test_point_in_curve_pruning.py` holds a plain
Python scan of every edge, with the same per-edge arithmetic, and compares it
with the native result over inputs built to crowd the places a wrongly
skipped edge would show: points on edges, just inside and just outside the
band in x and in y, level with a vertex and a band above and below it, a
circle, a star, a comb, a tall thin box, four tolerances. With the sweep's
exit height narrowed instead of widened — edges leaving the set while still
within the band of points below them — 20 of 21 cases failed; restored, all
pass. The plural is checked against the singular curve by curve on
overlapping shapes, since it runs the same sweep per curve over the points
earlier curves have not claimed, which is both the first-hit rule and the
early stop.

**What it bought, and what it did not.** On the circle, 50× at V=1,000 and
412× at V=16,000, because the active set is 2 whatever V is; through Python
the call is now bridge-bound, 0.72 ms of native work under 3.5 ms of
marshaling. On the comb, 1.4×: every tooth spans the one band, so most of V is
active at every query and the sweep has little to skip. That is why the shape
axis was in the baseline before the sweep existed — the number says what the
sweep did, not what the shape always was. A wider `tol` widens every edge's
window and so the active set: `tol = 100` on a circle of radius 400 costs 2.1×
the `tol = 0` row through Python, where before the sweep it cost nothing.

### Why results are only quoted from committed runs

`docs/benchmarks.md` quotes nothing that is not backed by a file in
`benchmarks/results/`. Several earlier findings were recorded only in prose from
runs that were then overwritten, and when the committed baseline finally
arrived, two of them did not survive contact with it — the numbers disagreed and
one conclusion ("corner handling is superlinear") was simply wrong. Every result
file carries an environment block and a SHA-256 prefix of the binary; CI does
not validate that the committed binary is current, so the hash is the only thing
tying a number to a build.

Read that hash as a fingerprint of one file, not of one source revision. MSVC
stamps a build timestamp into the binary, so recompiling identical sources gives
a different hash — measured, not assumed: the pruning work built the same
`sort_curves.cpp` twice and got `657faa5468b2434e` and `b69a189822a4c2ab`. The
hash can therefore tell you two result files ran against different binaries, but
never that a binary matches the source it came from. Only the committed DLL
itself does that, and only if it is committed alongside the results.

## Grasshopper plugin (`src/gha/`)

### Why C# and P/Invoke, not Python script components

The install target is two files in `Grasshopper/Libraries`, with no Python
environment to set up. The Python layer (`native_bridge.py`, `misc.py`,
`geometry_utils.py`) stays anyway: it is what `pytest` runs, and pytest is the
only verification that exists outside Rhino. The GHPython shells in
`src/gh/*_component.py` stay too, beside their C# twins: they hot-reload on
edit, so a structural change can be tried in Rhino without rebuilding the
plug-in, which is how the coverage path's stages were worked out. They may
move to a branch of their own later; they are not deleted when the C#
component is checked.

### Why the library is loaded through a resolver

A plain `[DllImport]` probes Rhino's own directory and `PATH`, never the folder
the `.gha` sits in, so a correctly installed library is not found.
`NativeLibraryLoader` loads it from the plugin's folder and hands that handle to
every `DllImport` in the assembly. The folder comes from `Assembly.Location`,
which is empty when Grasshopper's "memory load" option reads the `.gha` as bytes.
The fallback for that case, `GH_AssemblyInfo.Location`, can only be exercised
inside Rhino and has not been yet.

The loader also checks that every export the components call is present, so a
stale binary gets one clear message instead of `EntryPointNotFoundException`
halfway through a solve.

### Why the binary carries an ABI version

An export being present says nothing about its arguments. ctypes and P/Invoke
both push what the wrapper declares and trust the binary to agree, so a wrapper
one revision away from its binary does not fail — it reads and writes the wrong
memory, which inside Rhino is a crash with no message. Three things make that
likely here rather than theoretical: the binaries are committed separately from
the sources, the dylib can only be rebuilt on a Mac, and CI never loads the
committed ones.

`pica_abi_version()` in `abi_version.cpp` returns one integer, and both
wrappers compare it with their own copy at load time and refuse the binary if
it differs. The number is bumped by hand, in three places, whenever an exported
signature changes or an export is added or removed; `tests/test_abi_version.py`
fails if the three disagree. What it cannot catch is a signature changed
*without* a bump — the number records a decision, it does not derive one.

### Why some component behaviour is not obvious

- **`D` is measured in C#.** The component takes the length of the sorted
  path itself (`PicaCore.PathLength`), from the previous branch's last point
  when `Continuous` is on.
- **Points are read as `GH_Point`, not `Point3d`.** A null item in a `Point3d`
  list arrives as the origin, so a skipped point would silently become a real one.
- **The list inputs are `Optional`.** Otherwise Grasshopper emits its own
  missing-input warning and never calls `SolveInstance`, so the empty-input Remark
  could not happen. Since 2026-12-09 the same holds for an item input with no
  default (Spacing, Clearance, Step): Fen did not want a component with
  nothing connected to turn yellow. Unconnected, it gives a Remark naming
  the input, read after the curves so an empty component says only that it
  has no curves.
- **The "tested limit" notices are measured.** Each is a Remark, raised per
  branch, above the largest n in a committed run: 64,000 points
  (`baseline-windows-amd64-20260915-heavy`) and 50,000 curves
  (`baseline-windows-amd64-20260914-sort_curves_prune_check-pruned-heavy`).
  They started as placeholders — 50,000 from an ad-hoc run, 10,000 borrowed
  from a threshold that measured something else entirely — then sat at 16,000
  until pruning made the larger runs affordable. Worth remembering before
  quoting any number that has not been re-checked against a committed run.

### Contracts

Component GUIDs are permanent, and new ports are appended, never inserted. A saved
`.gh` file finds a component by GUID and its wires by port index. The library GUID
in `PicaInfo` is permanent for the same reason.

## CI and builds

Moved from the README, which now carries only the short version.

### Runners

| Runner | Toolchain | Role |
|--------|-----------|------|
| `windows-latest` | MSVC | deployment target |
| `macos-latest` | clang++ (arm64) | deployment target |
| `ubuntu-latest` | g++ | portability guard |

`fail-fast` is off, so one platform breaking still reports the other two.

### Why Linux, when Rhino cannot run there

The `.so` it produces is thrown away — nobody ships it. The job earns its place
as a *third toolchain*: a different standard library catches code that merely
happens to compile under the other two. It already has. Vendored nanoflann uses
`std::thread` and `std::mutex` without including `<mutex>` or `<thread>`, leaning
on transitive includes that MSVC and libc++ provide but other implementations do
not. Two platforms would never have surfaced that.

It is also the cheapest guard available: ~10s per run, against ~28s for Windows.

### What CI does not cover

- **`rhino_utils/`, `gh/` and `gha/`** — they need RhinoCommon, which no runner has. Verified by hand in Rhino.
- **Intel macOS** — GitHub no longer allocates those runners (jobs queue until the 24h limit, then cancel). Built and tested locally on an Intel Mac instead.
- **The committed `.dll` / `.dylib`** — CI compiles its own, so a green badge says nothing about whether the binaries in this repo are current, or built for the right architecture. Rebuild and re-commit them whenever the C++ changes.
- **Undefined behaviour all three toolchains happen to tolerate** — passing on three is evidence of portability, not proof of it.

CI also builds macOS for the host architecture only; the universal binary in
Build is for distribution, and only its native half could be executed anywhere.

### The macOS universal binary

Both `-arch` flags are required on macOS. Without them clang builds only the
host architecture, and the result fails to load in Rhino 8 on the other one —
it runs natively on Apple Silicon, not under Rosetta. Either Mac can build the
universal binary; only the host architecture can be tested locally, and CI's
arm64 runner covers the other half.

### What the tests assert

The sort tests assert the result is a permutation of the input and that travel
distance never exceeds the input order's, and, with 2-opt off, that every greedy
step takes a nearest allowed point (checked by brute force). The redistribute test asserts the
output spans the full arc length, increases strictly, reproduces every corner
exactly, and keeps step sizes within `[low, high]` — except the final step onto
`total_length` and steps rescaled to land on a corner, which the native side
breaks the band for by design. The turn test asserts both ends stay pinned to
their extend points and that no waypoint turns by more than `theta_max_deg`
(see *Watch out for* in the README). Functions added since — shatter, point in
curve, the coverage path, resample on lattice — say what their tests check in
their own sections above, under *Verified*.

## Future directions

### What the first full baseline settled

- **The `sort_curves` greedy jump between n=8,000 and 12,000 did not
  reproduce.** The ad-hoc run (windows-amd64) that showed ~3.7× the time for 1.5× the input gave
  1.9×, then 1.18× on to 16,000. Treat the original as an artifact.
- **Direction-fixed mode is not slower.** `if_flip=False` beat the flip-enabled
  greedy path at every n measured (153.4 ms against 218.8 ms at 16,000), which
  is what intuition predicted all along.
- **The windowed 2-opt quality claim was refuted**, and the implementation
  removed — see "Why the windowed 2-opt was removed" above.

### Still open

- **`redistribute` at `out_n = 102`** is slower on the Python side than the
  `out_n = 367` row, while the native row is perfectly in line. Bridge-side,
  unexplained, worth one rerun before theorising.
- **Most groups are `uniform`, one seed.** The conclusions above are
  directional and the effect sizes are large, but no seed sweep has been run.
  The sort groups are the exception, and this bullet said otherwise until
  2026-11-02: `baseline-windows-amd64-20260915-heavy` runs `sort_points` on all
  seven point fixtures (grid included) and `sort_curves` on clustered and
  zigzag, at every size. The hardest clustering costs 10–20% over uniform.
  Shatter, redistribute and the turn builder are still uniform-only.
- **`max_passes = 10` is enough for every shape, and is no longer a speed lever.**
  The worry was that some structure converged more slowly than uniform and was
  being cut off unseen. `sort_curves_convergence` says not: against each shape's
  own 20-pass tour, 10 passes gives up 0.04% on uniform and 0.01% on
  clustered_100x, while zigzag arrives already 2-opt-optimal. Clustered
  converges *faster* than uniform in relative terms — the opposite of the
  concern. **But the trade-off half of this bullet was invalidated within hours
  of being written**, and that is the part worth remembering: it said cutting to
  5 passes cost 1.11% for half the runtime, measured against the exhaustive
  implementation that pruning then replaced. On the pruned search the same cut
  costs 0.6%, three passes costs 3.1%, one pass costs 7.7%, and none of it buys
  much, because a pass is now 45× cheaper and the whole sweep finishes in under
  half a second. Tuning `max_passes` for speed is no longer a question worth
  asking at n=16,000.
- **The cap does not get shorter as n grows**, which was the live worry once
  pruning landed: pruned 2-opt trails until it converges, so a cap that is
  generous at 16,000 and short at 50,000 would hand large jobs an unconverged
  tour with nobody able to see it. Measured instead of assumed, in
  `...-convergence-pruned-extended-heavy`. Every shape at 16,000 and generated
  uniform at 50,000 converge by **20** passes, with 30 and 50 not moving a
  digit. The shortfall at the shipped cap of 10 is 0.14% at 16,000 and 0.147% at
  50,000 — the same, not worse. Going to 20 costs 64 ms at 16,000 and 140 ms at
  50,000.
  Two limits on that: the curve fixtures hold 16,000 rows, so 50,000 could only
  come from the generator and is therefore uniform — how a clustered 50,000-curve
  job converges is still unmeasured. And most 50,000 rows ran once, so their
  timings carry noise; the travel figures are deterministic and do not.
  **The cap was raised to 20 on the strength of this**, not for speed but
  because convergence is what makes pruning's one weakness structural rather
  than empirical: it trails the exhaustive pass only while unconverged, so a cap
  that always reaches convergence removes the failure mode instead of clearing
  it by a margin that happened to hold on the shapes measured.
- **Two numbers spell "max passes", and the split is deliberate.** Every shipped
  caller is 20 — `sort_curves_native`, `sort_points_native`, both Grasshopper
  components, both GHPython shells — because 20 is where every shape measured
  converges, and a pruned search is only ever the worse of the two
  implementations while it is still unconverged. The cap is there to guarantee
  the search finishes, not to ration time; it costs milliseconds.
  `benchmarks/python/cases.py` stays at 10 and is the one place that must not
  follow: it is the constant every recorded baseline was taken with, so moving
  it would silently make the sort groups incomparable with their own history.
  Points arrived at 20 later than curves, and the reason is worth keeping. While
  `sort_points` still ran the exhaustive pass, doubling its cap would have
  doubled a 248.68 s solve on no measurement at all — a real objection, and it
  expired with the implementation on 2026-09-15 rather than losing an argument.
- **`sort_points` never got a windowed path, and no longer needs one.** It was
  the function that could not take a large input — cleanly O(n²), 2.20 s at
  n=8,000 rising to 248.68 s at 64,000 — and the lever looked like `max_passes`
  or a different algorithm. It turned out to be neither: the pruning rule ported
  from `sort_curves` unchanged, because the move is the same shape, and 64,000
  points went from 248.68 s to 1.50 s with the tour 0.94–1.31% *shorter* across
  six seed-paired rows. The greedy phase then became the expensive half of
  both functions, and on 2026-11-06 got its own pruning (see *Why the greedy
  walk keeps live counts*): 64,000 points now take 588.9 ms in all, 76.0 ms of
  it greedy. **2-opt is the expensive part again**, at 77–87% of the call.

- **`shatter_at_crossings` is now bridge-bound, probably.** With the broad
  phase the Python call at n=16,000 is 42.3 ms
  (`baseline-windows-amd64-20261102-shatter-sweep-heavy`), and an ad-hoc native
  timing put the C++ at about a tenth of that. The group has no native-harness
  row because the bridge used to be under 0.1%; that reason expired with the
  pair loop. Add the row before optimising either side.

- **Coverage path: the base layer and the joins, ported to C++
  (2026-12-26).** `router.hpp` follows the Python step for step, node
  and link order included, so plans are identical: the native-vs-Python
  tests pass, and on 80 random plans (40 inputs, along and grid) every
  order, piece and length matched to the bit (ad hoc). No export changed,
  so the ABI stays at 10; the DLL is the CI build of the port, and the
  36-hole `plan_coverage_along` row is back in `cases.py`. Ad hoc,
  darwin-x86_64, a busy machine: 21 curves of 400 points on a plate with
  4 holes 0.19 s native (3.9 s Python), 9 holes 0.67 s (63 s), 36 holes
  80 s native, travel 809, nothing shown; before the layer, 9 holes ran
  over 50 minutes in the fallback and 36 never finished. Python on the
  40 inputs: along 64 s against 3.9 s native, grid 58 s against 3.4 s.

- **Coverage path: the base layer made easy plans slower (2026-12-28).**
  `baseline-darwin-x86_64-20261228-coverage-heavy` against
  `…-20261223-coverage-heavy`, same Mac: travel fell in every
  `plan_coverage` and `plan_coverage_along` row that has any, mostly by
  30–50%, visible went to 0 everywhere, and the 36-hole along row now
  finishes (77 s, 96 cells). But time grew most where the plan is
  easiest or the input densest: `plan_coverage` holes0, one cell and no
  travel, 1.5 ms → 60 ms; spacing0.125 (1801 lines) 86 ms → 2.1 s;
  hole_v384 90 ms → 1.8 s; holes36 65 s → 154 s. Only the rows that used
  to fall back got faster (along holes9 3.1 → 1.9 s, holes16 7.5 →
  4.7 s). `resample_on_lattice`, untouched, ran about 1.5× faster in the
  second run, so between the two runs differences under about 1.5× may
  be the machine; 20–40× is not.

  *Where the time goes (2026-12-29, ad hoc, native, instrumented copies,
  load 2.5–7).* Two places. (1) Building the base layer, on dense
  input: per cell, visibility for every pair of nodes, O(n²), then the
  Gabriel test of every pair against every node, O(n³), which looked up
  visibility before the cheap distance test. spacing0.125, cells of up to
  213 nodes: build 2.33 s, 1.94 s of it Gabriel; holes0, one cell, no
  route at all: 71 ms, all build. (2) The routes of the order search, on
  many cells: the build is 0.16 s of 169 s at 36 holes. The search made
  about as many routes as before (620,230 against 571,510) but each cost
  2.4× (259 µs against 109 µs): Dijkstra 1.7× (a graph 1.2–1.6× larger)
  and the rest 5.5×, the shortcut now run on every goal of every cost
  query (path pieces looked up pair by pair), `visible`, and a copy of
  the node array per route. At 9–16 holes the routes fell by 30–75%,
  which is why those rows got faster.

  *Done (2026-12-29), output unchanged:* the Gabriel test looks only at
  the nodes in the circle's x-range, distance first
  (`test_the_gabriel_box_links_what_testing_every_node_links`, which
  fails with the range deliberately narrowed), and the base layer is
  built at the first route, so a plan that routes nothing never builds
  it (`test_a_plan_that_routes_nothing_builds_no_base_layer`). 80 random
  plans identical to the previous commit, Python and native. Ad hoc,
  native: holes0 75 ms → 1 ms, spacing0.125 2.9 → 0.9 s, hole_v384
  2.5 → 1.9 s, the rest unchanged. On a drawn region of one hole and 4–6
  cells, fill curves flattened to about 180 points each, ad hoc with
  Rhino open: 51 curves 168 → 125 ms, 201 curves 405 → 305 ms (29 and
  110 ms before the base layer); before this change its build was 80% of
  the plan, visibility 60% of the build.

  *Visibility, next (2026-12-29), output unchanged.* Of the pairwise
  visibility, `off_boundary` was 85% (`cut_spans` behind nearly every
  call, the memo rarely hit) and `sees_in` 15%; a third of all samples
  were malloc and free. Every edge test (`_contains`, `_sees_in`,
  `_cut_spans`) now meets only the edges on the squares of a per-cell
  grid that its box meets (`_EdgeGrid`; an edge whose box meets the
  query's shares a point with it, and that point's square is among both,
  since the square never decreases with x or y), each once, in no order:
  each test's answer does not depend on the order (`_cut_params` sorts).
  `test_the_edge_grid_finds_what_testing_every_edge_finds` checks every
  answer against testing every edge, and fails with the query a column
  short. Python scans cells under 64 edges plainly (faster there); C++
  always uses the grid, so every native test runs it. C++ also no longer
  builds cell sets that `off_boundary` never reads, and keeps the edge
  buffer between calls. 80 random plans identical, Python and native.
  Ad hoc, native, load about 4: the drawn region above 51 curves
  119–124 → 73–80 ms, 201 curves 277–301 → 208–215 ms (of which
  decompose and fill about 85 ms); hole_v384 1.66 → 1.12 s, spacing0.125
  0.83 → 0.64 s, holes4 168 → 149 ms. In Grasshopper, the C# Plan
  Coverage Along on that region, ad hoc: 51 curves 88–90 → 54 ms, 201
  curves 260 → 138 ms. Open: the per-route cost in (2),
  where on that region the shortcut over the lines' many points costs
  over ten times the Dijkstra; and on dense input `decompose_along`
  itself, 40% of the 201-curve call.

- **Coverage path, as of 2026-11-30.**
  - *An 83-cell region takes about 29 s natively on windows-amd64, no kicks,
    down from 56 s (2026-11-25, ad hoc, three runs each, medians; this
    machine's timings vary by up to a third).* Fen's own shape (528
    vertices, spacing 0.6), not committed; in Grasshopper at spacing 0.175
    with Resample On Lattice, 28.5 s. Every run gave the same plan. A full
    Python run counts 192,941 candidate orders, 3.17M rows and 1.67M route
    searches (the earlier "about 140k" came from a time-limited profile).
    A move shifts every cell between its old and new place, so the stretch
    to cost is long, and the same neighbour pairs are searched again with
    a filled set that differs by one far-away cell. Two changes, each
    leaving every plan identical:
    - `Router.costs` keeps each answer with the cells its search read
      and their state, and reuses it for any filled set that agrees on
      them: the search would take the same steps. Searches 1.67M to
      419k; native 56 to 38 s. `test_costs_reused_across_filled_sets_are_exact`
      fails when the read set is ignored.
    - In C++ only, constant overhead: the gap table as an array, each
      link's cells precomputed for the read set, the memo looked up
      without copying the filled set, `route`'s buffers kept, and moves
      kept as numbers rather than built orders. 38 to 29 s.
    Left: Dijkstra's inner loop, about 100 ns a link (`std::function`,
    each piece's cells on the heap); perhaps 10 s more, unmeasured.
    - A floor that keeps each cell's walk consistent across a
      candidate's changed stretch (`_gaps`, `_ahead`): the old one took
      each pair of cells' least gap on its own, letting a cell be entered
      and left at the same end. Kept in both, plans identical: on the 64
      synthetic plans of the comparison set, rows -40% in Python and
      native time 21.7 to 15.8 s; on Fen's shape no difference beyond the
      noise (medians 31.7 and 30.8 s).
      `test_spliced_cost_never_drops_an_order_that_wins` fails when the
      gaps are made 1% too high.
  - *The drops cut the visible travel by nine tenths on Fen's shape, and
    what is left does not survive the resample (2026-11-26, ad hoc,
    windows-amd64, one run each).* The shape is the version in Fen's
    Grasshopper file (an outer ring and ten holes, 800 vertices; the
    numbers above are on an older export), at spacing 0.175, angle 0,
    phase 0, link 0, no kicks:

    | | visible | parts | travel | native |
    |---|---|---|---|---|
    | before the drops | 11.07 | 8 | 1037 | 26.8 s |
    | with the drops | 1.00 | 11 | 835 | 35.6 s (34.5 s in Grasshopper) |

    On the 144 synthetic plans of the comparison set (eight shapes, three
    spacings, three angles, both links): 113 better, 24 the same, 7 worse
    (five still show nothing but travel more, a different local optimum;
    two show a little more and travel less). Visible 12.19 → 9.94, travel
    7336 → 6313, time 25 → 58 s. The time left is more searches, not
    larger ones: the search finds more to improve (280k → 496k searches
    on the older export, counted before the feet were left out of the
    graph, not since).
    Each of the 11 parts left starts at a walk's end and runs back along
    the cell's last line, 0.01 to 0.44, before the travel leaves. A walk
    that covers a whole line and must leave from a point inside it either
    goes back over part of it or fills that part in a second pass, which
    is a seam; only splitting cells would remove them. Not done, decided
    with Fen: Resample On Lattice drops them anyway. A free run ignores its
    vertices, so the corner where the travel turns off the line is never a
    point, and `min_step` drops the ends that come too close (Fen's
    settings: free step 2, min step 0.3).
  - *Small swings of the outline split big cells.* Every turning point in
    the sweep direction is a cut, however small its swing. Fen's shape
    has 74; 7 swing less than one spacing (0.006 to 0.115), at three
    places: two dips in the outer outline and the wobbling top of one
    hole. Removing their 6 vertices took the cells from 83 to 77, and
    those with 1 to 3 lines from 12 to 8 (ad hoc, decompose only). At
    spacing 0.175 and phase 0 no grid line crosses any of the three, so
    ignoring them would change no fill line: the extra cells come from the
    cut alone. A swing a grid line crosses must stay a cut, since the line
    is in two pieces there. What blocks it: a cell is stored as rows, one
    interval per height, and a merged cell has two at the swing's heights.
    Keeping the outer ends only would put the swing inside the cell, and
    the router takes the cells' union as the region, so a travel could
    cross up to the swing's height outside the outline. Needs cells kept
    as general polygons, or a cut that knows spacing and phase. Its own
    step; in the meantime, smoothing such places in the input is the
    user's choice.
  - *Two pieces are refused before planning.* Two regions that do not
    touch used to run for minutes: every travel to the other piece fell
    back to the corner search over the whole region before the greedy
    seed ran out. `_one_piece` checks the cells first (portals, or
    touching at a point) and raises the same error at once.
  - *An entry on a hop's landing point is reached the long way.* The route
    goes on to the line's midpoint and back, so the cost counts a detour
    the shortcut later removes, and plans undervalue the hop. Attaching the
    entry to the hop node directly cut travel 8.22 → 6.44 (holes2,
    zig-zag) and 15.18 → 12.48 (holes3), ad hoc. It also left the holes2
    one-way plan at 7.51 against the subset DP's 7.18: a true local
    optimum two moves from the best, and with five cells the kicks have
    only four shakes to try. Decide how the search reaches it (exact DP
    for few cells?) before landing the fix.
  - *One-way cell boundaries look empty.* Inside a cell, one-way rows are
    joined by a diagonal back to the next row's far end; across a portal
    there is none, so the band between the two rows reads as a missing row
    in the preview. A diagonal hop to the far end alone is never chosen:
    the plan flips the row direction instead, and the straight step is
    shorter. Keeping the diagonal needs an option that runs every cell's
    rows the same way (walks FORWARD and MIRRORED_REVERSE, or the other
    two). Whether the band shows on fabric is untested; stitch a sample
    first. Drawing rows and joins apart in the preview is the cheap half.
  - *A live search, Kangaroo style.* Run the local search in steps across
    Grasshopper solutions and show the best path so far, instead of a time
    limit. The steps are deterministic, so running to convergence gives
    plan()'s answer. Risks: a native handle held across solutions (free it
    on reset, input change and removal), inputs changing mid-run, and an
    unconverged path exported unnoticed (output a converged flag). First
    step: the Python search as a stepper, tested chunked against one run.
  - *Plan Coverage Outside, written 2026-11-27, tried in Rhino 2026-11-30
    (darwin-x86_64).*
    What it does and why is Stage 5 under *Coverage path* below. It is
    its own component rather than an option on Plan Coverage, named to
    pair with it; Plan Coverage keeps its name. Its first seven inputs are
    Plan Coverage's, in the same order, then `Cl` and `EA`. It has no
    `V`, since nothing shows.

    | Layer | Inside | Outside |
    |---|---|---|
    | Component | Plan Coverage, `Cover` | Plan Coverage Outside, `CoverOut`, new GUID, Path tab beside it |
    | C# | `PlanCoverageComponent.cs` | `PlanCoverageOutsideComponent.cs` |
    | GHPython shell | `gh/plan_coverage_component.py` | `gh/plan_coverage_outside_component.py` |
    | Python | `coverage_path.plan` | `coverage_path.plan_outside` |
    | Wrapper | `plan_coverage_native` | `plan_coverage_outside_native` |
    | Export | `coverage_plan` | `coverage_plan_outside` (an added export: ABI 9; 8 went to the visible parts) |

    Still open:
    - *The path's end is free.* The last walk may leave into a hole or at
      a shut end. Whether printing needs it to end outside, ready for O2,
      is untested.
    - *Which cell to split.* `_open_up` takes the first cell that works,
      not the one that makes the shortest plan.

  - *Point placement, read off an Ink/Stitch DST.* Now `resample_on_lattice.py`,
    its C++ port (ABI 7) and the Resample On Lattice component: fill pieces on a
    staggered lattice (one-way joins in the columns of the row they reach),
    travel pieces spread evenly by `free_step` (the DST's travels step about
    2 mm), points under `min_step` (default spacing) dropped,
    `skip_row_ends` an option whose Ink/Stitch rule below is still
    unconfirmed. The DST itself reads as link 0 with every boundary turn
    dropped, which a `min_step` above one turn reproduces. This is the separate
    stitch-generation step (a point grid sharing spacing, angle and phase,
    picked where it meets the path), not the path. The coverage path stays
    as it is: the file is a plain zig-zag. What was measured, from 46
    points of a fill region:
    - *Spacing is set at 0.175, rows read as 0.1, 0.2, 0.2, 0.2.* DST
      stores 0.1 mm integer deltas, rounded against the integer position
      already reached (pyembroidery `DstWriter.write`), so the error never
      exceeds 0.05 mm but a step that is not a multiple of 0.1 alternates.
      The same holds along a row. Use the true value as `spacing`; the
      rounding belongs only to a DST writer, if one is ever added.
    - *Needles are staggered by a quarter stitch per row.* Stitch length
      4 mm; the interior needles of successive rows sit at x ≡ 2, 3, 0, 1
      (mod 4) and repeat. This is Ink/Stitch's `staggers` (default 4):
      `phase = (row / staggers) % 1`, needles at
      `phase · stitch_length + k · stitch_length` on a grid anchored to the
      origin, so abutting regions line up. A grid generator needs `stagger`
      as an input.
    - *Rows join last needle to first needle, so the joins slant.* There is
      no step along the boundary: a row's last stitch goes straight to the
      next row's first, and with staggered needles that line slants and
      turns at a different x each time.
    - *Some rows stop short of the boundary.* A row going right ended on its
      stagger needle at x 128.9 (129 rounded), about 0.35 short of the
      boundary at that height (≈129.25); its end on the boundary was
      dropped. Ink/Stitch's legacy `fill.py` drops a row's end only with
      `skip_last` (default off) or when it lies within 0.1 mm of the last
      needle. But rows going left in the same file keep their boundary end,
      so the rule is not confirmed. The newer auto-fill source could not be
      read. To settle it, export the same region from Ink/Stitch with
      `skip_last` on and off and compare. Either way, keeping the boundary
      end is an option of the generator, not a constant.
    - *A needle close to a row's end moves back from it instead of going
      (2026-11-26).* Read off a second DST Fen exported (step 4, 966
      points): where the lattice falls closer than 0.4 to a row's end, the
      needle stands 0.4 from the end (24 times; 0.5 twice, the 0.1 mm
      rounding), so the last 4.1 is 3.7 and 0.4; a needle on the lattice
      is never closer than 0.4 to an end (0.4 13 times, the rest 0.5 to
      0.9); the stitch beside a moved needle is 3.6 to 3.9, never over 4.
      Both ends of a row alike. Resample On Lattice now does this with
      `min_step` as the distance: no new input, and `min_step` 0.4
      reproduces the file. Before, `min_step` only dropped points, so a row
      stopped short of its end or took a step over `step`. On Fen's shape
      (spacing 0.175, step 4, free step 2, ad hoc): steps along a row
      longer than 4 went from 9 to 0 at `min_step` 0.3, 7 to 0 at 0.4.

- **`point_in_curve` is swept in y now, and the sawtooth is what is left.**
  Done the same day the baseline was taken; see *Why the point-in-curve scan is
  swept in y* and `docs/benchmarks.md`. What remains open is the shape the
  sweep cannot help: a comb whose teeth all share one band keeps most of V
  active at once and gained only 1.4×, against 50× for the circle. An index on
  x as well — a grid, or sorting the active set — would cut it, but no real
  job has produced that shape yet, so nothing is owed until one does.

- **`point_in_curve` is bridge-bound by work, not by n** — the question was put
  as "at small n" and that was the wrong variable. The bridge is a flat 0.45 µs
  per query point (0.45 ms at n=1,000, 29.0 ms at 64,000) and does not move with
  V, so the ratio is set by `scanned · V`: the algorithm is 98.1% of the call at
  8,000 points against a 16,000-vertex curve, 91% at V=1,000, and 1.8% at 8,000
  points that all fall past the bounding box. Moving the plane projection into
  C++ would not touch any of this — it is per point and so is the marshaling it
  would replace — so that move stays justified on architecture alone (the C#
  layer should convert types, not do the maths), which is still worth admitting
  rather than dressing up.

- **Coverage along given lines, as of 2026-12-04.** See *Coverage along
  given fill lines*. Open: a warning for holes no row reaches (the cell
  areas already measure them); how far travel quality falls on strongly
  bent lines, where the router's straight links between line midpoints
  can leave the region and fall back to the corner search. The three
  GHPython shells ran in Rhino on 2026-12-07, once Rhino's Python path no
  longer put the project's old copy (`geomseq/src`) ahead of `pica/src`:
  its stale `rhino_utils` lacked `to_polylines`. The C++ port and the
  three C# components followed the same day (ABI 10), and the three
  components ran in Rhino on 2026-12-08 (macOS), and got their own icons
  on 2026-12-09.

### Coverage path: fill a region, hide the travel

Started 2026-11-17 on the `coverage-path` branch. The problem comes from
tatami embroidery: fill a closed region with scan lines, and join the runs
into one continuous path where every travel move between runs is
later covered by filling, so it never shows. **There are no trims**
(Fen's rule): a travel that cannot be hidden is shown, as little as
possible. The same structure is coverage path planning in robotics, and the
"minimise the visible length, then the travel" objective is the shape of
"minimise vias, then wirelength" in routing.

An earlier pixel version exists outside this repo (`ml_medial_axis`,
A* on a mask). It is not carried over because its coverage test was
wrong in a way that matters: it rasterised the stitch *polylines*, so with
a line spacing of 2 pixels every other row counted as uncovered, and
vertical travels were half "visible" by construction. Coverage is an
*area* property — the union of the cells not yet filled — and that is
what makes a vector version both correct and fast: a travel only needs a
path through the unfilled cells, found on a graph of a few hundred
cells rather than a few hundred thousand pixels.

**Stage 1, landed: `coverage_path.decompose`.** Boustrophedon cut into
monotone cells along a sweep direction, with portals (the open scanline
interval two cells share) as the adjacency. The cut reads each slab between
two vertex heights at its midpoint, so no scanline ever meets a vertex and
the usual degeneracies cannot occur; two rings sharing an edge are merged
into one span because even-odd cancels the edge. Verified by tiling (cell
areas sum to the region's), monotonicity, portal symmetry, and a pinch
(two cells touching at a point) producing no portal.

**Stage 2, landed: `coverage_path.fill_cells`.** A zig-zag per cell,
walked four ways: from the left or the right end of the lowest line, and
each of those backwards. Between them the four walks enter at all four
corners of the cell, whatever the parity of the line count; forward and
reverse alone reach only two. The mirror costs nothing on the fabric:
Ink/Stitch (`adjust_stagger` in `lib/fills/fill.py`) puts every
penetration on a lattice fixed to the canvas, so a row's direction moves
only its two end fills, and its legacy fill exposes the same choice as
`flip` and `reverse`. Two further decisions worth keeping. The lines sit on one
global grid (`phase + k * spacing` in the sweep frame) for every cell,
not on a grid started at each cell's bottom, so lines of neighbouring
cells are collinear across a portal and the tatami rows read as one
surface. And the join between two consecutive lines follows the cell's
side chain through any vertices between them rather than cutting
straight across: a monotone cell may still bend inward on one side, and
the chord would leave it. Only the corners where the side turns
(2026-11-26): the cut puts a row vertex on every side at the height of
every vertex of the region, so most of a side's row vertices lie on a
straight stretch, and joins carried them all. On Fen's shape at spacing
0.175 that was 1289 of the 1652 points inside joins; leaving them out cut
the plan's path from 6619 points to 5314 with the plan unchanged (ad hoc).
The join stays on the boundary. Going further, to the shortest way inside
the cell, would drop about 110 more and leave the boundary at every
outward bend, so it was not done. `test_zigzag_joins_keep_only_the_corners`
fails on the old joins.

*Two ways to link the lines.* `link=ZIGZAG` is the above. `link=ONE_WAY`
runs every line the same direction and joins the end of one to the start
of the next straight across the cell, as a production embroidery file Fen
read does (rows one way, a filled diagonal back). Linking lines is a
general step, the zig-zag/one-way choice CNC pocketing and print infill
also offer, so it is an option on the fill, not a second component.
The lines are identical either way. A diagonal that a side bends into
takes the shortest way round, through the row vertices (a visibility
search climbing between the two heights; the cell's sides are straight
between row heights, so checking the crossing at each of them is exact).
The four walks still enter at the four corners, and each leaves at the
corner across from its entry whatever the line count, so `plan` needs no
change: on the U, the donut and the comb it reaches the exhaustive optimum
with either link. `hatch_region` is `decompose` then `fill_cells`, with
`gh/hatch_region_component.py` outputting cells, lines per cell and
linked paths.

**Stage 3, landed: `coverage_path.travel`.** The travel always exists on a
connected region. Hiding it is the first priority, not a constraint: a
link's cost is `(visible length, length)`, compared in that order, where
visible is the part outside the unfilled cells. So the path keeps to
unfilled cells whenever they join the two ends, and otherwise crosses
filled ones by the least visible length the graph allows;
`visible_length` reports it. The first version made hiding a hard
constraint and returned `None` (a trim) when it failed; Fen ruled trims
out, and the Ink/Stitch tatami fill (`lib/fills/tatami_fill.py`) works
the same way: its underpath travel is preferred, never required, with a
visible path as the fallback.

*Where in the cell it runs* was the question. The first version was the
exact shortest path in the unfilled union (visibility graph over the cell
vertices, Dijkstra), and it was wrong for the fabric: a shortest path hugs
the corners, and on a donut it ran straight over the hole's corner. A
thread along the edge of a hole shows; the pixel version's `center_bias`
existed for the same reason. A clearance bound was tried next — bend
points pushed in from the corners, a waiver near the two ends — and
abandoned in the same hour: leaving the boundary at a shallow angle
violated the bound beyond the waiver, so most travels between fill ends
failed, and fixing that needed departure nodes and more special cases.

What replaced it is Fen's suggestion and is simpler than both: route
through the **midpoints of the fill lines**. Line to line within a cell,
and from a cell's last line through the midpoint of a portal into the
neighbour's first, then Dijkstra over that graph. The fill lines are the
data that already say where the middle of each cell is, so the travel is
central by construction, needs no clearance parameter, and cannot touch a
boundary corner. Every link is still checked to lie inside the unfilled
union, so a cell that bends sharply between two lines drops the link
rather than letting the path out. The two ends attach to the midpoint of
the line they lie on (a fill's entry and exit do), else to the nearest
midpoint in sight; there is no direct end-to-end link, because between two
fill ends that line can run along the boundary. One more exclusion fell
out of the donut test: when the grid lands a fill line on a cell's top or
bottom row and that row is a hole's edge, the line's midpoint is on the
boundary, so such lines are left out of the graph.

Routing through midpoints has one visible cost: doubling back. Two fill
ends one line apart on the same side of a cell were joined by going out
to the middle and back, five units for a one-unit hop. A shortcut pass
fixes it with a local rule Fen proposed: from each point, jump to the
farthest later point that is nearer than the next hop, provided the jump
stays in the region and shows no more than the stretch it replaces. The
bound is what keeps it safe — a jump is never longer than the hop it
replaces, so it cannot grow into a long run along the boundary, and the
inside check still refuses a hop across a notch. The exact version stays
as `shortest_travel`: the lower bound a travel's length is judged against,
not the travel itself.

*Drops: straight across the rows (2026-11-26).* The midline was the only
way onto a line, so an entry at the far end of a long line was reached by
running past it to the line's middle and back, over cells already filled;
Fen measured one such travel at about 1.55 in Grasshopper. Ink/Stitch's
tatami fill avoids it with a grating of travel edges at ±45° and across
the rows. The fix here is narrower: from every walk end the graph runs
straight across the rows, up and down, onto the first and last line of
each other cell, until the way leaves the region or meets a corner. Each
foot links to its line's midpoint, and a walk end on such a line attaches
to every foot on it, so a travel can cross the rows to the line it wants
and run along it to the entry. A foot on the boundary, or on a line the
midline does not run through, is skipped: it could not join the graph.
`test_a_travel_can_drop_across_the_rows_to_its_entry`. Results under
*Still open → Coverage path*.

A foot hangs from its midpoint by that one link, so no route passes
through it; it is left out of the searched graph and added, like a folded
run's node, only when the start or a goal attaches to it. Left in, every
search settled every foot it reached: on an older export of Fen's shape
at spacing 0.175 the graph grew from 906 links to 4102, a search settled
1149 nodes instead of 247, and the plan took 147 s instead of 53 s.
Plans are identical either way (146 compared).
`test_feet_left_out_of_the_search_keep_every_cost` fails when the feet are
not added back; the folding test, at angle 0, does not.

*The search rounds visible lengths.* A link's visible length is a sum of
pieces, so two routes that show the same stretch could differ in the last
bits, and Dijkstra, comparing visible first, took a route 14.1 long over
one 3.14 long. Both ports round each link's visible length to a multiple
of 2⁻³⁰ in the search; the folding test allows 1e-7 for it.

Two cells that touch only at a point share no portal, so the midline
cannot cross between them. For that case `travel` falls back to the same
cost over the cells' corners, which passes through the point contact; it
hugs the boundary, which is why it is the fallback and not the rule. Only
start and goal in separate pieces of the region raise.

*A geometric base layer under the midline (2026-12-25; in C++ 2026-12-26).*
The midline left cells cut off, and then every travel to them took the
corner fallback: a link into a cell is straight, so a cell whose one row
arches over a hole could take none, and a cell with no rows had no nodes
at all. Along given fill lines both are common; a 36-hole plate along
curves never finished (it is left out of `cases.py` for that reason).
Patching only the links that fail was tried and dropped: Fen does not
want the algorithm to grow special cases. Instead `_base_layer` adds the
geometry under the fill's graph, in every cell, rows or not:

- every portal's midpoint, joined to the fill lines as a walk end is:
  along the line it lies on to that line's midpoint, and straight across
  the rows to the nearest line on each side, then along that line;
- for each corner where a cell's outline turns in on the region boundary,
  a node halfway along the bisector to the first wall (a travel may not
  touch the corner itself);
- in each cell, its nodes linked wherever the straight segment stays in
  the region with no piece on the boundary, thinned by a Gabriel rule
  under visibility: a pair is dropped when a third node both see lies in
  the circle on it as diameter, so the way round is at most √2 as long.

Walk ends attach to the base nodes of their cells by the same rule, and
along their own line to its midpoint. Start and goal are now also joined
straight when that segment stays off the boundary (the earlier "no direct
end-to-end link" above). A vertex of a fill line is no node: a first
version used them, and on lines flattened to 640 points the graph took
353 s to build (ad hoc); Fen's first Grasshopper try, 21 fill curves,
took 30 s. When a portal lies on the one row of a cell of no area (a row
running from a hole to the outer boundary), the portal's midpoint is the
row's: the two nodes are linked where they meet, or the cells on either
side are cut off. `test_every_walk_end_reaches_every_entry_without_the_fallback`
fails on all four of its shapes without the layer.

*Travel costs after the shortcut.* With the base layer, grid plans got
4% longer (ad hoc, 40 random inputs): the search optimised the route
before the shortcut, and the midline's routes happened to straighten
well. `route()` now returns the shortcut path and its own cost, so an
order search compares what will be laid; callers no longer shortcut
again. The graph's cost is then no floor for `_gaps`, so `_Router.floors`
is the straight distance; `_OutsideRouter` keeps its old floor and
`plan_outside` is unchanged.

*Joins along the boundary (2026-12-25, Fen's rule).* Going round a ring,
the ends of the fill lines on it come one after another. Where two
neighbours belong to different cells and the boundary between them lies
in those two cells alone, that stretch is the join a zig-zag over both
cells would make from one line to the next, and the fill itself makes
such joins along the boundary. So it counts as the fill's own step, as a
hop does: hidden while either cell is still to be filled. Before, such a
stretch counted as shown over the cell just filled, and a travel between
the two ends took a hidden detour: across the rows onto the other line
and along it to its end (10.4 against 7.7 on Fen's test shape, ad hoc).
Fen's rule is that the join goes first: `route()` lays it as it is when
start and goal are such a pair, without searching, even where a hidden
way is a little shorter. On 40 random inputs (ad hoc): along travel
2509 → 2103, grid 3110 → 2211, visible not up, 0 fallbacks, and both
faster (108 → 65 s, 115 → 59 s). Seven plans got longer; they come out
the same with the join as one more candidate instead of first, so it is
the local search landing elsewhere, not the rule. A join is used only
between that exact pair of ends, not inside a longer route.
`test_a_travel_from_cell_to_cell_takes_the_join_along_the_side` fails
without joins.

The travel also has to cross the cell it leaves: the last fill line stops
inside it, below its top row. `travel` takes the unfilled set from its
caller; whether the cell just left belongs in it was settled by the
ordering stage below: it does not, so that stretch counts as visible.

**Stage 4, landed: `coverage_path.plan`.** Returns a `Plan`: the order
as `(cell, walk)` pairs, and the path as pieces, fills and travels
alternating, each starting where the last ended; `path` joins them. The
Grasshopper side is the Plan Coverage component, with
`gh/plan_coverage_component.py` beside it.

*What counts as visible.* Everything outside the cells still to come,
the cell just finished included. The first version let a travel ride
free over the cell just finished, on the argument that it runs along
fresh rows; in Grasshopper that showed as travels straight back across a
whole cell, at zero cost, and Fen ruled it visible. One exception keeps
the count honest the other way: the step from a cell's top or bottom
line across a portal to the neighbour's nearest line is the fill's own
step between rows, so it is hidden while either cell is still to come.
Without it, every move between cells showed a stub up to one spacing
long, and three harmless stubs outranked one real travel across fresh
filling. The step is straight across, or slanted 45 degrees inward
when straight would pass through a corner of the outline, and only from
an end that lies over the other line. `visible_length` applies the same
rule, which is why it takes the fills.

*No travel through a corner.* Every segment the router uses, links,
attachments and shortcuts alike, is refused if a corner of the outline
lies inside it. The earlier tests only checked a path's points against
the hole's edges; checking segments found shortcuts sliding along a
notch's floor through its corner.

*How the order is found.* A greedy seed: from where the needle is, the
cheapest next `(cell, walk)` by the travel to its entry (with no start
given, the first cell's forward walk). One seed only: trying every first
`(cell, walk)` cost 4n greedy runs, and the local search below can move
any cell to the front anyway. The greedy alone was not
enough once the cell just left counted: it picks a walk by its entry and
ignores where it exits, so it walked a comb's prong up and then came back
down it. Two pieces fix that. For a fixed order the best walks are exact:
the cells still to come at each travel depend on the order alone, so a
travel's cost depends only on the walk it leaves and the walk it enters,
and a shortest path through four states per cell finds the best walks
(checked against all 4^n on every order of the comb). A local search
then moves and swaps cells in the order, costing each order that way,
until a full cycle through the moves finds nothing better; after an
improvement it carries on from the next move rather than starting over,
and an order changed only after position i reuses the shortest-path rows
before i. On the U, the donut and the comb at four
spacings, every plan shows nothing, and on the three small enough to
enumerate, the plan's cost equals the best over every order and walk.

*How far from the best it was, and what closed it.* Enumeration stops at
about six cells. A subset DP over `(filled set, last cell, walk)` is
exact further, because a travel's cost depends only on where it leaves,
where it enters and the cells not filled yet, the complement of the
set; it agrees with enumeration and reaches about eleven cells in ten
seconds (`_subset_dp` in the tests). Against it, on combs, rows of holes
and a band toothed on both sides, 5 to 11 cells, two angles, both links
(28 runs, ad hoc): every plan showed nothing, as the optimum does, but
14 of the 28 travelled 0.6–37% more. Moving one cell or swapping two
cannot take a run of neighbouring cells elsewhere together, since each
single step out of the run costs more. Adding moves of a run of two or
three cells (as it was or reversed) and reversals of a stretch left 6
runs above the optimum; restarting the search from a shaken copy of the
best order (cut in four, middle two swapped) 5 times left one, 20 times
none. The restarts are `kicks`, a parameter: they trade time for
travel, so the caller chooses. `test_plan_reaches_the_subset_dp_optimum`
runs 20 and fails with 0.

The larger moves cost time: about 5,000 orders per round on 30 cells
against 1,300, so a 23-cell flower Fen tested went from about 20 s to over
a minute with no kicks, and 20 kicks on a 30-cell one took 325 s (for
travel 4.7% shorter than none). Three
changes that leave every result identical (checked on the 28 runs and,
step by step, on the flower) won most of it back:

- A candidate order differs from the current one only between its first
  and last changed positions; after them the cells and the cells still to
  come are the same, so its cost is the changed rows plus a backward table
  of the current order (`_spliced_cost`, `_backward`), not a pass to the
  end.
- A candidate is dropped, before any travel is costed, when it provably
  cannot win: the rows before the change, plus a floor for each travel in
  the changed stretch, plus the cheapest finish. The floor is the shortest
  travel between the two cells with every cell still to come, so nothing
  shows and only length counts; no travel is shorter, since all run on
  one graph. A straight-line floor dropped almost nothing; this one cut
  the travels costed by more than half. Floors are taken per term, not as
  the lexicographic least, so the bound holds within `tol`.
- Dijkstra's per-link visible sum is inlined.

The 30-cell flower without kicks: 17.8 s with the larger moves before
these, 9.8 s after; 4.1 s with only single moves and swaps (ad hoc,
windows-amd64, one run each, timings varying by a third between runs). Dropping runs of
three or reversals saves under a quarter of that and costs a little
travel on the small shapes, so all moves stay. `kicks` defaults to 0, in
Python and in the component. The C++ port runs the flower with 20 in 9.6 s
(below), but an 83-cell region takes about 36 s natively with none (ad hoc,
windows-amd64, 2026-11-26, with the drops; see *Still open*), so 0 stays
the default.

*What made it fast enough.* The travel graph is built once per plan, and
each link is stored as its pieces, cut at cell edges and tagged with the
cells each piece lies in: the visible length for any filled set is a
sum over pieces. Caching every segment's pieces, every route's costs,
and stopping Dijkstra once all its goals are settled brought a 13-cell
comb with 250 fill lines to 2.2 s (ad hoc, windows-amd64).

A flower-like region (30 cells, 7 holes, about 1400 outline vertices)
then took an estimated 20+ minutes. Four changes brought it to about
10 s at 212 fill lines and 27 s at 423 (ad hoc, windows-amd64), every plan still
showing nothing:

- Geometry queries (does a segment leave the region, touch a corner,
  which cells hold it) test bounding boxes first, cells then edges,
  instead of every edge: building the graph went from 9.5 s to 0.6 s.
  Same answers.
- Each cell's chain of line midpoints is folded into one link carrying
  its points, unfolded only where a start or goal attaches. Searches run
  over a few nodes per cell; `test_folding_the_midline_keeps_every_cost`
  checks every cost against the unfolded graph.
- The single greedy seed and the cycling local search above. These can
  change the plan; the exhaustive-optimum tests still hold.

Tried and reverted: one search per start costing every cell entry at
once. It cannot stop early at its goals and was two to three times
slower.

One fill bug surfaced here: a grid line exactly on a portal was laid in
both cells, so the row would be filled twice. The cell below now stops
short of it.

A travel bug followed from it. Where a cell rests on two portals and a
grid line lies on them, the link from one portal's midpoint to that
line's midpoint runs through the outline corner between the portals and
is refused, cutting the lower cell off the midline: every travel to it
took the slow corner fallback. A portal now links to the nearest midline
node it can reach, usually the same one as before.

Steps of no length made Plan Coverage's curves invalid in Rhino. They
came from `shortcut` appending the goal beside a point it coincided
with, and from fill corners a hair (1e-11) off a grid line on a
flattened curve. Both are now dropped or merged within `tol`; Divide
Curves takes the output (checked in Rhino 2026-11-30, darwin-x86_64).

*Which stages are components.* Each stage had its own GHPython component
while it was being built, so it could be checked in Grasshopper on its
own. Three answer a general question and ship, each in the tab of what it
produces:

| Component | Tab | Row | What it does |
|---|---|---|---|
| Plan Coverage | Path | secondary | region to one continuous path; beside the waypoint builders, which join separate curves |
| Resample On Lattice | Path | tertiary | a planned path to its points, in order; after the planners it takes from |
| Hatch Region | Division | tertiary | region to lines; the first region-level component, its own row |

The tab was called Travel until 2026-11-27. Fen renamed it Path, because
the four components in it join pieces into one path, and Plan Coverage's
path includes the fills, not only the travel between them. Saved files are
unaffected: they find components by GUID, and the tab name is no contract.

Resample On Lattice moved from Division to Path on 2026-12-09, Fen's call.
It sat beside Divide Curves and Sample Curve Points because it too turns
lines into points, but by the tabs' own rule (the tab of what a component
hands on) it hands on a path: its input is a planned path, already in
order, and its points need no sorting. In Division it stood a stage
before its own input. It is the Path tab's third row, after the
planners; only the two that have a line grid (not the along ones) give
it a coverage.

The Decompose Region, Fill Cells and Travel Cells components were removed;
their functions stay in the module, covered by the tests. Resample On
Lattice was first called Stitch Points: the library keeps to geometric
terms, so its parameters are `step`, `free_step` and `min_step`, and the
coverage module says fill and filled rather than stitch. Its C++ port,
`native/resample_on_lattice.cpp` (ABI 7), matches the Python point for
point, tested on plans and on 200 random paths.

**Stage 5, landed: `coverage_path.plan_outside`.** Plan's order and walks
with every travel outside the region, at least the clearance from it. It
is for printing: the order there is O1, infill, O2, O0, and the infill's
joins lie on O0, so travel outside never shows and only its length counts.
What a travel costs then does not depend on which cells are filled, so
the search runs on a fixed table. `decompose`, the walks and plan's
`_improve` are shared; the router (`_OutsideRouter`), the seed and the
splitting are new. Decided with Fen, 2026-11-24 to 27:

- *Leads.* A travel leaves straight on along the walk's last line
  (`pts[-1] - pts[-2]`, Build Turn Waypoints' `a_v`), until it is the
  clearance from the region. It comes in the same way along the next
  walk's first line (`b_v`). Extend Angle turns both about the line's
  end, away from the cell's other lines.
  - A lead that would then enter the region goes straight.
  - Where straight enters too, it takes the shortest of the turns in 5°
    steps, short of turning back, that get clear. This happens to a line
    near the top or bottom of a round hole, which meets the hole on a
    chord too short to get clear.
  - The smallest turn was tried first. On a round hole it gave a lead
    running along the hole's bottom, so the rule is now the shortest.
  - Turns stopped short of 90° at first. Fen's shape (2026-11-27) has two
    teardrop holes, about 6 wide, with sharp tips, leaning apart. A line
    ending beside a tip can only get out up the hole, more than 90° from
    the line. The cell between the holes starts and ends at such places,
    so it had no way in at any clearance. Up to 175°, it plans up to a
    clearance of 3. The test is a synthetic copy of that shape, which
    fails with the old limit.
  - An end no lead leaves is shut. Only the last walk may end there.
- *When it fails, it says where.* There are two kinds of failure, and
  each message gives the place in the plane's coordinates.
  - *A cell no way into keeps the clearance.* The message names a point
    in the cell.
  - *A travel no order avoided.* The message names its two ends. This
    happens when shut ends leave more than one walk that has to come last.
  - *Either message also offers a smaller clearance that plans*
    (`_workable_clearance`).
    - It halves the interval ten times between 0 and the clearance asked
      for, as if a smaller clearance never hurt.
    - The test is a whole plan: the seed, walked the best way, has no
      blocked travel. The search keeps only cheaper orders, so where the
      seed passes, the plan does.
    - The number shown, rounded down to three figures, is tried itself
      and lowered a step at a time if it fails. A rounded value is not
      one the halving tried.
    - The first version tested only that every cell could be reached. On
      Fen's shape at clearance 5 it offered 3.09, but from 3.067 on no
      order avoided a blocked travel. It now offers 3.06 there. The holes'
      widest circle has radius 3.10, so nothing fits in them at 5.
    - This costs ten to twenty router builds and seeds, only on failure:
      0.44 s in all on Fen's shape, ad hoc.
  - The native call hands either back as a result holding only field 15,
    so that the wrappers can say where.
- *The way round.* The shortest path that keeps the clearance.
  - Nodes: the leads' outer ends, the start, and the corners of a polygon
    about each convex corner of the region. The polygon circumscribes the
    clearance circle, one side per π/8 of turn at most, so its corners lie
    at most 2% beyond the clearance.
  - A link joins two nodes when its segment keeps the clearance from every
    edge. The test is an exact segment distance, run only against the
    edges in a grid of side ≥ 2·clearance about samples of the segment;
    the answer is the same as testing every edge.
  - Travels may cross one another.
- *Holes count as outside, at a cost.* Costs are (travels inside a hole,
  length), compared in that order. A hole is used only where the order
  cannot do without one, as where both sides of a cell are holes. A hole
  narrower than twice the clearance has no room and is never entered.
- *Start* is an input, default (0, 0). It must be outside the region, not
  in a hole, and at least the clearance from the region, so the first walk
  is entered from outside like every other.
- *Fixed spacing.* It fills with `fill_cells(grid_only=True)`. A cell too
  thin to catch a grid line used to get one line through its middle, off
  the grid; Fen saw the uneven spacing on a blob shape. Such a cell is now
  left unfilled. ONE_WAY_SEAMS, whose seams are off the grid, is refused.
- *Travel outside does not make every order possible; split cells do.*
  - A zig-zag cell with an even line count leaves on the side it entered.
    So a hole whose cells all have even counts is never reached, and
    neither is a cell lying only between such holes. A plate with ten
    round holes failed this way.
  - `_open_up` splits an even cell after its first line, into parts of 1
    and n − 1 lines. Both are odd and both cross. It picks a cell beside
    a piece of the outside already reached, and repeats until every cell
    can be reached.
  - No line moves and none is laid twice: the tests check that the parts
    partition the cell's lines. Only the join between the two lines
    becomes a travel, and that join lies on O0, printed anyway.
  - Cells are split only where needed: none on the gear, spiral and island
    shapes, one to three on the plates and the small holes. A part has
    its own index past the cells, and `Plan.parts` maps it to its cell,
    first line and line count.
- *Seed.* Greedy from the start, as plan's, with Fleury's rule added: a
  walk is taken only if every remaining cell stays reachable through the
  remaining walks and the pieces of the outside they join. The plain
  greedy stranded a cell between two holes once it had left both.
- *Tests.* `tests/test_coverage_outside.py` checks every plan from the
  definition:
  - every line laid once;
  - each lead turned by Extend Angle or by a multiple of 5°, up to 175°;
  - each lead ending at least the clearance from the region;
  - every other segment at least the clearance from every edge.

  It also compares the search with the subset DP's optimum on five shapes,
  at 20 kicks, and the grid's clearance test with every edge's on 3000
  segments per shape that pass an edge at about the clearance. With each
  sample's neighbouring cells left out, 13 to 127 of them came out wrong.

*The port.* `native/coverage_path/outside.hpp` adds the export
`coverage_plan_outside` (ABI 9). It fills with `grid_only`, so link 2 is
refused, and field 14 of its result lists the parts. The search is
plan's own `Planner`, now a template over the router. As with plan, the
port replays the reference step for step:

- `tests/test_coverage_native.py` checks the same order, parts and
  pieces on the eight test shapes, at two sweep angles, with and without
  Extend Angle, one-way, with kicks, and on the split shapes;
- the six larger shapes drawn for Fen gave the same plans too.

Timings, ad hoc, windows-amd64, Python then native:

| Shape | Fills | Python | Native |
|---|---|---|---|
| Plate with ten round holes | 33 | 18.2 s | 0.30 s |
| The same plate, swept at 45°, Extend Angle 30° | 33 | 20.9 s | 0.24 s |
| Gear with 24 teeth | 42 | 19.9 s | 0.39 s |

**The C++ port.** `native/coverage_path.cpp` mirrors the module function
for function and is what the Plan Coverage and Hatch Region components
call; the Python stays as the reference. Since 2026-11-26 it is in parts
under `native/coverage_path/`, one stage each (common, decompose, fill,
travel, router, order), which `coverage_path.cpp` includes into its one
translation unit, so no build command changed; the router, the part Plan
Coverage Outside replaces, now stands on its own. The split moved code
only: g++ produced the same disassembly line for line, and MSVC the same
5373 functions in a different order. It replays the reference step
for step, not just to the same cost: Dijkstra's heap compares the same
(visible, length, node) triples, adjacency lists are built in the same
order, and the kicks draw from a copy of Python's `random.Random(0)` and
`sample`, so ties fall the same way. Two things keep the arithmetic
identical on every platform. Lengths are `sqrt(dx*dx + dy*dy)` on both
sides, not `hypot`: sqrt is correctly rounded everywhere, while CPython's
`hypot` and each C library's differ in the last place, and a tie between
collinear paths fell the other way on macOS arm64. And clang and g++
build with `-ffp-contract=off`: a fused multiply-add rounds once where
Python rounds twice. `tests/test_coverage_native.py`
checks the same cells, lines and walks on ten shapes at four angles, and
the same order, pieces and visible lengths for every plan on eight. On
the 30-cell flower without kicks it runs 0.77 s against 8.0 s; with 20
kicks, 9.6 s (ad hoc, windows-amd64). A result comes back as a handle with numbered
fields, since its size is not known before the run.

*The components' ports, changed in place on 2026-11-25.* Before release
Fen chose to rework both rather than append: Plan Coverage gives `P` path,
`F` fills, `T` travels (travel k into fill k, null where none), `V` the
visible stretches as curves, and `Cv` a coverage, the path with the
spacing, angle, phase and plane it was laid with; Resample On Lattice takes
`Cv`, `St`, `F`, `M` (⊕ `Sg`). Gone: `Pc`, `K`, `O`, `D`, the lengths
`V` and `T`, and `Fr`, which Hatch Region lost too, having nothing left
to feed. `Fr` had a default of World XY that matched only
at angle 0 in World XY, so an unwired frame resampled tilted fills onto
the wrong lattice without a word; `Cv` cannot disagree with the fills.
The visible stretches come back as fields 11 to 13 of the plan result
(ABI 8). The GUIDs did not change; saved files need their wires redone.
After release the append-only rule in CLAUDE.md holds again.

One thing the port made visible: with 20 kicks the flower's search cost
fell (1206 to 1149) but its travel after `shortcut` rose (1082 to 1121).
The search costs travels before the shortcut is applied, so it optimises
a slightly different length from the one filled. Open.

**Still to do.** The gap beyond eleven cells is unknown: the flower's
4.7% from kicks says the search without them was not at the optimum
there, not how far the search with them is. Whether learning has a role
is decided by that gap, on regions the DP cannot reach, not before.
The rest of what is open is under *Still open → Coverage path*.

### Coverage along given fill lines

Added 2026-12-04, `coverage_along.py`. The fill lines are the caller's,
not a grid: open polylines, in order from one side of the region to the
other, each pointing either way, possibly bent. `decompose_along` cuts the
region into cells along them, and `fill_along` links each cell's rows into
one zig-zag. Both feed `plan` and `plan_outside` unchanged in kind: no
separate planner. Ported to C++ on 2026-12-07 (below); the Python stays
the reference the port is tested against.

**What a cell is.** Each line clipped to the region gives rows, both ends
on the boundary. Rows and boundary form a planar graph, and its faces are
traced. A *band* is a face between exactly two rows of consecutive lines,
each having that face alone on that side: it joins the two rows in one
cell, and the zig-zag turns along its two boundary arcs (`sides`). Cells
are chains of bands, so a cell is the lines one zig-zag can walk without
leaving the region. Every other face goes to the cell of the one row of
the lowest line on it, else of the one row of the highest, else is a cell
with no rows. That puts a cap beyond the first or last line in its cell,
and the face where a U branches in the bar's cell, the way `decompose`
cuts it, so the portals still join one cell's last line to the next one's
first and the router's hops across them still apply.

**Decisions taken with Fen, and why.**
- *A hole no row reaches is left alone* (Fen's call: lines that do not
  sweep a hole are the caller's to change, not the algorithm's to patch).
  It lies inside its cell's outline, with no cut or slit to go round it.
  The tiling rule therefore holds as it does for `decompose` whenever every
  hole is swept, and otherwise the areas exceed the region by exactly the
  unswept holes, which is what a future warning would read. `decompose`
  never meets the case: its cells are cut at every vertex height. `plan`
  may route a travel across such a hole (the outline covers it);
  `plan_outside` keeps clear of it, since `dec.rings` still holds it.
- *A line that passes through a boundary vertex or touches the boundary is
  not cut there; a stretch running along the boundary is no row.* Each row
  is one zig-zag line.
- *Out of order* means two rows of lines more than one apart facing each
  other across a face with nothing else on it, or one row with the same
  line on both sides. A line given in reverse order throughout is not out
  of order: rows count up from the first line given.
- *Beyond the spec's refusals*, also refused: a line crossing itself in the
  region, rows that touch only holes and reach no outer boundary around
  them, and rows inside a hole that no row reaches. Each leaves no single
  outline to give a cell.

**What changed in `coverage_path` for it.** A fill line may be a polyline
(`_line_mid`, `_on_line`, `_foot_on_line`, `_line_ends`), a portal may
carry its `path`, and `dec.angle` may be None, when a lead takes the
sweep at its own end (`_end_normal`): the left of the line it ends,
which `decompose_along` points so the next line lies there. For two-point
lines every helper returns what the code it replaced did, to the bit, so
the C++ port and all earlier tests are unaffected (531 passed before and
after).

**Verified** in `test_coverage_along.py` against the definition on every
test shape (tiling, each row once, consecutive ids, rows pointing one
way, sides on the boundary, each walk laid out row by row), with the
checker itself shown to catch six deliberate breaks (ad hoc), and in
`test_coverage_outside_along.py` by `test_coverage_outside`'s own check of
everything `plan_outside` promises. Ad hoc: a 400-vertex circle with a
hole and 100 bent lines of 221 points decomposes in 1.2 s and plans in
1.2 s.

**The C++ port** (`coverage_path/along.hpp`, ABI 10) came once the Python
had run in Rhino and Plan Coverage Outside Along proved slow there, most
of all at a wide clearance. Before porting, the six components were
checked to correspond pairwise, and the time measured: in the Python, a
wider clearance multiplies the cost of each lead and each clearance test
(`_lead`, `_clear_along`, `_segment_free`), and a clearance no order works
for spends its time searching for the largest one that would.

Three exports, `coverage_hatch_along`, `coverage_plan_along` and
`coverage_plan_outside_along`, run `decompose_along` and `fill_along`,
then the existing `plan` or `plan_outside`, which took polyline lines, a
portal path and a missing sweep direction as the Python did. Every
coverage result now carries each line's point count (field 16), and the
along results their row ids, sides and portals (18-22), so the Python
wrapper rebuilds the same `Decomposition`. A refusal that says where
returns the place (field 17), and the message is written by
`coverage_along`'s own helpers, so Python and C++ cannot drift apart in
wording. Parity is bit for bit by construction, as for `coverage_path`:
same loop order and ties, Python's `%`, no `sum()` (3.12 compensates;
`_line_mid` now adds in a plain loop), `-ffp-contract=off`.

Verified in `test_coverage_along_native.py`: on every test shape, the
cases the Python tests single out, and a round region with two round
holes and 39 bent lines, the port gives the same cells, rows, row ids,
sides, portals, fills, plan and plan outside (kicks included), and every
refusal word for word. Ad hoc, on that round region (120 vertices, two
24-vertex holes, 39 lines of 41 points), this Mac:

| | Python | C++ |
|---|---|---|
| hatch | 0.086 s | 0.008 s |
| plan | 0.42 s | 0.021 s |
| plan outside, clearance 0.2 | 0.77 s | 0.020 s |
| plan outside, clearance 1.0 | 1.57 s | 0.020 s |
| plan outside, clearance 1.5 | 1.87 s | 0.019 s |

The C# components (Hatch Along, Plan Coverage Along, Plan Coverage
Outside Along) mirror their twins' ports with Curves, Fill Curves and
Reach first and no Coverage output, since there is no line grid to
resample onto. A fill curve that cannot be flattened refuses them all, as
a bad ring refuses the region: their order is their meaning.

### Clustered sequencing for layered and zoned fabrication

A separate algorithm, deliberately not folded into the sort components. They
answer "order these n items from a start point". This one answers "order the
groups, and order within each, without interleaving them" — a hierarchical tour,
with group structure as input and the jumps *between* groups in the objective.
Layer order, colour changes and tool changes all live here rather than there.

`Continuous` on Sort Points and Sort Curves is not this. It does one small,
predictable thing — start each branch where the last one ended — at fixed cost,
and claims nothing about optimising the jumps. That is worth keeping separate
from an algorithm whose cost is still unknown.

**What was measured**, on 30 real points in 3 spatially separated branches, via
the Python bridge. Not committed to `benchmarks/results/`: it was exploratory,
one dataset, and nothing here should be quoted as a baseline.

| | travel | inter-branch jumps |
|---|---|---|
| flattened, one sort | 190.866 | — |
| chained, today's single seed | 195.654 | 10.0 / 26.2 / 12.9 |
| chained, best seed per branch (ceiling) | 189.884 | 16.5 / 15.5 / 13.8 |

The mechanism is visible in the jumps. Sorting a branch from the cursor leaves it
ending wherever 2-opt finished, with no knowledge of where the next branch is;
choosing a different *start* steers where it ends. The ceiling row enters branch 0
further away on purpose (10.0 → 16.5) to finish on its right edge, turning a 26.2
jump into 15.5.

**Three things that were wrong, recorded so they are not repeated.**

*"Grouping can only cost, never gain."* It gained: the ceiling beats the
flattened sort. Fewer constraints would guarantee a better *optimum*, but
flattening is itself only greedy + 2-opt, and the constrained sub-problems get
solved more cleanly than the whole.

*Seeding by distance to the next group.* Candidates picked as "the branch point
nearest the next branch" and "the farthest" lost in all three branches — the best
seed was never among them. The reason is in the numbers: intra-branch length
barely moves across seeds (47.7–49.8, under 4%), so the score is almost entirely
entry + exit, and those heuristics optimise exit while ignoring entry. Two and
three such candidates gained exactly nothing. Four candidates ranked by
entry + exit reached the ceiling on this dataset, in 12 sorts rather than 30.

*Comparing against a flatten that used a different start.* The first flattened
figure came from an unconnected `S`, which then fell back to the first input point (plug-in 0.1; 0.2 defaults to the origin)
(186.979), not from `S = origin` (190.866). Two runs, two start points, one
meaningless comparison.

**The open question, which decides whether this is viable at all.** Cost is the
candidate count times the sorts, so it matters enormously whether that count
stays bounded as branches grow. A first probe — 3 branches at 10/20/40/80 points,
two seeds each — put the fraction of points needed to reach the ceiling anywhere
from 0.07 to 1.00 with no trend. Two samples per size, and a brittle measure
(reaching the ceiling is all-or-nothing, so it jumps from 6 to 41 without the
problem getting harder). Inconclusive, and the right next measurement is not
"how many candidates reach the ceiling" but "how much of the gap does a fixed k
recover" — a continuous quantity, across several layouts and seeds.

Until that is answered, nothing should ship: a fixed k costs a constant factor
that pruning's 45–113× can absorb, while a k that grows with branch size would
undo it entirely. And it needs its own benchmark group before it ships, like
everything else here.

**Whether the partition also pays for itself depends on which half of the sort
you look at, and the answer changed under us.** Splitting is not purely a cost
where the sort is superlinear in n: the sub-problems are then cheaper per point
than the whole, so the partition returns part of the candidate multiplier before
any candidate is tried. Measured on `sort_points`, uniform, in
`baseline-darwin-x86_64-20261114-sort_points+sort_curves`:

| n | greedy only | with 2-opt |
|---|---|---|
| 1,000 | 1.1 ms | 4.3 ms |
| 2,000 | 2.2 ms | 10.6 ms |
| 4,000 | 5.0 ms | 19.3 ms |
| 8,000 | 9.8 ms | 57.7 ms |
| 16,000 | 19.6 ms | — |
| 32,000 | 41.2 ms | — |
| 64,000 | 80.6 ms | — |

**The greedy walk is linear now, so partitioning it buys nothing.** Doubling n
multiplies its time by 1.96–2.27× across the whole sweep, and 64,000 points as
8 × 8,000 cost 78.4 ms against 80.6 ms in one call — a wash. That is the greedy
pruning of 2026-11-06 (*Why the greedy walk keeps live counts in the static
tree*) having removed exactly the superlinearity a partition would have
exploited: before it, the same rows ran 40.9 ms at 8,000 and 1.57 s at 64,000,
tripling per doubling.

**2-opt is still superlinear, and it is the half that ships.** Every shipped
caller passes `use_two_opt = 1`, so the right column is the relevant one. It
rises 1.82–2.99× per doubling, and 8,000 points as 8 × 1,000 cost 34.4 ms
against 57.7 ms — about 1.7×, not the 4.8× the greedy-only rows of the previous
binary suggested. 1.7× funds one extra candidate seed, not four.

**What is still unmeasured is the range that matters.** The 2-opt rows stop at
8,000 because the larger ones need `--heavy`; 16,000 through 64,000 with 2-opt
is where a partition would actually be used and is blank above. Run that before
treating 1.7× as the figure — at these sizes 2 × 4,000 (1.49×) beats 4 × 2,000
(1.36×), which is not monotone and is probably just noise.

**The lesson worth keeping is about the previous version of this passage.** It
quoted the 2026-10-01 binary, claimed roughly n^1.9, built a 4.8× table on it,
and said in as many words that "the ratios, not the absolute times, are what the
argument rests on, and they would survive a rerun on another binary." They did
not survive it. The pruning that landed between the two runs made the measured
half linear, and the table was also reading `two_opt=False` — the configuration
nothing ships. Two faults, one cause: quoting a result file older than the
binary in the tree. This is what *Why results are only quoted from committed
runs* is for, and it caught the repository's own author inside one session.

Two things none of this says. It is not an argument for parallelism — every row
is one thread, and `Continuous` remains a serial dependency between groups
whatever else changes. And it says nothing about tour quality at these sizes;
the only quality numbers anywhere here are the 30-point ad-hoc ones above.

### Real geometry worth recording

The synthetic set covers items 2 and 3 outright and approximates 1. Its value is
that every parameter is a dial; what it cannot do is surprise you. Real data is
what finds the assumption nobody thought to encode, so these stay open, with the
synthetic rows as the reference the real ones get read against. Each one exists
to break an assumption uniform scatter quietly makes — uniform density, uniform
scale, square extent, evenly spaced arc lengths.

1. **Clustered real toolpath** (`points_*`, `curves_*`) — the headline gap.
   `make_points` scatters uniformly over a square, the friendliest possible case
   for a kd-tree; real stitch and cut data is locally dense and globally sparse.
2. **Non-uniform density** (`points_*`) — a dense region and a sparse one in the
   same file (fill plus outline). Stresses the kd-tree differently from uniform
   clustering.
3. **Grid / hatch structured** (`points_*`) — infill produces collinear,
   equidistant points and exact ties in nearest-neighbour distance.
   Tie-breaking is untested at scale and does not occur in float-random data.
4. **Mixed curve lengths** (`curves_*`) — `make_segments` draws lengths from
   5–20. Real toolpaths mix long travel strokes with very short fills, often
   an order of magnitude apart, which changes how much 2-opt has to gain.
5. **Long thin extent** (`points_*` or `curves_*`) — a border or a single row of
   lettering, far wider than tall. The generator always produces a square, and a
   square is where kd-tree splits behave best.
6. **Non-uniform arc lengths** (`arc lengths_*`) — `redistribute_arc_lengths` is
   benchmarked only against perfectly even spacing. Real
   `rhino_utils/divide_curves.py` output on a varying-curvature curve is not
   even. Needs a `arc lengths_` kind added to the loader plus real corner indices.
7. **Real turn geometry** (`turns_*`) — `build_turn_waypoints` uses four
   hand-written cases copied from the tests. Real E→S pairs from a toolpath
   would cover the documented failure mode: a gap small relative to `step_len`
   where the exit→entry junction kinks past `theta_max_deg`.

Before committing any of these: the repository is public, and coordinates
exported from a client job are that client's design, recoverable from the
fixture. Prefer a pattern you own or one that is already public.

### Wrapper-side optimisation, if it ever matters

Both microsecond-scale functions are bridge-bound, and in both cases the fix is
Python-side, not C++: `build_turn_waypoints_native` does more work per call than
the algorithm it wraps, and `redistribute`'s corner cost is entirely
index-to-arc-length resolution plus ctypes array construction. Neither is a
bottleneck at embroidery-scale inputs, which is why neither has been done.
