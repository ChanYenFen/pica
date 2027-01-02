"""Spacing between two polylines: how far each point along A is from B.

A is sampled evenly by arc length, both ends included: with L its length
and n = ceil(L / step), the samples are L / n apart. For each sample the
nearest point of B is found -- on B's segments, not only at its vertices --
and the straight-line distance to it is reported, with whether it is over
max_spacing.

What the distance is, and is not:

- A straight line in 3D. 2D input is 3D with z = 0. On a curved surface the
  distance is a chord, never longer than the distance along the surface: it
  reads a little short where the surface bends tightly compared with the
  spacing, and across a fold it can cut through the air to a part of B that
  is far away along the surface.
- One way, from A to B: the nearest point of B to each sample of A. B to A
  is another question with another answer; to check both sides, call twice.
- Between two polylines. One zigzag against itself is not handled: every
  sample would find itself, at distance 0.

Brute force: every sample against every segment of B, so the cost is
samples x segments. Whether it needs a spatial index is for a measurement
to decide.

No Rhino: it takes flat [x, y, z, ...] arrays. The C++ port is
native/curve_spacing.cpp, called through geometry_utils.curve_spacing_native;
this module is its reference, and the arithmetic is written to match it bit
for bit: lengths are sqrt(dx*dx + dy*dy + dz*dz), sums run left to right.
"""

import math
from collections import namedtuple

# L / step within this fraction above a whole number counts as that number.
# A length summed from segments can land a hair over a whole multiple of
# step -- 2.1 / 0.7 is 3.0000000000000004 -- and a plain ceil would then add
# an interval nobody asked for.
COUNT_SNAP = 1e-9

# The most samples one call takes. A step given in the wrong units could
# otherwise ask for billions of them and hang Grasshopper; it is refused.
MAX_SAMPLES = 1000000

Spacing = namedtuple("Spacing", [
    "samples",        # flat [x, y, z, ...]: the points along A, first and last included
    "closest",        # flat, one point per sample: the nearest point of B
    "distances",      # per sample: straight-line distance to its closest point
    "over",           # per sample: distance > max_spacing
    "min_distance",
    "max_distance",
    "mean_distance",  # over the samples, which are evenly spaced along A
])


# The checks come in two halves. values() and number() are what a flat C
# array cannot say -- that it is numbers, and whole points -- and the native
# wrapper runs them too; points() and positive() are what the C++ checks
# again for itself, with the same messages.

def values(flat, name):
    """A flat [x, y, z, ...] sequence as a list of floats, whole points only."""
    try:
        out = [float(v) for v in flat]
    except (TypeError, ValueError):
        raise ValueError("%s must be a flat sequence of numbers: "
                         "[x0, y0, z0, x1, y1, z1, ...]" % name) from None
    if len(out) % 3 != 0:
        raise ValueError("%s has %d values, not a multiple of 3 (x, y, z per point)"
                         % (name, len(out)))
    return out


def number(value, name):
    try:
        return float(value)
    except (TypeError, ValueError):
        raise ValueError("%s must be a number" % name) from None


def _points(flat, name):
    """Checked values as a list of (x, y, z): two or more, all finite."""
    if len(flat) < 6:
        raise ValueError("%s needs at least 2 points" % name)
    if not all(math.isfinite(v) for v in flat):
        raise ValueError("%s has a coordinate that is not a finite number" % name)
    return [(flat[i], flat[i + 1], flat[i + 2]) for i in range(0, len(flat), 3)]


def _positive(v, name):
    if not (math.isfinite(v) and v > 0.0):
        raise ValueError("%s must be a finite number greater than 0" % name)
    return v


def too_many_samples(step):
    """The refusal of a step that would take more than MAX_SAMPLES samples."""
    return ValueError("step %g would take more than %d samples along A. Check that it "
                      "is in model units." % (step, MAX_SAMPLES))


def _dist2(p, q):
    dx, dy, dz = p[0] - q[0], p[1] - q[1], p[2] - q[2]
    return dx * dx + dy * dy + dz * dz


def closest_point_on_segment(p, a, b):
    """The point of segment a-b nearest to p; all three are (x, y, z).

    p is projected onto the line through a and b, then held to the segment:
    t = (p - a) . (b - a) / |b - a|^2, clamped to [0, 1]. A segment of zero
    length is the point a, caught before the division. At either clamp the
    end itself is returned, not a + t * (b - a), so it is exact."""
    dx, dy, dz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
    dd = dx * dx + dy * dy + dz * dz
    if dd == 0.0:
        return a
    t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy + (p[2] - a[2]) * dz) / dd
    if t <= 0.0:
        return a
    if t >= 1.0:
        return b
    return (a[0] + t * dx, a[1] + t * dy, a[2] + t * dz)


def sample_by_arc_length(points, step):
    """Points along a polyline, evenly spaced by arc length, both ends included.

    points: the polyline's vertices as (x, y, z), two or more. step > 0.
    Returns (samples, interval): n + 1 points, n = ceil(L / step) with
    COUNT_SNAP absorbing a ratio a hair over a whole number, and the actual
    interval L / n, which is at most step to rounding. The first and last
    samples are the polyline's own end vertices, not interpolated.

    Raises ValueError for a polyline of no length, or one that would take
    more than MAX_SAMPLES samples."""
    lengths = [math.sqrt(_dist2(points[i], points[i + 1])) for i in range(len(points) - 1)]
    cum = [0.0]
    for s in lengths:
        cum.append(cum[-1] + s)
    total = cum[-1]
    if total == 0.0:
        raise ValueError("A has no length: all its points coincide")

    ratio = total / step
    if not ratio < MAX_SAMPLES:  # also infinity, which ceil could not take
        raise too_many_samples(step)
    n = max(1, math.ceil(ratio - ratio * COUNT_SNAP))
    if n + 1 > MAX_SAMPLES:
        raise too_many_samples(step)
    interval = total / n

    samples = [points[0]]
    j, last = 0, len(lengths) - 1
    for k in range(1, n):
        s = k * interval
        # The segment holding arc length s. One of zero length is never
        # chosen -- it has no length for s to fall inside -- but the guard
        # below keeps a rounding accident from dividing by it anyway.
        while j < last and cum[j + 1] < s:
            j += 1
        t = (s - cum[j]) / lengths[j] if lengths[j] > 0.0 else 0.0
        t = min(max(t, 0.0), 1.0)
        a, b = points[j], points[j + 1]
        samples.append((a[0] + t * (b[0] - a[0]),
                        a[1] + t * (b[1] - a[1]),
                        a[2] + t * (b[2] - a[2])))
    samples.append(points[-1])
    return samples, interval


def curve_spacing(a, b, step, max_spacing):
    """How far each point along polyline A is from polyline B.

    a, b: each polyline's vertices as a flat [x0, y0, z0, x1, y1, z1, ...],
        two points or more. B may contain segments of zero length, or be all
        one point; A needs some length to sample.
    step: the longest interval between samples along A, > 0. The actual
        interval is L / ceil(L / step), L the length of A.
    max_spacing: the largest spacing allowed, > 0. A distance over it, and
        only over it, is flagged; one equal to it is not.

    Returns a Spacing. Where two segments of B are equally near a sample,
    which happens at a vertex they share, the first in B's order gives the
    closest point.

    Raises ValueError for input it refuses, with the reason."""
    pa = _points(values(a, "A"), "A")
    pb = _points(values(b, "B"), "B")
    step = _positive(number(step, "step"), "step")
    max_spacing = _positive(number(max_spacing, "max_spacing"), "max_spacing")

    samples, _ = sample_by_arc_length(pa, step)
    segments = list(zip(pb, pb[1:]))

    closest, distances, over = [], [], []
    for p in samples:
        best = closest_point_on_segment(p, segments[0][0], segments[0][1])
        best_d2 = _dist2(p, best)
        for s0, s1 in segments[1:]:
            q = closest_point_on_segment(p, s0, s1)
            d2 = _dist2(p, q)
            if d2 < best_d2:
                best, best_d2 = q, d2
        d = math.sqrt(best_d2)
        closest.append(best)
        distances.append(d)
        over.append(d > max_spacing)

    # Added one by one, not with sum(): from Python 3.12 sum() compensates
    # for rounding, and the C++ port adds plainly, left to right.
    total = 0.0
    for d in distances:
        total += d
    return Spacing(
        samples=[v for p in samples for v in p],
        closest=[v for q in closest for v in q],
        distances=distances,
        over=over,
        min_distance=min(distances),
        max_distance=max(distances),
        mean_distance=total / len(distances),
    )
