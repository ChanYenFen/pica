"""Warp points with a thin-plate spline through paired control points.

Given control points `source` and where each one goes, `target`, the warp is

    f(p) = a0 + A p + sum_i w_i U(|p - source_i|)

with sum_i w_i = 0 and sum_i w_i source_i = 0. Those side conditions leave
everything affine to a0 and A: when the targets are an affine image of the
sources -- a scale, a rotation, a move -- every w_i is zero and f is that
affine map exactly. Among the maps through all the control points it is the
smoothest, in the sense its kernel measures.

dim chooses what the warp is fitted over, and U:

- dim = 3: all of space. U(r) = r, the 3D counterpart of the thin-plate
  spline (SciPy's "linear" kernel). The source points must not all lie on
  one plane: nothing would then fix how the warp moves across it.
- dim = 2: a plane, World XY unless another is given. U(r) = r^2 log r,
  U(0) = 0: the thin-plate spline proper, over each point's position in the
  plane. The targets may leave the plane -- how far each moves across it is
  fitted too -- so the plane can be warped into a curved surface. Each point
  keeps its own height above the plane, added along the plane's normal: a
  point on the plane lands on that surface. When the targets are as high
  above the plane as their sources, nothing moves across it, and this is
  the plain warp in the plane, every point's height kept exactly.

  That also makes dim = 2 the warp for control points on one plane, which
  dim = 3 refuses: give that plane.

There is no smoothing: every control point lands on its target. That is
checked after solving, to FIT_TOL.

Only points are moved. Curves, meshes and projection onto a surface are the
caller's: warp a curve's points and rebuild it, or a mesh's vertices.

Before solving, every coordinate is moved and scaled so the control points
have their centroid at the origin and reach 1 from it at most. The warp does
not change -- with this kernel and these side conditions it is the same
whatever the origin and the units -- but the system is well scaled in every
model, and DEGENERATE_TOL means the same in every model.

Refused with ValueError, never answered with NaN:
- source and target with different counts
- too few control points: 4 in 3D, 3 in 2D
- two source points closer than DEGENERATE_TOL, after scaling (in 2D, their
  positions in the plane)
- source points all within DEGENERATE_TOL of one plane (3D) or one line
  (2D, in the plane), after scaling: the affine part is then not determined
- a plane whose axes have no length or are parallel

The system is solved by Gaussian elimination with partial pivoting, in plain
Python: no library is needed. No Rhino either: everything is flat
[x, y, z, ...] arrays.
"""

import math

# After scaling, so a fraction of the control points' size: two source points
# closer than this coincide, and points all this close to one plane (3D) or
# line (2D) are flat.
DEGENERATE_TOL = 1e-9

# After scaling: how far a control point may land from its target. Solving
# by elimination leaves only rounding, far below this; a fit that misses by
# more has met a system too close to singular to trust.
FIT_TOL = 1e-9


# The checks come in two halves. check_dim(), values() and plane_values() are
# what a flat C array cannot say -- that it is numbers, whole points, nine for
# a plane -- and the native wrapper runs them too; the rest the C++ checks
# again for itself, with the same messages.

def check_dim(dim):
    if dim not in (2, 3):
        raise ValueError("dim must be 2 or 3, not %r" % (dim,))
    return int(dim)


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


def plane_values(plane):
    """The plane's 9 numbers: origin, x axis, y axis. None is World XY."""
    if plane is None:
        return [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0]
    try:
        v = [float(x) for x in plane]
    except (TypeError, ValueError):
        raise ValueError("plane must be 9 numbers: its origin, x axis and y axis") from None
    if len(v) != 9:
        raise ValueError("plane must be 9 numbers: its origin, x axis and y axis, not %d" % len(v))
    return v


def _finite(vals, name):
    if not all(math.isfinite(v) for v in vals):
        raise ValueError("%s has a coordinate that is not a finite number" % name)
    return vals


def _dist2(p, q, dim):
    d2 = 0.0
    for k in range(dim):
        dk = p[k] - q[k]
        d2 += dk * dk
    return d2


def _kernel(d2, dim):
    """U, from the squared distance: r in 3D, r^2 log r = d2 log(d2) / 2 in 2D."""
    if dim == 3:
        return math.sqrt(d2)
    if d2 == 0.0:
        return 0.0
    return 0.5 * d2 * math.log(d2)


def _frame(src, dim):
    """(centre, scale): the control points' centroid, and their greatest distance from it."""
    centre = []
    for k in range(dim):
        s = 0.0
        for p in src:
            s += p[k]
        centre.append(s / len(src))
    reach2 = 0.0
    for p in src:
        d2 = _dist2(p, centre, dim)
        if d2 > reach2:
            reach2 = d2
    return centre, math.sqrt(reach2)


def coincide(i, j):
    return ValueError("source points %d and %d coincide: they are closer than %g "
                      "of the control points' size" % (i, j, DEGENERATE_TOL))


def _check_distinct(s, dim):
    for i in range(len(s)):
        for j in range(i + 1, len(s)):
            if math.sqrt(_dist2(s[i], s[j], dim)) < DEGENERATE_TOL:
                raise coincide(i, j)


def on_a_line():
    return ValueError("the source points all lie on one line, within %g of their size, "
                      "so the warp is not determined" % DEGENERATE_TOL)


def on_a_plane():
    return ValueError("the source points all lie on one plane, within %g of their size, "
                      "so a 3D warp is not determined. Add a control point off that plane, "
                      "or use dim = 2 with that plane: the plane is then warped into a "
                      "surface through the targets" % DEGENERATE_TOL)


def _farthest(values):
    """Index of the largest value, the first if several tie."""
    best, at = values[0], 0
    for i in range(1, len(values)):
        if values[i] > best:
            best, at = values[i], i
    return at, best


def _check_not_flat(s, dim):
    """Refuse points all within DEGENERATE_TOL of one line (2D) or one plane (3D).

    Three or four of the points are the witness: the first; the one farthest
    from it; the one farthest from the line through those two; in 3D, the one
    farthest from the plane through those three. Each distance is measured,
    so a line or plane is refused exactly when every point lies that close to
    it."""
    p0 = s[0]
    offsets = [[p[k] - p0[k] for k in range(dim)] for p in s]

    i1, _ = _farthest([_dist2(d, [0.0] * dim, dim) for d in offsets])
    length = math.sqrt(_dist2(offsets[i1], [0.0] * dim, dim))
    u = [offsets[i1][k] / length for k in range(dim)]

    def off_line(d):
        along = 0.0
        for k in range(dim):
            along += d[k] * u[k]
        return [d[k] - along * u[k] for k in range(dim)]

    perp = [off_line(d) for d in offsets]
    i2, d2_line = _farthest([_dist2(q, [0.0] * dim, dim) for q in perp])
    if math.sqrt(d2_line) < DEGENERATE_TOL:
        raise on_a_line()
    if dim == 2:
        return

    width = math.sqrt(d2_line)
    v = [perp[i2][k] / width for k in range(3)]
    normal = [u[1] * v[2] - u[2] * v[1],
              u[2] * v[0] - u[0] * v[2],
              u[0] * v[1] - u[1] * v[0]]
    heights = []
    for d in offsets:
        h = d[0] * normal[0] + d[1] * normal[1] + d[2] * normal[2]
        heights.append(abs(h))
    _, height = _farthest(heights)
    if height < DEGENERATE_TOL:
        raise on_a_plane()


def _unsolvable():
    return ValueError("the control points could not be fitted: the system is singular")


def _solve(m, rhs):
    """x with m x = rhs, by Gaussian elimination with partial pivoting.

    m is square, rhs has one column per warped coordinate; both are lists of
    rows, and both are consumed. Pivots are the largest in their column, the
    first if several tie."""
    n, cols = len(m), len(rhs[0])
    a = [row + r for row, r in zip(m, rhs)]
    for k in range(n):
        piv, best = k, abs(a[k][k])
        for r in range(k + 1, n):
            v = abs(a[r][k])
            if v > best:
                piv, best = r, v
        if best == 0.0:
            raise _unsolvable()
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
        top = a[k]
        p = top[k]
        for r in range(k + 1, n):
            row = a[r]
            f = row[k] / p
            if f != 0.0:
                for c in range(k + 1, n + cols):
                    row[c] -= f * top[c]
    x = [[0.0] * cols for _ in range(n)]
    for k in range(n - 1, -1, -1):
        row = a[k]
        for c in range(cols):
            s = row[n + c]
            for j in range(k + 1, n):
                s -= row[j] * x[j][c]
            x[k][c] = s / row[k]
    return x


class _Fit(object):
    """The solved warp, in scaled coordinates.

    s: the control points, dim coordinates each. t: what each is fitted to,
    any number of values each -- in 2D, three: where it goes in the plane,
    and how far it moves across it."""

    def __init__(self, s, t, dim):
        n, cols = len(s), len(t[0])
        size = n + dim + 1
        m = [[0.0] * size for _ in range(size)]
        rhs = [[0.0] * cols for _ in range(size)]
        for i in range(n):
            for j in range(n):
                m[i][j] = _kernel(_dist2(s[i], s[j], dim), dim)
            m[i][n] = 1.0
            m[n][i] = 1.0
            for k in range(dim):
                m[i][n + 1 + k] = s[i][k]
                m[n + 1 + k][i] = s[i][k]
            rhs[i] = list(t[i])
        x = _solve(m, rhs)
        self.s, self.dim, self.cols = s, dim, cols
        self.w = x[:n]       # one row per control point
        self.a0 = x[n]       # the constant
        self.a = x[n + 1:]   # one row per input coordinate

    def __call__(self, p):
        dim = self.dim
        u = [_kernel(_dist2(p, q, dim), dim) for q in self.s]
        out = []
        for c in range(self.cols):
            v = self.a0[c]
            for k in range(dim):
                v += self.a[k][c] * p[k]
            for i in range(len(u)):
                v += self.w[i][c] * u[i]
            out.append(v)
        return out


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _frame_of_plane(v):
    """(origin, x axis, y axis, normal), unit and square, of a plane given as
    its 9 numbers: origin, x axis and y axis.

    The y axis is straightened against the x axis, so any two axes that are
    not parallel will do, as Rhino's Plane takes them."""
    if not all(math.isfinite(x) for x in v):
        raise ValueError("plane has a number that is not finite")
    origin, xa, ya = v[0:3], v[3:6], v[6:9]
    lx = math.sqrt(_dot(xa, xa))
    if lx == 0.0:
        raise ValueError("the plane's x axis has no length")
    e1 = [c / lx for c in xa]
    along = _dot(ya, e1)
    y2 = [ya[k] - along * e1[k] for k in range(3)]
    ly = math.sqrt(_dot(y2, y2))
    if not ly > DEGENERATE_TOL * math.sqrt(_dot(ya, ya)):
        raise ValueError("the plane's axes are parallel, or its y axis has no length")
    e2 = [c / ly for c in y2]
    normal = [e1[1] * e2[2] - e1[2] * e2[1],
              e1[2] * e2[0] - e1[0] * e2[2],
              e1[0] * e2[1] - e1[1] * e2[0]]
    return origin, e1, e2, normal


def missed(i, miss):
    return ValueError("the control points could not be fitted: source point %d lands "
                      "%g of the control points' size from its target" % (i, miss))


def mismatched(n, m):
    return ValueError("source and target must have the same number of points, not %d and %d"
                      % (n, m))


def too_few(dim, n):
    return ValueError("a %dD warp needs at least %d control points, not %d" % (dim, dim + 1, n))


def warp_points(source, target, points, dim=3, plane=None):
    """The points, warped by the thin-plate spline that takes source onto target.

    source, target: the control points as flat [x0, y0, z0, x1, ...], paired
        by position: source point i goes to target point i.
    points: the points to warp, as flat. Any number, none included.
    dim: 3 warps all of space; 2 warps over a plane, see the module.
    plane: for dim = 2, the plane as 9 numbers -- origin, x axis, y axis.
        None is World XY. dim = 3 does not read it.

    Returns the warped points as flat, in the same order.

    Raises ValueError for input it refuses, with the reason."""
    dim = check_dim(dim)
    src = _finite(values(source, "source"), "source")
    tgt = _finite(values(target, "target"), "target")
    pts = _finite(values(points, "points"), "points")
    frame = _frame_of_plane(plane_values(plane)) if dim == 2 else None
    n = len(src) // 3
    if len(tgt) // 3 != n:
        raise mismatched(n, len(tgt) // 3)
    if n < dim + 1:
        raise too_few(dim, n)

    # Every point as the coordinates the warp is fitted over, and in 2D its
    # height above the plane besides.
    if dim == 3:
        def local(flat, i):
            return flat[3 * i:3 * i + 3], 0.0
    else:
        origin, e1, e2, normal = frame

        def local(flat, i):
            d = [flat[3 * i + k] - origin[k] for k in range(3)]
            return [_dot(d, e1), _dot(d, e2)], _dot(d, normal)

    src_at = [local(src, i) for i in range(n)]
    tgt_at = [local(tgt, i) for i in range(n)]
    centre, scale = _frame([p for p, _ in src_at], dim)
    if scale == 0.0:
        raise coincide(0, 1)

    def scaled(p):
        return [(p[k] - centre[k]) / scale for k in range(dim)]

    s = [scaled(p) for p, _ in src_at]
    # In 2D each target is where it goes in the plane, and how far it moves
    # across it: the difference of the two heights.
    t = [scaled(q) + ([] if dim == 3 else [(hq - hp) / scale])
         for (_, hp), (q, hq) in zip(src_at, tgt_at)]
    _check_distinct(s, dim)
    _check_not_flat(s, dim)

    fit = _Fit(s, t, dim)
    cols = len(t[0])
    reach = 1.0
    for q in t:
        reach = max(reach, math.sqrt(_dist2(q, [0.0] * cols, cols)))
    for i in range(n):
        miss = math.sqrt(_dist2(fit(s[i]), t[i], cols))
        if not miss <= FIT_TOL * reach:
            raise missed(i, miss)

    out = []
    for i in range(len(pts) // 3):
        p, height = local(pts, i)
        moved = fit(scaled(p))
        placed = [moved[k] * scale + centre[k] for k in range(dim)]
        if dim == 3:
            out.extend(placed)
        else:
            up = height + moved[2] * scale
            for k in range(3):
                out.append(origin[k] + placed[0] * e1[k] + placed[1] * e2[k] + up * normal[k])
    if not all(math.isfinite(v) for v in out):
        raise ValueError("the warped points are not all finite numbers: a coordinate is too "
                         "large to warp")
    return out
