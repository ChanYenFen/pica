"""Coverage along given fill lines: the region cut into cells by lines the
caller drew, each cell walked as one zig-zag.

Two stages, the counterparts of coverage_path's decompose and fill_cells:
decompose_along (cut the region into cells along the fill lines) and
fill_along (link each cell's lines into one polyline, walkable four ways).
Their output goes to coverage_path.plan and plan_outside as it is.

Pure Python, no Rhino. The region is a list of closed rings in plane
coordinates, read with the even-odd rule; the fill lines are open
polylines, ordered from one side of the region to the other.

How the cut is made. Each fill line is clipped to the region: what lies
inside is a *row*, both ends on the boundary. A line that passes through a
boundary vertex or touches the boundary is not cut there, and a stretch
running along the boundary is no row. The rows and the boundary form a
planar graph, whose faces are traced:

  band  a face between exactly two rows of consecutive lines, each of
        which has that face alone on that side. A band joins its two rows
        in one cell: the zig-zag turns from one to the next along its two
        boundary arcs (the cell's `sides`).
  other a cap beyond a cell's first or last row, a face where the region
        branches, or a face no row reaches. It goes to the cell of the one
        row of the lowest line on it, else of the one row of the highest;
        a face with no such row, or one that would touch that cell twice,
        is a cell of its own with no rows.

A hole no row reaches is left alone: it lies inside the cell around it,
whose outline does not go round it. Lines that do not sweep a hole are
the caller's to change, so the cell areas add up to the region's plus the
holes no row reaches.
"""

import math

from pica_core.coverage_path import (
    DEFAULT_TOL,
    ZIGZAG,
    Cell,
    Decomposition,
    Fill,
    Portal,
    _cut_params,
    _dist,
    _norm,
    _on_segment,
    _point_in_ring,
    _same,
    _strip_closing,
    polygon_area,
)


class AlongCell(Cell):
    """One cell of decompose_along.

    outline  counter-clockwise boundary, first vertex not repeated; a cell
             of one row and no area is the row out and back
    rows     its rows bottom to top, each a polyline in the input frame,
             all pointing the same way: the next row lies on the left
    row_ids  the fill line each row comes from: consecutive, ascending
    sides    sides[k] = (left, right): the boundary vertices the cell's
             left and right sides pass between row k and row k + 1, each
             listed from row k to row k + 1, the rows' ends left out
    """

    __slots__ = ("row_ids", "sides")

    def __init__(self, outline, rows, row_ids, sides):
        Cell.__init__(self, outline, rows)
        self.row_ids = row_ids
        self.sides = sides


class AlongPortal(Portal):
    """A portal on a row: cell_a below it, cell_b above, p0 and p1 its ends
    (left, right) and `path` the stretch of row between them, which may
    bend."""

    __slots__ = ("path",)

    def __init__(self, cell_a, cell_b, p0, p1, path):
        Portal.__init__(self, cell_a, cell_b, p0, p1)
        self.path = path


# --- the region --------------------------------------------------------------

class _Region(object):
    """The rings' edges, indexed for the questions the cut asks: a grid for
    what lies near a box, and bands of y for the even-odd crossing count."""

    def __init__(self, rings, tol):
        self.tol = tol
        self.edges = []  # (p, q, ring, index)
        for r, ring in enumerate(rings):
            for i in range(len(ring)):
                self.edges.append((ring[i], ring[(i + 1) % len(ring)], r, i))
        xs = [p[0] for ring in rings for p in ring]
        ys = [p[1] for ring in rings for p in ring]
        self.x0, self.y0 = min(xs), min(ys)
        self.g = max(1, int(math.sqrt(len(self.edges))))
        self.h = max(max(xs) - self.x0, max(ys) - self.y0, 1e-12) / self.g
        self.grid = {}
        self.bands = [[] for _ in range(self.g)]
        for k, (p, q, _, _) in enumerate(self.edges):
            i0, j0, i1, j1 = self._box(min(p[0], q[0]) - tol, min(p[1], q[1]) - tol,
                                       max(p[0], q[0]) + tol, max(p[1], q[1]) + tol)
            for i in range(i0, i1 + 1):
                for j in range(j0, j1 + 1):
                    self.grid.setdefault((i, j), []).append(k)
            for j in range(self._j(min(p[1], q[1])), self._j(max(p[1], q[1])) + 1):
                self.bands[j].append(k)

    def _i(self, x):
        return min(max(int((x - self.x0) / self.h), 0), self.g - 1)

    def _j(self, y):
        return min(max(int((y - self.y0) / self.h), 0), self.g - 1)

    def _box(self, x0, y0, x1, y1):
        return self._i(x0), self._j(y0), self._i(x1), self._j(y1)

    def near(self, x0, y0, x1, y1):
        """Indices of the edges whose box, grown by tol, meets this one."""
        i0, j0, i1, j1 = self._box(x0, y0, x1, y1)
        out = set()
        for i in range(i0, i1 + 1):
            for j in range(j0, j1 + 1):
                out.update(self.grid.get((i, j), ()))
        return sorted(out)

    def near_segment(self, a, b):
        t = self.tol
        return [self.edges[k] for k in self.near(min(a[0], b[0]) - t, min(a[1], b[1]) - t,
                                                 max(a[0], b[0]) + t, max(a[1], b[1]) + t)]

    def edges_at(self, p):
        """(distance, edge index) of every edge within tol of p."""
        t = self.tol
        out = []
        for k in self.near(p[0] - t, p[1] - t, p[0] + t, p[1] + t):
            a, b = self.edges[k][0], self.edges[k][1]
            if _on_segment(p, a, b, t):
                out.append((_point_segment(p, a, b), k))
        return out

    def on_boundary(self, p):
        return bool(self.edges_at(p))

    def inside(self, p):
        """Even-odd, as coverage_path._point_in_ring counts it."""
        x, y = p
        inside = False
        for k in self.bands[self._j(y)]:
            (x0, y0), (x1, y1) = self.edges[k][0], self.edges[k][1]
            if (y0 > y) != (y1 > y):
                if x < x0 + (y - y0) * (x1 - x0) / (y1 - y0):
                    inside = not inside
        return inside

    def strictly_inside(self, p):
        return self.inside(p) and not self.on_boundary(p)

    def ray_hit(self, p, d):
        """The least t > tol at which p + t d meets an edge, or None."""
        best = None
        for a, b, _, _ in self.edges:
            ex, ey = b[0] - a[0], b[1] - a[1]
            denom = d[0] * ey - d[1] * ex
            if denom == 0.0:
                continue
            ax, ay = a[0] - p[0], a[1] - p[1]
            t = (ax * ey - ay * ex) / denom
            u = (ax * d[1] - ay * d[0]) / denom
            slack = self.tol / max(_norm(ex, ey), 1e-300)
            if t > self.tol and -slack <= u <= 1.0 + slack and (best is None or t < best):
                best = t
        return best


def _point_segment(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    L2 = dx * dx + dy * dy
    t = 0.0 if L2 == 0.0 else min(max(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2, 0.0), 1.0)
    return _dist(p, (a[0] + t * dx, a[1] + t * dy))


def _dedupe(pts, tol):
    out = []
    for p in pts:
        if not out or not _same(out[-1], p, tol):
            out.append(p)
    return out


# --- refusals ----------------------------------------------------------------
# Each message the cut raises, written in one place: the C++ port sends back
# what the message names, and geometry_utils writes it with these.

def _curve_short_message(i):
    return "curves[%d] has fewer than 3 points" % i


def _line_short_message(i):
    return "fill_curves[%d] has fewer than 2 points" % i


def _line_closed_message(i):
    return "fill_curves[%d] is closed; a fill line must be open" % i


def _inside_message(i, at_end, end, t, reach):
    """t None: the way it points never meets the boundary."""
    return ("fill_curves[%d] %s inside the region at (%.6g, %.6g), %s from the "
            "boundary the way it points, more than reach (%.6g)"
            % (i, "ends" if at_end else "starts", end[0], end[1],
               "never reaching it" if t is None else "%.6g" % t, reach))


def _cross_message(i, j, p):
    if i == j:
        return "fill_curves[%d] crosses itself inside the region at (%.6g, %.6g)" % (i, p[0], p[1])
    return ("fill_curves[%d] and fill_curves[%d] cross inside the region at (%.6g, %.6g)"
            % (min(i, j), max(i, j), p[0], p[1]))


def _no_boundary_message(p):
    return "the fill lines about (%.6g, %.6g) reach no boundary of the region around them" % (p[0], p[1])


def _in_hole_message(p):
    return ("the fill lines about (%.6g, %.6g) lie inside a hole that no fill line reaches"
            % (p[0], p[1]))


def _order_face_message(i, j, p):
    return ("fill_curves are out of order: fill_curves[%d] and fill_curves[%d] face each other "
            "across the region near (%.6g, %.6g), with no line between them there"
            % (min(i, j), max(i, j), p[0], p[1]))


def _order_sides_message(i, j):
    return "fill_curves are out of order: fill_curves[%d] lies on both sides of fill_curves[%d]" % (i, j)


_ORDER_RING_MESSAGE = "fill_curves are out of order: their rows close in a ring"
_OUTLINE_MESSAGE = "internal: a cell's faces do not join into one outline"


# --- the lines ---------------------------------------------------------------

def _check_rings(curves):
    rings = []
    for i, ring in enumerate(curves):
        r = _strip_closing(ring)
        if len(r) < 3:
            raise ValueError(_curve_short_message(i))
        rings.append(r)
    return rings


def _check_lines(fill_curves, tol):
    lines = []
    for i, curve in enumerate(fill_curves):
        pts = _dedupe([(float(p[0]), float(p[1])) for p in curve], tol)
        if len(pts) < 2:
            raise ValueError(_line_short_message(i))
        if len(pts) > 2 and _same(pts[0], pts[-1], tol):
            raise ValueError(_line_closed_message(i))
        lines.append(pts)
    return lines


def _extend(i, pts, region, reach, tol):
    """The line with each end that stops inside the region carried on, the
    way its end segment points, to the boundary: at most reach."""
    out = list(pts)
    for at_end in (False, True):
        end, inner = (out[-1], out[-2]) if at_end else (out[0], out[1])
        if not region.strictly_inside(end):
            continue
        L = _dist(end, inner)
        d = ((end[0] - inner[0]) / L, (end[1] - inner[1]) / L)
        t = region.ray_hit(end, d)
        if t is None or t > reach + tol:
            raise ValueError(_inside_message(i, at_end, end, t, reach))
        hit = (end[0] + t * d[0], end[1] + t * d[1])
        if at_end:
            out.append(hit)
        else:
            out.insert(0, hit)
    return out


def _clip(pts, region, tol):
    """The rows of one line: its stretches inside the region, each as a
    polyline. Cut where the line crosses the boundary; not where it only
    touches it from inside; a stretch along the boundary is dropped."""
    rows, cur = [], None
    for a, b in zip(pts, pts[1:]):
        near = [(e[0], e[1]) for e in region.near_segment(a, b)]
        ts = _cut_params(a, b, near, tol)
        L = _dist(a, b)
        dx, dy = b[0] - a[0], b[1] - a[1]

        def at(t):
            return a if t == 0.0 else b if t == 1.0 else (a[0] + t * dx, a[1] + t * dy)

        for t0, t1 in zip(ts, ts[1:]):
            if (t1 - t0) * L <= tol:
                continue
            tm = 0.5 * (t0 + t1)
            m = (a[0] + tm * dx, a[1] + tm * dy)
            if not region.on_boundary(m) and region.inside(m):
                if cur is None:
                    cur = [at(t0)]
                cur.append(at(t1))
            elif cur is not None:
                rows.append(cur)
                cur = None
    if cur is not None:
        rows.append(cur)
    return [r for r in (_dedupe(r, tol) for r in rows) if len(r) > 1]


def _cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def _contacts(a, b, c, d, tol):
    """Points segments ab and cd share (within tol); empty when apart."""
    d1, d2, d3, d4 = _cross(a, b, c), _cross(a, b, d), _cross(c, d, a), _cross(c, d, b)
    if d1 * d2 < 0.0 and d3 * d4 < 0.0:
        t = d3 / (d3 - d4)
        return [(a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]))]
    pts = [p for p, (s0, s1) in ((a, (c, d)), (b, (c, d)), (c, (a, b)), (d, (a, b)))
           if _on_segment(p, s0, s1, tol)]
    if len(pts) > 1:
        # Overlapping: its middle too, which an overlap on the boundary at
        # both ends may still have inside.
        far = max(((p, q) for p in pts for q in pts), key=lambda pq: _dist(*pq))
        pts.append((0.5 * (far[0][0] + far[1][0]), 0.5 * (far[0][1] + far[1][1])))
    return pts


def _check_crossings(rows, region, tol):
    """Refuse two rows that meet inside the region, or a row that meets
    itself there. Rows meeting on the boundary are fine. Sweep and prune
    on x: a pair is tested only where their boxes overlap."""
    segs = []
    for r, row in enumerate(rows):
        for k, (a, b) in enumerate(zip(row["pts"], row["pts"][1:])):
            segs.append((min(a[0], b[0]) - tol, max(a[0], b[0]) + tol,
                         min(a[1], b[1]) - tol, max(a[1], b[1]) + tol, r, k, a, b))
    segs.sort(key=lambda s: s[0])
    active = []
    for s in segs:
        active = [o for o in active if o[1] >= s[0]]
        for o in active:
            if o[2] > s[3] or s[2] > o[3]:
                continue
            if o[4] == s[4] and abs(o[5] - s[5]) <= 1:
                continue
            for p in _contacts(o[6], o[7], s[6], s[7], tol):
                if region.on_boundary(p):
                    continue
                raise ValueError(_cross_message(rows[o[4]]["line"], rows[s[4]]["line"], p))
        active.append(s)


# --- the planar graph --------------------------------------------------------

class _Points(object):
    """Points within tol of each other are one: the first one given."""

    def __init__(self, tol):
        self.tol = tol
        self.h = max(tol, 1e-12)
        self.pts = []
        self.grid = {}

    def add(self, p):
        i, j = int(math.floor(p[0] / self.h)), int(math.floor(p[1] / self.h))
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                for v in self.grid.get((i + di, j + dj), ()):
                    if _same(self.pts[v], p, self.tol):
                        return v
        self.pts.append(p)
        self.grid.setdefault((i, j), []).append(len(self.pts) - 1)
        return len(self.pts) - 1


class _Graph(object):
    """Half-edges: boundary ones only with the region on their left, row
    ones both ways. Each is (origin, dest, points, row, forward)."""

    def __init__(self):
        self.he = []
        self.out = {}

    def add(self, u, v, pts, row=-1, forward=True):
        self.he.append((u, v, pts, row, forward))
        self.out.setdefault(u, []).append(len(self.he) - 1)
        return len(self.he) - 1

    def angle_out(self, h):
        pts = self.he[h][2]
        return math.atan2(pts[1][1] - pts[0][1], pts[1][0] - pts[0][0])

    def angle_back(self, h):
        pts = self.he[h][2]
        return math.atan2(pts[-2][1] - pts[-1][1], pts[-2][0] - pts[-1][0])

    def next(self, h, allowed=None):
        """The half-edge after h round the face on h's left: the first one
        out of h's end clockwise from h itself, turned back."""
        ref = self.angle_back(h)
        best, best_cw = None, None
        for g in self.out.get(self.he[h][1], ()):
            if allowed is not None and g not in allowed:
                continue
            cw = (ref - self.angle_out(g)) % (2.0 * math.pi)
            if cw <= 1e-15:
                cw = 2.0 * math.pi
            if best is None or cw < best_cw:
                best, best_cw = g, cw
        return best

    def loops(self, hes=None):
        allowed = None if hes is None else set(hes)
        order = range(len(self.he)) if hes is None else hes
        seen, out = set(), []
        for h0 in order:
            if h0 in seen:
                continue
            loop, h = [], h0
            while h is not None and h not in seen:
                seen.add(h)
                loop.append(h)
                h = self.next(h, allowed)
            out.append(loop)
        return out

    def polygon(self, loop):
        pts = []
        for h in loop:
            pts.extend(self.he[h][2][:-1])
        return pts


def _region_left(rings):
    """Per ring: whether the region lies on its left, walked in its order."""
    out = []
    for k, ring in enumerate(rings):
        depth = sum(1 for j, other in enumerate(rings) if j != k and _point_in_ring(ring[0], other))
        out.append((polygon_area(ring) > 0.0) == (depth % 2 == 0))
    return out


def _build_graph(rings, rows, region, tol):
    """Snap the rows' ends and touch points onto the boundary, split the
    rings there, and build the half-edges. Each row's points are replaced
    by its snapped ones, and row["subs"] lists its half-edges, forward."""
    points = _Points(tol)
    ring_ids = [[points.add(p) for p in ring] for ring in rings]
    ring_vertex = set(v for ids in ring_ids for v in ids)
    splits = {}  # edge index -> [(param, vertex)]
    for row in rows:
        pts = row["pts"]
        cuts = [0] + [k for k in range(1, len(pts) - 1) if region.on_boundary(pts[k])] + [len(pts) - 1]
        ids = {}
        for k in cuts:
            v = points.add(pts[k])
            pts[k] = points.pts[v]
            ids[k] = v
            if v in ring_vertex:
                continue
            on = region.edges_at(pts[k])
            if not on:
                on = [min((_point_segment(pts[k], e[0], e[1]), i) for i, e in enumerate(region.edges))]
            _, e = min(on)
            a, b = region.edges[e][0], region.edges[e][1]
            dx, dy = b[0] - a[0], b[1] - a[1]
            t = ((pts[k][0] - a[0]) * dx + (pts[k][1] - a[1]) * dy) / (dx * dx + dy * dy)
            if v not in [x for _, x in splits.setdefault(e, [])]:
                splits[e].append((t, v))
        row["cuts"] = [(k, ids[k]) for k in cuts]

    graph = _Graph()
    left = _region_left(rings)
    for e, (a, b, r, i) in enumerate(region.edges):
        ids = [ring_ids[r][i]] + [v for _, v in sorted(splits.get(e, []))] + \
              [ring_ids[r][(i + 1) % len(rings[r])]]
        ids = [v for k, v in enumerate(ids) if k == 0 or v != ids[k - 1]]
        for u, v in zip(ids, ids[1:]):
            if left[r]:
                graph.add(u, v, [points.pts[u], points.pts[v]])
            else:
                graph.add(v, u, [points.pts[v], points.pts[u]])
    for r, row in enumerate(rows):
        row["subs"] = []
        for (k0, u), (k1, v) in zip(row["cuts"], row["cuts"][1:]):
            seg = row["pts"][k0:k1 + 1]
            f = graph.add(u, v, seg, r, True)
            graph.add(v, u, seg[::-1], r, False)
            row["subs"].append(f)
    return graph


# --- the cut -----------------------------------------------------------------

def decompose_along(curves, fill_curves, reach=0.0, tol=DEFAULT_TOL):
    """Cut the region into cells along the given fill lines.

    curves: the region's boundary, closed polygons [(x, y), ...], even-odd
        rule (holes need no marking); a closing point may be repeated.
    fill_curves: open polylines [(x, y), ...], in order from one side of
        the region to the other; each may point either way; no two may
        cross inside the region.
    reach: how far an end that stops inside the region may be carried on,
        the way its end segment points, to meet the boundary.
    tol: points this close are one.

    Returns a Decomposition of AlongCells and AlongPortals, angle None (no
    sweep direction), rings the boundary with closing points dropped. Each
    row (a fill line's stretch inside the region) is in exactly one cell.
    Raises ValueError for a curve of fewer than 3 points, a fill line of
    fewer than 2 or closed, an end inside the region beyond reach, two fill
    lines (or one with itself) crossing inside the region, and fill lines
    out of order.
    """
    if not reach >= 0.0:
        raise ValueError("reach cannot be negative")
    if tol < 0.0:
        raise ValueError("tol cannot be negative")
    rings = _check_rings(curves)
    lines = _check_lines(fill_curves, tol)
    region = _Region(rings, tol)

    rows = []
    for i, pts in enumerate(lines):
        for r in _clip(_extend(i, pts, region, reach, tol), region, tol):
            rows.append({"line": i, "pts": r})
    _check_crossings(rows, region, tol)
    graph = _build_graph(rings, rows, region, tol)
    return _cells(rings, rows, graph, tol)


def _cells(rings, rows, graph, tol):
    he = graph.he

    # Faces: each counter-clockwise loop, with the clockwise loops (pieces
    # of boundary no row joins to it) that lie in it.
    outer, inner = [], []
    for loop in graph.loops():
        (outer if polygon_area(graph.polygon(loop)) > 0.0 else inner).append(loop)
    polys = [graph.polygon(loop) for loop in outer]
    areas = [polygon_area(p) for p in polys]
    face_of = {}
    for f, loop in enumerate(outer):
        for h in loop:
            face_of[h] = f
    holes = {}  # face -> its inner loops
    for loop in inner:
        probe = he[loop[0]][2][0]
        within = [f for f in range(len(outer)) if _point_in_ring(probe, polys[f])]
        if within:
            holes.setdefault(min(within, key=lambda f: areas[f]), []).append(loop)

    # An inner loop with a row on it is a part of the region's rows cut
    # off from the boundary around it; one without is a hole no row
    # reaches, left alone, along with anything inside it that no row does.
    dropped = set()
    for f, loops in holes.items():
        for loop in loops:
            hole = graph.polygon(loop)
            if any(he[h][3] >= 0 for h in loop):
                raise ValueError(_no_boundary_message(hole[0]))
            for g in range(len(outer)):
                if g != f and _point_in_ring(polys[g][0], hole):
                    if any(he[h][3] >= 0 for h in outer[g]):
                        raise ValueError(_in_hole_message(polys[g][0]))
                    dropped.add(g)
    faces = [f for f in range(len(outer)) if f not in dropped]

    # Which faces lie on each side of each row ('L' left of it as given).
    side_faces = {}
    face_sides = {f: [] for f in faces}
    for r, row in enumerate(rows):
        for s, forward in (("L", True), ("R", False)):
            fs = []
            for h in row["subs"]:
                f = face_of[h if forward else h + 1]
                if f not in fs:
                    fs.append(f)
                if (r, s) not in face_sides[f]:
                    face_sides[f].append((r, s))
            side_faces[(r, s)] = fs

    def line(r):
        return rows[r]["line"]

    # Bands, and the order they check.
    link = {}  # (row, side) -> row across the band
    band_of = {}
    bands = set()
    for f in faces:
        sides = face_sides[f]
        if len(sides) != 2 or sides[0][0] == sides[1][0]:
            continue
        (r1, s1), (r2, s2) = sides
        if abs(line(r1) - line(r2)) > 1:
            raise ValueError(_order_face_message(line(r1), line(r2), polys[f][0]))
        if line(r1) == line(r2):
            continue
        if side_faces[(r1, s1)] == [f] and side_faces[(r2, s2)] == [f]:
            bands.add(f)
            link[(r1, s1)], link[(r2, s2)] = r2, r1
            band_of[(r1, r2)] = band_of[(r2, r1)] = f
    for r in range(len(rows)):
        if (r, "L") in link and (r, "R") in link and line(link[(r, "L")]) == line(link[(r, "R")]):
            raise ValueError(_order_sides_message(line(link[(r, "L")]), line(r)))

    # Chains of rows joined by bands: the cells with rows.
    chains, seen = [], set()
    for r in range(len(rows)):
        if r in seen or ((r, "L") in link and (r, "R") in link):
            continue
        chain, prev, cur = [], None, r
        while cur is not None and cur not in seen:
            seen.add(cur)
            chain.append(cur)
            nxt = [link[(cur, s)] for s in ("L", "R") if (cur, s) in link and link[(cur, s)] != prev]
            prev, cur = cur, (nxt[0] if nxt else None)
        if line(chain[-1]) < line(chain[0]):
            chain.reverse()
        chains.append(chain)
    if len(seen) != len(rows):
        raise ValueError(_ORDER_RING_MESSAGE)

    # Each row pointed so that up (toward the next line) is on its left.
    def up_side(r, chain, k):
        if len(chain) > 1:
            if k + 1 < len(chain):
                return "L" if link.get((r, "L")) == chain[k + 1] else "R"
            return "R" if link.get((r, "L")) == chain[k - 1] else "L"
        score = {}
        for s in ("L", "R"):
            score[s] = sum((line(r2) > line(r)) - (line(r2) < line(r))
                           for f in side_faces[(r, s)] for r2, _ in face_sides[f] if r2 != r)
        return "R" if score["R"] > score["L"] else "L"

    up = {}
    cell_of_row = {}
    chains.sort(key=lambda c: (line(c[0]), c[0]))
    for c, chain in enumerate(chains):
        for k, r in enumerate(chain):
            up[r] = up_side(r, chain, k)
            cell_of_row[r] = c

    # Every other face goes to a cell with rows, or is a cell of its own.
    face_cell = {}
    for f in bands:
        r1, r2 = [r for r, _ in face_sides[f]]
        face_cell[f] = cell_of_row[r1]
    extra = []
    for f in faces:
        if f in bands:
            continue
        sides = face_sides[f]
        target = None
        if sides:
            ids = [line(r) for r, _ in sides]
            low = list(dict.fromkeys(r for r, _ in sides if line(r) == min(ids)))
            high = list(dict.fromkeys(r for r, _ in sides if line(r) == max(ids)))
            pick = low[0] if len(low) == 1 else high[0] if len(high) == 1 else None
            if pick is not None:
                c = cell_of_row[pick]
                if sum(1 for r, _ in sides if cell_of_row[r] == c) == 1:
                    target = c
        if target is None:
            face_cell[f] = len(chains) + len(extra)
            extra.append(f)
        else:
            face_cell[f] = target

    # Outlines, rows, sides.
    members = {}
    for f in faces:
        members.setdefault(face_cell[f], []).append(f)
    cells = []
    for c in range(len(chains) + len(extra)):
        chain = chains[c] if c < len(chains) else []
        oriented = [rows[r]["pts"] if up[r] == "L" else rows[r]["pts"][::-1] for r in chain]
        outline = _outline(graph, outer, members.get(c, []), oriented, tol)
        sides = []
        for k in range(len(chain) - 1):
            sides.append(_band_sides(graph, outer[band_of[(chain[k], chain[k + 1])]],
                                     chain[k], chain[k + 1]))
        cells.append(AlongCell(outline, oriented, [line(r) for r in chain], sides))

    # Portals: every stretch of row with another cell across it.
    portals = []
    for r, row in enumerate(rows):
        c = cell_of_row[r]
        for s, forward in (("L", True), ("R", False)):
            runs = []
            for h in row["subs"]:
                other = face_cell[face_of[h if forward else h + 1]]
                if other == c:
                    continue
                if runs and runs[-1][0] == other and runs[-1][1][-1] == he[h][2][0]:
                    runs[-1][1].extend(he[h][2][1:])
                else:
                    runs.append((other, list(he[h][2])))
            for other, path in runs:
                if up[r] == "R":
                    path = path[::-1]
                a, b = (c, other) if s == up[r] else (other, c)
                portals.append(AlongPortal(a, b, path[0], path[-1], path))
    return Decomposition(cells, portals, None, rings)


def _outline(graph, outer, faces, oriented, tol):
    """The boundary of the faces' union, counter-clockwise: their loops'
    half-edges, less each row stretch with the union on both sides. A cell
    of one row and no face is the row out and back."""
    if not faces:
        row = oriented[0]
        return _dedupe(list(row) + list(row[-2:0:-1]), tol)
    hes = set(h for f in faces for h in outer[f])
    keep = []
    for h in sorted(hes):
        if graph.he[h][3] >= 0:
            twin = h + 1 if graph.he[h][4] else h - 1
            if twin in hes:
                continue
        keep.append(h)
    loops = graph.loops(keep)
    # Faces meeting at a single point make two loops through it: one ring.
    while len(loops) > 1:
        a = loops.pop()
        for i, b in enumerate(loops):
            shared = set(graph.he[h][0] for h in a) & set(graph.he[h][0] for h in b)
            if shared:
                v = min(shared)
                ka = [graph.he[h][0] for h in a].index(v)
                kb = [graph.he[h][0] for h in b].index(v)
                loops[i] = b[kb:] + b[:kb] + a[ka:] + a[:ka]
                break
        else:
            raise ValueError(_OUTLINE_MESSAGE)
    pts = _dedupe(graph.polygon(loops[0]), tol)
    if len(pts) > 1 and _same(pts[0], pts[-1], tol):
        pts.pop()
    return pts


def _band_sides(graph, loop, lower, upper):
    """(left, right) for the band between rows lower and upper: the
    boundary vertices its loop passes between them, from lower to upper.
    Counter-clockwise, the loop runs along lower left to right, up the
    right side, back along upper and down the left side."""
    he = graph.he
    n = len(loop)

    def arc_after(row):
        # The ends of the boundary half-edges after the row's run, the
        # last (the other row's end) left out.
        i = next(k for k in range(n) if he[loop[k]][3] == row and he[loop[(k + 1) % n]][3] != row)
        pts = []
        k = (i + 1) % n
        while he[loop[k]][3] < 0:
            pts.append(he[loop[k]][2][-1])
            k = (k + 1) % n
        return pts[:-1]

    return (arc_after(upper)[::-1], arc_after(lower))


# --- the fill ----------------------------------------------------------------

def fill_along(dec, link=ZIGZAG):
    """Link each cell's rows into one polyline: a Fill per cell, as
    coverage_path.fill_cells gives them.

    The rows alternate direction, and each joins the next along the cell's
    side (cell.sides), so the walk never leaves the cell. Walks:
      FORWARD           from the left end of the lowest row
      REVERSE           FORWARD the other way
      MIRRORED          from the right end of the lowest row
      MIRRORED_REVERSE  MIRRORED the other way
    `lines` are the rows, whole. A cell with no rows has none, and no walk.
    Only ZIGZAG linking is offered.
    """
    if link != ZIGZAG:
        raise ValueError("fill_along links ZIGZAG only")
    fills = []
    for i, cell in enumerate(dec.cells):
        if not cell.rows:
            fills.append(Fill(i, [], [], []))
            continue
        fills.append(Fill(i, _zigzag(cell, True), _zigzag(cell, False),
                          [list(row) for row in cell.rows]))
    return fills


def _zigzag(cell, from_left):
    pts = []
    at_left = from_left
    for k, row in enumerate(cell.rows):
        if k > 0:
            left, right = cell.sides[k - 1]
            # The last row ran toward the right end when it started left.
            pts.extend(right if at_left else left)
            at_left = not at_left
        for p in (row if at_left else row[::-1]):
            if not pts or pts[-1] != p:
                pts.append(p)
    return pts
