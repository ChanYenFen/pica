"""Coverage path planning: one continuous path over a region.

Four stages, each usable on its own: decompose (cut the region into
monotone cells), fill_cells (fill lines per cell, linked into one polyline
per cell, walkable four ways; hatch_region does both),
travel (join two points down the middle of the cells, hidden under later
filling where it can be), plan (order the cells and their walks into
one path). No trims anywhere: a travel always exists. plan_outside is
plan with every travel outside the region instead, clear of it.

Pure Python, no Rhino. The region is a list of closed rings in plane
coordinates, read with the even-odd rule, so holes need no special marking
and nesting any depth works.

The cut is a boustrophedon decomposition along a sweep direction: every
scanline perpendicular to the direction crosses a cell in exactly one
interval, so a zig-zag fill of a cell never leaves it. Cells meet across
*portals*, the open intervals where two cells share a scanline; a travel
move between cells goes through portals, and a cell touching another only
at a point has no portal to it.

How the cut is made. All vertex heights (after rotating the sweep direction
onto +y) are the slab boundaries. Inside one slab no edge starts or ends, so
the spans on every scanline are the same two edges, and the slab's spans are
read once, at its midpoint. That midpoint is strictly between two distinct
vertex heights, so no scanline ever passes through a vertex or along a
horizontal edge: the usual degeneracies cannot arise. Each span is a
trapezoid; trapezoids in consecutive slabs are the same cell when they
overlap on the shared boundary one-to-one, and a portal otherwise.
"""

import bisect
import heapq
import math
import random

# Vertex heights closer than this (in input units) are one slab boundary;
# a span or an overlap narrower than this is nothing.
DEFAULT_TOL = 1e-9


class Cell(object):
    """One monotone cell.

    `outline` is its boundary polygon in the input frame, counter-clockwise,
    first vertex not repeated. `rows` is the cell in the sweep frame: a list
    of (y, x_left, x_right) at every slab boundary it spans, bottom to top,
    with a boundary listed twice where the cell steps sideways across it
    (a horizontal edge). `rows` is what the fill stage will walk.
    """

    __slots__ = ("outline", "rows")

    def __init__(self, outline, rows):
        self.outline = outline
        self.rows = rows


class Portal(object):
    """An open interval of scanline shared by two cells, in the input frame."""

    __slots__ = ("cell_a", "cell_b", "p0", "p1")

    def __init__(self, cell_a, cell_b, p0, p1):
        self.cell_a, self.cell_b = cell_a, cell_b
        self.p0, self.p1 = p0, p1


class Decomposition(object):
    """`rings` is the region boundary as given, closing vertex stripped:
    what a travel keeps its clearance from."""

    __slots__ = ("cells", "portals", "angle", "rings")

    def __init__(self, cells, portals, angle, rings):
        self.cells = cells
        self.portals = portals
        self.angle = angle
        self.rings = rings

    def neighbours(self, i):
        """Indices of the cells that share a portal with cell i."""
        out = []
        for p in self.portals:
            if p.cell_a == i:
                out.append(p.cell_b)
            elif p.cell_b == i:
                out.append(p.cell_a)
        return out


# --- geometry helpers --------------------------------------------------------

def polygon_area(ring):
    """Signed shoelace area; positive for counter-clockwise."""
    n = len(ring)
    s = 0.0
    for i in range(n):
        x0, y0 = ring[i]
        x1, y1 = ring[(i + 1) % n]
        s += x0 * y1 - x1 * y0
    return 0.5 * s


def region_area(rings):
    """Area under the even-odd rule: the absolute areas of the rings add
    or cancel by nesting parity, which the sum of signed areas gives only
    when holes are oriented against their outer ring. Done by parity here so
    orientation does not matter."""
    total = 0.0
    for i, ring in enumerate(rings):
        depth = 0
        probe = ring[0]
        for j, other in enumerate(rings):
            if j != i and _point_in_ring(probe, other):
                depth += 1
        a = abs(polygon_area(ring))
        total += a if depth % 2 == 0 else -a
    return total


def _point_in_ring(pt, ring):
    """Crossing count, used only for the nesting parity of region_area.
    A probe sitting on another ring's boundary counts as outside."""
    x, y = pt
    inside = False
    n = len(ring)
    for i in range(n):
        x0, y0 = ring[i]
        x1, y1 = ring[(i + 1) % n]
        if (y0 > y) != (y1 > y):
            xi = x0 + (y - y0) * (x1 - x0) / (y1 - y0)
            if x < xi:
                inside = not inside
    return inside


def _bands(ring):
    """ring's edges bucketed by y: about sqrt(n) bands, each holding every
    edge whose y-range meets it, so a crossing count looks at a few edges
    instead of all of them (a cell outline along a curve has hundreds)."""
    n = len(ring)
    ys = [v[1] for v in ring]
    y0, y1 = min(ys), max(ys)
    count = max(1, int(math.sqrt(n)))
    h = (y1 - y0) / count if y1 > y0 else 1.0
    buckets = [[] for _ in range(count)]
    for i in range(n):
        a, b = ring[i], ring[(i + 1) % n]
        lo = min(int((min(a[1], b[1]) - y0) / h), count - 1)
        hi = min(int((max(a[1], b[1]) - y0) / h), count - 1)
        for k in range(lo, hi + 1):
            buckets[k].append((a[0], a[1], b[0], b[1]))
    return y0, h, buckets


class _EdgeGrid(object):
    """A cell's boxed edges, (p, q, xmin, ymin, xmax, ymax), on a grid of
    about sqrt(n) by sqrt(n): each edge is listed in every grid square its
    box meets. When an edge's box meets a query box, the two share a
    point, and the square of that point is among the edge's and among the
    query's, because the square of x (and of y) never decreases as x
    does; so near() finds every edge whose box meets the query's, and a
    test over those keeps exactly the edges a test over all would.

    A cell of fewer than linear_below edges is scanned plainly, which is
    faster in Python and keeps the same edges. 0 always uses the grid,
    infinity never; the guard test compares the two."""

    linear_below = 64

    def __init__(self, edges):
        self.edges = edges
        self.k = k = max(1, int(math.sqrt(len(edges))))
        if edges:
            x0, y0 = min(e[2] for e in edges), min(e[3] for e in edges)
            x1, y1 = max(e[4] for e in edges), max(e[5] for e in edges)
        else:
            x0 = y0 = x1 = y1 = 0.0
        # Per axis: where the grid starts and how wide a square is.
        self.ax = (x0, (x1 - x0) / k if x1 > x0 else 1.0)
        self.ay = (y0, (y1 - y0) / k if y1 > y0 else 1.0)
        self.squares = [[] for _ in range(k * k)]
        for i, e in enumerate(edges):
            for r in range(self._square(e[3], self.ay), self._square(e[5], self.ay) + 1):
                for c in range(self._square(e[2], self.ax), self._square(e[4], self.ax) + 1):
                    self.squares[r * k + c].append(i)

    def _square(self, v, axis):
        """The column (or row) of coordinate v, clamped to the grid."""
        f = (v - axis[0]) / axis[1]
        return 0 if f < 0.0 else (self.k - 1 if f >= self.k else int(f))

    def near(self, bx0, by0, bx1, by1):
        """The edges whose box meets [bx0, bx1] x [by0, by1], each once, in
        no particular order."""
        if len(self.edges) < self.linear_below:
            found = self.edges
        else:
            k = self.k
            c0, c1 = self._square(bx0, self.ax), self._square(bx1, self.ax)
            ids = set()
            for r in range(self._square(by0, self.ay), self._square(by1, self.ay) + 1):
                for c in range(c0, c1 + 1):
                    ids.update(self.squares[r * k + c])
            found = [self.edges[i] for i in ids]
        return [e for e in found if e[2] <= bx1 and bx0 <= e[4] and e[3] <= by1 and by0 <= e[5]]


def _in_banded_ring(pt, banded):
    """_point_in_ring over the band holding pt: the same crossings, so the
    same answer."""
    y0, h, buckets = banded
    x, y = pt
    k = int((y - y0) / h) if y >= y0 else -1
    if k < 0 or k >= len(buckets):
        if k == len(buckets) and y - y0 <= h * len(buckets):
            k -= 1
        else:
            return False  # no edge spans y, so no crossing
    inside = False
    for xa, ya, xb, yb in buckets[k]:
        if (ya > y) != (yb > y):
            xi = xa + (y - ya) * (xb - xa) / (yb - ya)
            if x < xi:
                inside = not inside
    return inside


def _rotate(pt, c, s):
    x, y = pt
    return (c * x - s * y, s * x + c * y)


def _strip_closing(ring):
    """A ring may repeat its first vertex last; the cut wants it once."""
    pts = [(float(p[0]), float(p[1])) for p in ring]
    if len(pts) > 1 and pts[0] == pts[-1]:
        pts.pop()
    return pts


# --- the cut -----------------------------------------------------------------

def decompose(rings, angle=0.0, tol=DEFAULT_TOL):
    """Cut the region bounded by `rings` into monotone cells.

    rings: list of closed polygons, each a list of (x, y). Even-odd rule.
    angle: direction of the scanlines in radians, i.e. the direction the
        fill lines of a cell will run; the sweep advances perpendicular to
        it. 0 gives horizontal scanlines, cells monotone in y.
    Returns a Decomposition in the input frame.
    """
    if tol < 0.0:
        raise ValueError("tol cannot be negative")

    # Sweep frame: rotate by -angle so the sweep direction is +y.
    c, s = math.cos(-angle), math.sin(-angle)
    edges = []
    clean_rings = []
    for ring in rings:
        clean = _strip_closing(ring)
        if len(clean) < 3:
            raise ValueError("a ring needs at least three distinct vertices")
        clean_rings.append(clean)
        pts = [_rotate(p, c, s) for p in clean]
        for i in range(len(pts)):
            edges.append((pts[i], pts[(i + 1) % len(pts)]))

    levels = _slab_levels(edges, tol)
    trapezoids = [_slab_spans(edges, levels[k], levels[k + 1], tol)
                  for k in range(len(levels) - 1)]

    cells_rows, portal_rows = _link_slabs(trapezoids, levels, tol)

    # Back to the input frame.
    cb, sb = math.cos(angle), math.sin(angle)
    cells = []
    for rows in cells_rows:
        outline = [_rotate(p, cb, sb) for p in _rows_to_outline(rows)]
        cells.append(Cell(outline, rows))
    portals = []
    for a, b, y, x0, x1 in portal_rows:
        portals.append(Portal(a, b, _rotate((x0, y), cb, sb), _rotate((x1, y), cb, sb)))
    return Decomposition(cells, portals, angle, clean_rings)


def _slab_levels(edges, tol):
    """Distinct vertex heights, ascending; heights within tol are one level."""
    ys = sorted(set(p[1] for e in edges for p in e))
    levels = [ys[0]]
    for y in ys[1:]:
        if y - levels[-1] > tol:
            levels.append(y)
    if len(levels) < 2:
        raise ValueError("the region has no height along the sweep direction")
    return levels


def _x_at(edge, y):
    (x0, y0), (x1, y1) = edge
    return x0 + (y - y0) * (x1 - x0) / (y1 - y0)


def _slab_spans(edges, y_lo, y_hi, tol):
    """The trapezoids of one slab: a list of (xl_lo, xr_lo, xl_hi, xr_hi),
    left to right, each the span's x-interval at the slab's bottom and top.

    Read at the slab midpoint, where no vertex can lie, so each crossing edge
    is strictly crossed. Even-odd pairing of the sorted crossings gives the
    spans; a span thinner than tol (two rings touching along a line) is
    dropped.
    """
    y_mid = 0.5 * (y_lo + y_hi)
    crossing = []
    for e in edges:
        (_, ya), (_, yb) = e
        if (ya < y_mid) != (yb < y_mid):
            crossing.append((_x_at(e, y_mid), e))
    crossing.sort(key=lambda t: t[0])
    if len(crossing) % 2:
        raise ValueError("a scanline crossed the boundary an odd number of "
                         "times; the rings are not closed or they cross each other")

    # Pairs that touch end to start are one span: two rings sharing an edge
    # cancel it under even-odd, and the edge is interior.
    pairs = []
    for i in range(0, len(crossing), 2):
        (xm0, e0), (xm1, e1) = crossing[i], crossing[i + 1]
        if pairs and xm0 - pairs[-1][1] <= tol:
            pairs[-1] = (pairs[-1][0], xm1, pairs[-1][2], e1)
        else:
            pairs.append((xm0, xm1, e0, e1))

    spans = []
    for xm0, xm1, e0, e1 in pairs:
        if xm1 - xm0 <= tol:
            continue
        spans.append((_x_at(e0, y_lo), _x_at(e1, y_lo),
                      _x_at(e0, y_hi), _x_at(e1, y_hi)))
    return spans


def _link_slabs(trapezoids, levels, tol):
    """Merge trapezoids into cells and record portals.

    trapezoids[k] are the spans of the slab between levels[k] and
    levels[k + 1]. Returns (cells_rows, portals): cells_rows[i] is the row
    list of cell i (see Cell.rows); portals holds (cell_a, cell_b, y, x0, x1)
    with cell_a the lower cell.
    """
    # cell_of[k][j]: the cell that trapezoid j of slab k belongs to.
    cell_of = [[-1] * len(tz) for tz in trapezoids]
    cells_rows = []
    portals = []

    for k, here in enumerate(trapezoids):
        below = trapezoids[k - 1] if k > 0 else []
        y_lo, y_hi = levels[k], levels[k + 1]

        # Across the boundary at y_lo: overlaps[j] lists (i, x0, x1) for the
        # trapezoids i below whose top overlaps the bottom of j; above[i]
        # lists the j each i overlaps. A touch at a point is no overlap.
        overlaps = [[] for _ in here]
        above = [[] for _ in below]
        for i, (_, _, bl, br) in enumerate(below):
            for j, (hl, hr, _, _) in enumerate(here):
                x0, x1 = max(bl, hl), min(br, hr)
                if x1 - x0 > tol:
                    overlaps[j].append((i, x0, x1))
                    above[i].append(j)

        for j, (xl_lo, xr_lo, xl_hi, xr_hi) in enumerate(here):
            one_to_one = (len(overlaps[j]) == 1 and len(above[overlaps[j][0][0]]) == 1)
            if one_to_one:
                cell = cell_of[k - 1][overlaps[j][0][0]]
                cell_of[k][j] = cell
                rows = cells_rows[cell]
                # The boundary row is already there from below. Repeat it
                # only where the cell steps sideways, along a horizontal edge.
                _, pl, pr = rows[-1]
                if abs(pl - xl_lo) > tol or abs(pr - xr_lo) > tol:
                    rows.append((y_lo, xl_lo, xr_lo))
                rows.append((y_hi, xl_hi, xr_hi))
            else:
                cell_of[k][j] = len(cells_rows)
                cells_rows.append([(y_lo, xl_lo, xr_lo), (y_hi, xl_hi, xr_hi)])
                for i, x0, x1 in overlaps[j]:
                    portals.append((cell_of[k - 1][i], cell_of[k][j], y_lo, x0, x1))

    return cells_rows, portals


# --- the fill ----------------------------------------------------------------

FORWARD, REVERSE, MIRRORED, MIRRORED_REVERSE = 0, 1, 2, 3

# How a cell's fill lines are linked into one polyline.
#   ZIGZAG   lines alternate direction; each joins the next along the
#            cell's side, so the joins lie on the boundary.
#   ONE_WAY  every line runs the same direction; each joins the next by
#            the shortest way across the cell, from the end of one line
#            to the start of the next (a straight diagonal unless a side
#            bends into its way).
#   ONE_WAY_SEAMS  ONE_WAY, plus one more line through each seam between
#            two cells. Inside a cell the diagonal joins cross the band
#            between two lines; across a portal nothing does, and that band
#            reads as a missing line. The extra line runs through the
#            middle of the band, walked like the others, and belongs to the
#            cell the middle falls in: the lower one when the portal lies at
#            or above it, else the upper. The cells keep their four walks,
#            so the order is still free to choose between them.
ZIGZAG, ONE_WAY, ONE_WAY_SEAMS = 0, 1, 2


class Fill(object):
    """The polyline that covers one cell, in the input frame.

    A cell can be walked four ways, `walks[direction]`:
      FORWARD           bottom to top in the sweep, from the left end of
                        the lowest line
      REVERSE           FORWARD walked the other way
      MIRRORED          bottom to top, from the right end of the lowest line
      MIRRORED_REVERSE  MIRRORED walked the other way
    All four lay the same lines; they differ in which corner they enter at
    and which they leave from, which is what the order of cells chooses
    between. A walk's entry is its first point and its exit its last.
    Linked ONE_WAY, every walk leaves at the corner across from where it
    entered; linked ZIGZAG, that depends on the line count.
    `lines` are the fill lines themselves, bottom to top, each as its
    (left end, right end): what a travel is routed along the middle of.
    """

    __slots__ = ("cell", "walks", "lines")

    def __init__(self, cell, forward, mirrored, lines):
        self.cell = cell
        self.walks = (forward, forward[::-1], mirrored, mirrored[::-1])
        self.lines = lines

    @property
    def forward(self):
        return self.walks[FORWARD]

    @property
    def reverse(self):
        return self.walks[REVERSE]

    @property
    def line_count(self):
        return len(self.lines)


def fill_cells(dec, spacing, phase=0.0, link=ZIGZAG, tol=DEFAULT_TOL, grid_only=False):
    """Lay fill lines across every cell of a Decomposition and link each
    cell's lines into one polyline.

    spacing: distance between lines, in input units. Must be > 0.
    phase: offset of the line grid along the sweep. Lines sit at
        phase + k * spacing for integer k, in the sweep frame, for every
        cell alike, so lines of neighbouring cells are collinear across a
        portal and the pattern reads as one. A cell too thin to catch a
        grid line gets one line through its middle, unless grid_only.
    A grid line exactly on a portal belongs to the cell above it; the cell
    below stops short of it, or that row would be filled twice.
    link: ZIGZAG, ONE_WAY or ONE_WAY_SEAMS, see their definitions. The
        grid lines are the same every way; only the joins between them
        differ, and ONE_WAY_SEAMS adds its seam lines, off the grid, to the
        cells' `lines` as well as their walks: travel is routed along them
        like any other line, so a walk that ends on one leaves cleanly.
    grid_only: every line on the grid, so every two neighbouring lines are
        exactly spacing apart: a cell too thin to catch a grid line gets
        none and is left out of a plan, as a plain hatch leaves it.
        ONE_WAY_SEAMS, whose seams lie off the grid, is refused with it.
    Returns one Fill per cell, in cell order.
    """
    if spacing <= 0.0:
        raise ValueError("spacing must be greater than 0")
    if link not in (ZIGZAG, ONE_WAY, ONE_WAY_SEAMS):
        raise ValueError("link must be ZIGZAG (0), ONE_WAY (1) or ONE_WAY_SEAMS (2)")
    if grid_only and link == ONE_WAY_SEAMS:
        raise ValueError("ONE_WAY_SEAMS lays its seams off the grid, which grid_only refuses")
    cb, sb = math.cos(dec.angle), math.sin(dec.angle)
    has_above = set(p.cell_a for p in dec.portals)
    zig = []
    for i, cell in enumerate(dec.cells):
        drop_top = i in has_above
        pts, lines = _zigzag(cell.rows, spacing, phase, tol, True, drop_top, grid_only)
        mirrored, _ = _zigzag(cell.rows, spacing, phase, tol, False, drop_top, grid_only)
        zig.append((pts, mirrored, lines))
    seams = _seam_lines(dec, [lines for _, _, lines in zig], tol) if link == ONE_WAY_SEAMS else {}
    fills = []
    for i, cell in enumerate(dec.cells):
        pts, mirrored, lines = zig[i]
        if link in (ONE_WAY, ONE_WAY_SEAMS):
            if lines and i in seams:
                below, above = seams[i]
                lines = ([below] if below else []) + lines + ([above] if above else [])
            pts = _one_way(cell.rows, lines, True, tol)
            mirrored = _one_way(cell.rows, lines, False, tol)
        fills.append(Fill(i,
                          [_rotate(p, cb, sb) for p in pts],
                          [_rotate(p, cb, sb) for p in mirrored],
                          [(_rotate((xl, y), cb, sb), _rotate((xr, y), cb, sb))
                           for y, xl, xr in lines]))
    return fills


def hatch_region(rings, spacing, angle=0.0, phase=0.0, link=ZIGZAG, tol=DEFAULT_TOL):
    """Cut a region into monotone cells and hatch each: decompose followed
    by fill_cells, with the same arguments. Returns (dec, fills): dec.cells
    are the cells, fills[i].lines cell i's fill lines, fills[i].walks its
    linked polyline, four ways."""
    dec = decompose(rings, angle=angle, tol=tol)
    return dec, fill_cells(dec, spacing, phase=phase, link=link, tol=tol)


def _interval_at(rows, y):
    """The cell's x-interval on the scanline y, from its rows. At a boundary
    the cell steps across, the interval is the union of both sides."""
    xl, xr = None, None
    for k in range(len(rows) - 1):
        y0, l0, r0 = rows[k]
        y1, l1, r1 = rows[k + 1]
        if y < y0 or y > y1:
            continue
        if y1 == y0:
            a, b = min(l0, l1), max(r0, r1)
        else:
            t = (y - y0) / (y1 - y0)
            a, b = l0 + t * (l1 - l0), r0 + t * (r1 - r0)
        xl = a if xl is None else min(xl, a)
        xr = b if xr is None else max(xr, b)
    return xl, xr


def _zigzag(rows, spacing, phase, tol, start_left=True, drop_top=False, grid_only=False):
    """Fill one cell in the sweep frame: (points, lines), lines as (y, xl, xr).

    Lines are the grid lines inside the cell's height, bottom to top,
    walked in alternating directions, the lowest one left to right when
    start_left, else right to left. Between two lines the
    polyline follows the cell's side chain through the corners in
    between, so it stays inside a side that bends inward. A row vertex
    the side runs straight through is left out: the cut puts one on every
    side at the height of every vertex of the region, so most are only
    that. drop_top leaves out a line exactly on the cell's top. grid_only
    lays no line through the middle of a cell that catches none.
    """
    y_bot, y_top = rows[0][0], rows[-1][0]
    k0 = int(math.ceil((y_bot - phase) / spacing - 1e-9))
    if drop_top:
        k1 = int(math.ceil((y_top - phase) / spacing - 1e-9)) - 1
    else:
        k1 = int(math.floor((y_top - phase) / spacing + 1e-9))
    ys = [phase + k * spacing for k in range(k0, k1 + 1)]
    ys = [min(max(y, y_bot), y_top) for y in ys]

    lines = []
    for y in ys:
        xl, xr = _interval_at(rows, y)
        if xl is not None and xr - xl > tol:
            lines.append((y, xl, xr))
    if not lines:
        if grid_only:
            return [], []
        y = 0.5 * (y_bot + y_top)
        xl, xr = _interval_at(rows, y)
        if xl is None or xr - xl <= tol:
            return [], []
        lines.append((y, xl, xr))

    pts = []
    for n, (y, xl, xr) in enumerate(lines):
        left_to_right = (n % 2 == 0) == start_left
        if n > 0:
            # Side chain from the previous line's end up to this one's start.
            y_prev = lines[n - 1][0]
            # This line starts where the last one ended: on the left if it
            # runs left to right. Index into (y, xl, xr).
            side = 1 if left_to_right else 2
            start = (xl, y) if left_to_right else (xr, y)
            chain = [(row[side], row[0]) for row in rows if y_prev < row[0] < y]
            for i, v in enumerate(chain):
                nxt = chain[i + 1] if i + 1 < len(chain) else start
                if not _on_segment(v, pts[-1], nxt, tol):
                    _add_corner(pts, v, start, tol)
        if left_to_right:
            pts.append((xl, y))
            pts.append((xr, y))
        else:
            pts.append((xr, y))
            pts.append((xl, y))
    return pts, lines


def _add_corner(pts, v, nxt, tol):
    """Append corner v unless it is within tol of the last point or of nxt:
    a step of no length makes an invalid curve."""
    if not _same(v, pts[-1], tol) and not _same(v, nxt, tol):
        pts.append(v)


def _seam_lines(dec, lines, tol):
    """ONE_WAY_SEAMS' extra lines: {cell: (below, above)}, each a line
    (y, xl, xr) in the sweep frame or None. For each portal, the band runs
    from the lower cell's top line to the upper cell's bottom line; its
    middle goes to whichever cell holds it, across that cell's whole width
    there. A cell gets at most one extra line on each side: every portal on
    one side of a cell lies at the same height, so they share the middle."""
    out = {}
    for p in dec.portals:
        a, b = p.cell_a, p.cell_b
        if not lines[a] or not lines[b]:
            continue
        y_lo, y_hi = lines[a][-1][0], lines[b][0][0]
        y_mid = 0.5 * (y_lo + y_hi)
        if y_hi - y_lo <= tol:
            continue
        y_portal = dec.cells[b].rows[0][0]
        owner, side = (a, 1) if y_mid <= y_portal + tol else (b, 0)
        pair = out.setdefault(owner, [None, None])
        if pair[side] is not None:
            continue
        xl, xr = _interval_at(dec.cells[owner].rows, y_mid)
        if xl is not None and xr - xl > tol:
            pair[side] = (y_mid, xl, xr)
    return {c: (pair[0], pair[1]) for c, pair in out.items()}


def _one_way(rows, lines, start_left, tol):
    """The lines walked all in one direction, bottom to top, left to right
    when start_left, each joined to the next by the shortest way through
    the cell. In the sweep frame, like _zigzag."""
    pts = []
    for n, (y, xl, xr) in enumerate(lines):
        a, b = ((xl, y), (xr, y)) if start_left else ((xr, y), (xl, y))
        if n > 0:
            for v in _shortest_in_cell(rows, pts[-1], a, tol)[1:-1]:
                _add_corner(pts, v, a, tol)
        pts.append(a)
        pts.append(b)
    return pts


def _narrowest(rows, y_lo, y_hi):
    """(y, xl, xr) at each row height strictly between y_lo and y_hi,
    keeping the narrower interval where the cell steps at that height."""
    out = {}
    for y, xl, xr in rows:
        if y_lo < y < y_hi:
            if y in out:
                lo, hi = out[y]
                out[y] = (max(lo, xl), min(hi, xr))
            else:
                out[y] = (xl, xr)
    return sorted((y, lo, hi) for y, (lo, hi) in out.items())


def _shortest_in_cell(rows, a, b, tol):
    """The shortest polyline from a to b inside a monotone cell, a below b
    (sweep frame). The sides are straight between row heights, so a
    segment is inside when it is inside at every row height it crosses,
    and the shortest path bends only at row vertices, climbing as it goes."""
    levels = _narrowest(rows, a[1], b[1])

    def clear(p, q):
        for y, lo, hi in levels:
            if p[1] < y < q[1]:
                x = p[0] + (q[0] - p[0]) * (y - p[1]) / (q[1] - p[1])
                if x < lo - tol or x > hi + tol:
                    return False
        return True

    if clear(a, b):
        return [a, b]
    nodes = [a]
    for y, lo, hi in levels:
        nodes.append((lo, y))
        nodes.append((hi, y))
    nodes.append(b)
    dist = [math.inf] * len(nodes)
    prev = [None] * len(nodes)
    dist[0] = 0.0
    # Nodes are in height order and the path climbs, so one pass settles all.
    for j in range(1, len(nodes)):
        for i in range(j):
            if dist[i] < math.inf and nodes[i][1] < nodes[j][1] and clear(nodes[i], nodes[j]):
                d = dist[i] + _dist(nodes[i], nodes[j])
                if d < dist[j]:
                    dist[j], prev[j] = d, i
    path, j = [], len(nodes) - 1
    while j is not None:
        path.append(nodes[j])
        j = prev[j]
    return path[::-1]


def _rows_to_outline(rows):
    """Cell boundary from its rows: up the right side, down the left,
    counter-clockwise in the sweep frame."""
    pts = []
    for y, xl, xr in rows:
        pts.append((xr, y))
    for y, xl, xr in reversed(rows):
        pts.append((xl, y))
    # Consecutive duplicates appear where a row is listed twice without a
    # step on that side.
    out = []
    for p in pts:
        if not out or out[-1] != p:
            out.append(p)
    if len(out) > 1 and out[0] == out[-1]:
        out.pop()
    return out


# --- the travel --------------------------------------------------------------

def _norm(dx, dy):
    """Length of (dx, dy) as sqrt, not hypot: sqrt is correctly rounded on
    every platform, a C library's hypot is not, and the C++ port must match
    this to the last bit or ties fall differently."""
    return math.sqrt(dx * dx + dy * dy)


def _dist(a, b):
    return _norm(a[0] - b[0], a[1] - b[1])


def _same(a, b, tol):
    return _dist(a, b) <= tol


def _on_segment(p, a, b, tol):
    dx, dy = b[0] - a[0], b[1] - a[1]
    L2 = dx * dx + dy * dy
    if L2 == 0.0:
        return _same(p, a, tol)
    t = min(max(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2, 0.0), 1.0)
    return _same(p, (a[0] + t * dx, a[1] + t * dy), tol)


def _in_closed_polygon(p, ring, tol):
    """Inside or on the boundary."""
    n = len(ring)
    for i in range(n):
        if _on_segment(p, ring[i], ring[(i + 1) % n], tol):
            return True
    return _point_in_ring(p, ring)


def _inside_union(p, rings, tol):
    return any(_in_closed_polygon(p, r, tol) for r in rings)


def _segment_inside_union(a, b, rings, tol):
    """True if the whole segment ab lies in the closed union of rings.

    The segment is cut at every point where it meets a ring edge, so each
    piece lies wholly inside or wholly outside; the midpoint of each piece
    decides it. Collinear overlaps are cut at the edge endpoints.
    """
    if not (_inside_union(a, rings, tol) and _inside_union(b, rings, tol)):
        return False
    dx, dy = b[0] - a[0], b[1] - a[1]
    L = _norm(dx, dy)
    if L <= tol:
        return True
    ts = _cuts(a, b, rings, tol)
    for t0, t1 in zip(ts, ts[1:]):
        if (t1 - t0) * L <= tol:
            continue
        tm = 0.5 * (t0 + t1)
        if not _inside_union((a[0] + tm * dx, a[1] + tm * dy), rings, tol):
            return False
    return True


def _cuts(a, b, rings, tol):
    """Sorted parameters along ab, 0 and 1 included, where it meets a ring
    edge; between two consecutive ones the segment does not cross any."""
    return _cut_params(a, b, ((r[i], r[(i + 1) % len(r)]) for r in rings for i in range(len(r))), tol)


def _cut_params(a, b, edges, tol):
    """As _cuts, against any iterable of edges (p, q)."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    L = _norm(dx, dy)
    ts = [0.0, 1.0]
    for p, q in edges:
        ex, ey = q[0] - p[0], q[1] - p[1]
        ap = (p[0] - a[0], p[1] - a[1])
        denom = dx * ey - dy * ex
        if abs(denom) > tol * L * _norm(ex, ey):
            t = (ap[0] * ey - ap[1] * ex) / denom
            u = (ap[0] * dy - ap[1] * dx) / denom
            if 0.0 <= t <= 1.0 and 0.0 <= u <= 1.0:
                ts.append(t)
        elif abs(ap[0] * dy - ap[1] * dx) <= tol * L:
            for r in (p, q):
                t = ((r[0] - a[0]) * dx + (r[1] - a[1]) * dy) / (L * L)
                if 0.0 <= t <= 1.0:
                    ts.append(t)
    ts.sort()
    return ts


def _dijkstra(nodes, adj, src, dst, zero=(0.0,)):
    """Cheapest path from node src to node dst, as a list of points, or None.

    Weights are tuples of non-negative numbers, added term by term and
    compared in order: the first term decides, the next only breaks ties.
    """
    n = len(nodes)
    dist = [None] * n
    prev = [-1] * n
    dist[src] = zero
    heap = [(zero, src)]
    while heap:
        d, u = heapq.heappop(heap)
        if d > dist[u]:
            continue
        if u == dst:
            break
        for v, w in adj[u]:
            nd = tuple(x + y for x, y in zip(d, w))
            if dist[v] is None or nd < dist[v]:
                dist[v] = nd
                prev[v] = u
                heapq.heappush(heap, (nd, v))
    if dist[dst] is None:
        return None
    path = []
    u = dst
    while u != -1:
        path.append(nodes[u])
        u = prev[u]
    return path[::-1]


def _mid(a, b):
    return (0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]))


# A fill line is a polyline: two points as fill_cells lays it, more where
# the lines were given (coverage_along). Each helper below gives, for two
# points, exactly what the two-point code it replaced gave, to the bit, so
# the C++ port still matches.

def _line_ends(line):
    return line[0], line[-1]


def _line_mid(line):
    """The point halfway along the line."""
    if len(line) == 2:
        return _mid(line[0], line[1])
    lengths = [_dist(a, b) for a, b in zip(line, line[1:])]
    total = 0.0
    for L in lengths:  # not sum(): from 3.12 it compensates, and the C++ adds plainly
        total += L
    half = 0.5 * total
    for (a, b), L in zip(zip(line, line[1:]), lengths):
        if half <= L and L > 0.0:
            t = half / L
            return (a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]))
        half -= L
    return line[-1]


def _portal_mid(p):
    """A portal's middle: along its `path` where it has one (a portal on a
    given fill line, which may bend), else between its ends."""
    path = getattr(p, "path", None)
    return _mid(p.p0, p.p1) if path is None else _line_mid(path)


def _on_line(p, line, tol):
    if len(line) == 2:
        return _on_segment(p, line[0], line[1], tol)
    return any(_on_segment(p, a, b, tol) for a, b in zip(line, line[1:]))


def _sq(a, b):
    """Squared distance, multiplied out as the C++ does."""
    dx, dy = a[0] - b[0], a[1] - b[1]
    return dx * dx + dy * dy


def _along_to_mid(p, line, tol):
    """The way from p, on line, along it to the line's midpoint: p, the
    line's points between, the midpoint. None if p is not on it."""
    m = _line_mid(line)
    i = next((s for s in range(len(line) - 1) if _on_segment(p, line[s], line[s + 1], tol)), None)
    j = next((s for s in range(len(line) - 1) if _on_segment(m, line[s], line[s + 1], tol)), None)
    if i is None or j is None:
        return None
    if i < j:
        mid = list(line[i + 1:j + 1])
    elif i > j:
        mid = list(reversed(line[j + 1:i + 1]))
    else:
        mid = []
    way = [p]
    for q in mid + [m]:
        if not _same(q, way[-1], tol):
            way.append(q)
    return way if len(way) > 1 else None


def _foot_on_line(p, line, tol):
    """(foot, a, b): the nearest foot of a perpendicular from p onto the
    line, and the segment ab it falls on; None when none falls on it."""
    if len(line) == 2:
        foot = _foot_on_segment(p, line[0], line[1], tol)
        return None if foot is None else (foot, line[0], line[1])
    best = None
    for a, b in zip(line, line[1:]):
        foot = _foot_on_segment(p, a, b, tol)
        if foot is not None and (best is None or _dist(p, foot) < _dist(p, best[0])):
            best = (foot, a, b)
    return best


def _step_targets(e, line, tol):
    """Where a step from e across to line may land: the foot of the
    perpendicular, then the foot moved toward the line's middle by the
    step's own length (a 45 degree step). Empty when e is not over line."""
    found = _foot_on_line(e, line, tol)
    if found is None:
        return []
    foot = found[0]
    gap = _dist(e, foot)
    m = _line_mid(line)
    toward = _dist(foot, m)
    if gap <= tol or toward <= tol:
        return [foot]
    s = min(gap, toward) / toward
    return [foot, (foot[0] + s * (m[0] - foot[0]), foot[1] + s * (m[1] - foot[1]))]


def _foot_on_segment(p, a, b, tol):
    """The foot of the perpendicular from p to segment ab, or None when it
    falls outside the segment."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    L2 = dx * dx + dy * dy
    if L2 == 0.0:
        return None
    t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2
    slack = tol / math.sqrt(L2)
    if t < -slack or t > 1.0 + slack:
        return None
    t = min(max(t, 0.0), 1.0)
    return (a[0] + t * dx, a[1] + t * dy)


def _shown(pieces, hidden):
    """Length of the pieces no cell in hidden covers."""
    s = 0.0
    for length, cells in pieces:
        if cells.isdisjoint(hidden):
            s += length
    return s


# A search compares visible lengths snapped to this grid (2**-30 of a unit):
# two ways that show the same stretch, measured off segments of different
# lengths, differ in the last bits, and that noise used to pick a way four
# times longer. Multiples of it add exactly, so ties stay ties, and the C++
# snaps the same way.
_VIS_GRID = float(2 ** 30)


def _search(adj, src, hidden, targets=(), relaxed=None):
    """Dijkstra from src over links (node, length, pieces, via), cost
    (visible length, length) for the given hidden set; via holds the points
    a contracted link passes through on the way. Stops once every node in
    targets is settled, if any are given. Returns (dist, prev), prev[v]
    being (u, via) for the link that reached v. relaxed, if given, is a
    list the nodes whose links were read are appended to: hidden is read
    only through those links' pieces."""
    n = len(adj)
    dist = [None] * n
    prev = [None] * n
    dist[src] = (0.0, 0.0)
    heap = [(0.0, 0.0, src)]
    left = set(targets)
    while heap:
        vis, length_so_far, u = heapq.heappop(heap)
        if (vis, length_so_far) > dist[u]:
            continue
        if left:
            left.discard(u)
            if not left:
                break
        if relaxed is not None:
            relaxed.append(u)
        for v, length, pieces, via in adj[u]:
            # _shown, inlined: this loop is where a plan spends its time.
            shown = 0.0
            for piece_length, cells in pieces:
                if cells.isdisjoint(hidden):
                    shown += piece_length
            if shown:
                shown = math.floor(shown * _VIS_GRID + 0.5) / _VIS_GRID
            nd = (vis + shown, length_so_far + length)
            if dist[v] is None or nd < dist[v]:
                dist[v] = nd
                prev[v] = (u, via)
                heapq.heappush(heap, (nd[0], nd[1], v))
    return dist, prev


def _merge_pieces(runs):
    """Pieces of consecutive links as one list, neighbours in the same cells
    merged."""
    out = []
    for pieces in runs:
        for length, cells in pieces:
            if out and out[-1][1] == cells:
                out[-1] = (out[-1][0] + length, cells)
            else:
                out.append((length, cells))
    return out


def _walk_back(nodes, prev, dst):
    path = [nodes[dst]]
    u = dst
    while prev[u] is not None:
        u, via = prev[u]
        path.extend(reversed(via))
        path.append(nodes[u])
    return path[::-1]


class _Router(object):
    """The travel graph of one decomposition, built once.

    Two layers. The fill's own: the midpoints of the fill lines and of the
    portals, the fill's steps across portals and the drops across rows.
    Under it, the geometry's (see _base_layer): in every cell, rows or
    not, its nodes linked wherever a straight segment stays in the region
    off the boundary, so every cell can be crossed. Each link
    is kept as its pieces, (length, cells the piece lies in), cut wherever
    it crosses a cell edge; the visible length for any set of unfilled
    cells is then a sum over pieces rather than a geometry query, so the
    one graph serves every step of an order.
    """

    # The base layer's Gabriel test looks only at the nodes in the circle's
    # x-range; False tests every node of the cell (for the guard test).
    _gabriel_box = True

    def __init__(self, dec, fills, tol):
        self.tol = tol
        self.fills = fills
        self.region = [c.outline for c in dec.cells]
        self.nodes, self.adj = [], []
        self.mids = []  # (node, cell, line) for attaching ends
        self._attached = {}
        self._pieces = {}
        self._hops = set()  # segments whose pieces are a hop's single piece
        self._costs = {}
        self._read = {}
        self._gaps = {}
        self._off = {}  # segment -> whether it stays off the boundary
        self._corners = None
        # No travel passes through a corner of the outline: there a thread
        # along the edge shows. A corner may still end a segment (the
        # fallback's nodes are corners, and a fill may end on one).
        self.outline_corners = [v for r in dec.rings for v in r]
        # Sorted by y, so a segment's test meets only the corners in its
        # y-range (bisect), not every corner of the region.
        self._corners_by_y = sorted(self.outline_corners, key=lambda v: v[1])
        self._corner_ys = [v[1] for v in self._corners_by_y]

        # Every geometry query is filtered by bounding boxes first: a curved
        # outline flattens to thousands of edges, and a query that meets
        # them all made one plan take minutes.
        self._boxes = []   # per cell: (xmin, ymin, xmax, ymax)
        self._edges = []   # per cell: [(p, q, xmin, ymin, xmax, ymax)]
        self._bands = []   # per cell: its edges bucketed by y, for _in_ring
        for ring in self.region:
            xs = [v[0] for v in ring]
            ys = [v[1] for v in ring]
            self._boxes.append((min(xs) - tol, min(ys) - tol, max(xs) + tol, max(ys) + tol))
            edges = []
            for i in range(len(ring)):
                p, q = ring[i], ring[(i + 1) % len(ring)]
                edges.append((p, q, min(p[0], q[0]) - tol, min(p[1], q[1]) - tol,
                              max(p[0], q[0]) + tol, max(p[1], q[1]) + tol))
            self._edges.append(edges)
            self._bands.append(_bands(ring))
        self._grids = [_EdgeGrid(edges) for edges in self._edges]

        # A fill line may sit on the region boundary itself (the grid landed
        # on a cell's top or bottom row, and that row is a hole's edge); its
        # midpoint is then on the boundary and is not a place a travel may be.
        ring_edges = [(r[i], r[(i + 1) % len(r)]) for r in dec.rings for i in range(len(r))]
        boxed = [(a, b, min(a[0], b[0]) - tol, min(a[1], b[1]) - tol,
                  max(a[0], b[0]) + tol, max(a[1], b[1]) + tol) for a, b in ring_edges]
        # Bucketed by y as _bands does, each edge in every band its padded
        # box meets: a test looks only at the edges of its band.
        ylo = min(e[3] for e in boxed)
        yhi = max(e[5] for e in boxed)
        count = max(1, int(math.sqrt(len(boxed))))
        band = (yhi - ylo) / count if yhi > ylo else 1.0
        buckets = [[] for _ in range(count)]
        for e in boxed:
            for k in range(min(int((e[3] - ylo) / band), count - 1),
                           min(int((e[5] - ylo) / band), count - 1) + 1):
                buckets[k].append(e)

        def on_boundary(p):
            x, y = p
            if y < ylo or y > yhi:
                return False
            k = min(int((y - ylo) / band), count - 1)
            return any(x0 <= x <= x1 and y0 <= y <= y1 and _on_segment(p, a, b, tol)
                       for a, b, x0, y0, x1, y1 in buckets[k])
        self._on_boundary = on_boundary

        # Midline of each cell: its line midpoints, chained.
        first, last = {}, {}
        chain = {}  # cell -> its midline nodes, bottom line first
        self._anchors = set()  # nodes the contraction must keep
        for c in range(len(dec.cells)):
            prev_node = None
            for k, line in enumerate(fills[c].lines):
                m = _line_mid(line)
                if on_boundary(m):
                    continue
                node = self._add_node(m)
                self.mids.append((node, c, k))
                chain.setdefault(c, []).append(node)
                if prev_node is not None:
                    self._link(prev_node, node)
                else:
                    first[c] = node
                prev_node = node
            if prev_node is not None:
                last[c] = prev_node
                self._anchors.update((first[c], last[c]))

        # Portals join the lower cell's last line to the upper cell's first,
        # through the portal's midpoint. Each cell also keeps its ways out,
        # up and down (the portal's midpoint, and the neighbour's line next
        # to it), so an end on its top or bottom line can leave across the
        # gap to the portal instead of back across the cell.
        # A link into a cell goes to the nearest midline node it can reach:
        # a line lying on the portal may only be reachable through a corner.
        def link_in(node, cell, from_top):
            nodes = chain[cell][::-1] if from_top else chain[cell]
            for target in nodes:
                if self._link(node, target):
                    return target
            return nodes[0]

        self.ways_up, self.ways_down = {}, {}
        portal_node = {}
        for p in dec.portals:
            if p.cell_a in last and p.cell_b in first:
                node = self._add_node(_portal_mid(p))
                self._anchors.add(node)
                portal_node[id(p)] = node
                below = link_in(node, p.cell_a, True)
                above = link_in(node, p.cell_b, False)
                self.ways_up.setdefault(p.cell_a, []).extend([node, above])
                self.ways_down.setdefault(p.cell_b, []).extend([node, below])

        # Across a portal, the zig-zag can simply carry on: from each end
        # of the lower cell's top line straight across to the upper cell's
        # bottom line, and back down from the ends of that one. The step is
        # the fill's own step between rows, so it counts as part of both
        # cells' fill: hidden while either is still to be filled. A walk
        # that ends by a portal then leaves without showing anything; one
        # that ends across the cell from it still shows the way back.
        # Every walk's entry and exit is such an end, so the hops are keyed
        # by the point. Only a short step counts: the end must lie over the
        # other line (else the step is a diagonal across a cell). Straight
        # across first; where that runs through a corner of the outline (an
        # end beside a notch), slanted 45 degrees inward instead.
        self.hops = {}
        for p in dec.portals:
            below, above = p.cell_a, p.cell_b
            if below not in last or above not in first:
                continue
            for ends, line, cell, from_top in ((fills[below].lines[-1], fills[above].lines[0], above, False),
                                               (fills[above].lines[0], fills[below].lines[-1], below, True)):
                for e in _line_ends(ends):
                    for q in _step_targets(e, line, tol):
                        step = self.pieces(e, q)
                        if step is None:
                            continue
                        both = frozenset([below, above]).union(*[cells for _, cells in step])
                        key = (e, q) if e <= q else (q, e)
                        self._pieces[key] = [(sum(length for length, _ in step), both)]
                        self._hops.add(key)
                        node = self._add_node(q)
                        link_in(node, cell, from_top)
                        self.hops.setdefault(e, []).append(node)
                        self._anchors.add(node)
                        break

        # Drops: from every walk end straight across the rows, up and down,
        # onto the first and last line of each other cell the way reaches
        # before it leaves the region or meets a corner of the outline. A
        # walk end lying on such a line is attached to every foot on it, so
        # a travel can cross the rows to the line it starts on and run along
        # that line to the end it wants. Without them the only way onto a
        # line was through its midpoint: an entry at the far end of a long
        # line was reached by running past it to the middle and back, over
        # cells already filled.
        # Every foot lies on the perpendicular from the end, so along one
        # direction each way contains the nearer ones: the first that fails
        # ends that direction.
        self.drops = {}       # walk end -> foot nodes
        self._line_feet = {}  # (cell, line) -> foot nodes on that line
        self._hung = {}       # foot node made here -> the midpoint it hangs from
        feet = {}             # foot point -> node
        mid_of = {(c, k): node for node, c, k in self.mids}
        hop_at = {}           # hop landing point -> its node, the first made
        for n in sorted(n for ns in self.hops.values() for n in ns):
            hop_at.setdefault(self.nodes[n], n)
        end_lines = []        # (cell, line index) of every first and last line
        for c, f in enumerate(fills):
            if f.lines:
                end_lines.append((c, 0))
                if len(f.lines) > 1:
                    end_lines.append((c, len(f.lines) - 1))
        for c, f in enumerate(fills):
            if not f.lines:
                continue
            ends = list(dict.fromkeys(pt for w in f.walks for pt in (w[0], w[-1])))
            for e in ends:
                up, down = [], []
                for c2, k in end_lines:
                    if c2 == c:
                        continue
                    found = _foot_on_line(e, fills[c2].lines[k], tol)
                    if found is None or _dist(e, found[0]) <= tol:
                        continue
                    foot, a, b = found
                    above = (b[0] - a[0]) * (e[1] - a[1]) - (b[1] - a[1]) * (e[0] - a[0]) > 0.0
                    (down if above else up).append((_dist(e, foot), c2, k, foot))
                for side in (down, up):
                    side.sort(key=lambda h: h[0])
                    for _, c2, k, foot in side:
                        if self.pieces(e, foot) is None:
                            break
                        # Only onto a line the midline runs through, and not
                        # onto the boundary: a foot must join the graph.
                        mid = mid_of.get((c2, k))
                        if mid is None or on_boundary(foot):
                            continue
                        node = feet.get(foot)
                        if node is None:
                            node = hop_at.get(foot)
                        if node is None:
                            if self.pieces(foot, self.nodes[mid]) is None:
                                continue
                            node = self._add_node(foot)
                            self._link(node, mid)
                            self._hung[node] = mid
                        feet[foot] = node
                        self.drops.setdefault(e, []).append(node)
                        on_line = self._line_feet.setdefault((c2, k), [])
                        if node not in on_line:
                            on_line.append(node)
        self.joins = self._side_joins(dec, fills)
        # The base layer and the contraction wait for the first route: a
        # plan that routes nothing (one cell, no start) never needs them,
        # and they are most of the build. Built then, they are built the
        # same, in the same order, as here.
        self._pending = (dec, fills, on_boundary, portal_node)

    def _ensure_graph(self):
        """Build the base layer and contract the graph, once, before the
        first route."""
        if self._pending is None:
            return
        dec, fills, on_boundary, portal_node = self._pending
        self._pending = None
        self._base_layer(dec, fills, on_boundary, portal_node)
        self._contract()

    def _side_joins(self, dec, fills):
        """Joins along the boundary between cells, as a fill joins its lines.

        Going round a ring, the ends of the fill lines on it come one after
        another. Where two neighbours belong to different cells and the
        boundary between them lies in those two cells alone, that stretch is
        the join a zig-zag over both cells would make from one line to the
        next. It counts as the fill's own step, as a hop does: hidden while
        either cell is still to be filled. Without it, a travel between two
        such ends took a hidden detour across the rows and along a line
        rather than the shorter way along the boundary, which counted as
        shown over the cell just filled.

        Returns {end: {other end: (length, pieces, via)}}."""
        tol = self.tol
        rings = dec.rings
        # Every ring edge, bucketed by y as on_boundary's are.
        edges = []
        for r, ring in enumerate(rings):
            for i in range(len(ring)):
                a, b = ring[i], ring[(i + 1) % len(ring)]
                edges.append((min(a[1], b[1]) - tol, max(a[1], b[1]) + tol, r, i))
        if not edges:
            return {}
        ylo = min(e[0] for e in edges)
        yhi = max(e[1] for e in edges)
        count = max(1, int(math.sqrt(len(edges))))
        band = (yhi - ylo) / count if yhi > ylo else 1.0
        buckets = [[] for _ in range(count)]
        for e in edges:
            for k in range(min(int((e[0] - ylo) / band), count - 1),
                           min(int((e[1] - ylo) / band), count - 1) + 1):
                buckets[k].append(e)
        # Distance round each ring to each of its vertices.
        starts = []
        for ring in rings:
            acc, run = [], 0.0
            for i in range(len(ring)):
                acc.append(run)
                run += _dist(ring[i], ring[(i + 1) % len(ring)])
            starts.append((acc, run))

        def place(p):
            k = min(max(int((p[1] - ylo) / band), 0), count - 1)
            for y0, y1, r, i in buckets[k]:
                if y0 <= p[1] <= y1:
                    ring = rings[r]
                    a, b = ring[i], ring[(i + 1) % len(ring)]
                    if _on_segment(p, a, b, tol):
                        return r, starts[r][0][i] + _dist(a, p)
            return None

        cells_of = {}  # line end -> the cells whose lines end there
        for c, f in enumerate(fills):
            for line in f.lines:
                for e in _line_ends(line):
                    cells_of.setdefault(e, set()).add(c)
        on_ring = [[] for _ in rings]
        for e in sorted(cells_of):
            at = place(e)
            if at is not None:
                on_ring[at[0]].append((at[1], e))
        joins = {}
        for r, ends in enumerate(on_ring):
            if len(ends) < 2:
                continue
            ends.sort()
            ring = rings[r]
            acc, perimeter = starts[r]
            for (s0, p), (s1, q) in zip(ends, ends[1:] + [(ends[0][0] + perimeter, ends[0][1])]):
                if _same(p, q, tol) or len(cells_of[p]) != 1 or len(cells_of[q]) != 1:
                    continue
                both = frozenset(cells_of[p] | cells_of[q])
                if len(both) != 2:
                    continue
                # The ring's vertices strictly between, in order (acc is sorted;
                # past the perimeter the count starts again from vertex 0).
                n = len(ring)
                i = bisect.bisect_right(acc, s0)
                j = bisect.bisect_left(acc, s1) if s1 <= perimeter else n + bisect.bisect_left(acc, s1 - perimeter)
                way = [p]
                for k in range(i, j):
                    v = ring[k % n]
                    if not _same(v, p, tol) and not _same(v, q, tol):
                        way.append(v)
                way.append(q)
                steps = [self.pieces(a, b) for a, b in zip(way, way[1:])]
                if any(x is None or any(not cells <= both for _, cells in x) for x in steps):
                    continue
                for a, b in zip(way, way[1:]):
                    key = (a, b) if a <= b else (b, a)
                    self._pieces[key] = [(_dist(a, b), both)]
                    self._hops.add(key)
                length = sum(_dist(a, b) for a, b in zip(way, way[1:]))
                joins.setdefault(p, {})[q] = (length, [(length, both)], tuple(way[1:-1]))
                joins.setdefault(q, {})[p] = (length, [(length, both)], tuple(way[-2:0:-1]))
        return joins

    def _base_layer(self, dec, fills, on_boundary, portal_node):
        """The geometry under the fill's own graph. The fill's graph alone
        leaves cells unreachable: a link into a cell is straight, so a cell
        whose one row arches over a hole may take none, and a cell with no
        rows has no nodes at all, so the cells beyond it are cut off.

        Every portal gets a midpoint node here, the ones beside a cell with
        no rows too, and it joins the fill lines as a walk end does: along
        the line it lies on to that line's midpoint, and across the rows to
        the nearest line on each side, then along that one. The lines lie
        in the region however they bend, where a straight link may not.

        Then in every cell, rows or not, its nodes are linked wherever the
        straight segment stays in the region and no piece of it lies on the
        boundary. A cell's nodes are the fill graph's nodes in it (line and
        portal midpoints) and, for each corner of the region where its
        outline turns in, a node halfway across the cell from it, along the
        bisector, as far from both walls as that chord allows, the way a
        line's midpoint is as far as its ends allow: a travel may not touch
        the corner itself. A vertex of a fill line is no node: there are as
        many as the line was flattened into, and a base layer on them took
        minutes on finely flattened lines.

        Linking every pair that sees each other made the graph a hundred
        times larger. A pair is linked only when no third node that both
        see lies in the circle on it as diameter (a Gabriel graph under
        visibility): the way round through that node is then at most
        sqrt(2) times as long, and the shortcut of a laid travel straightens
        it where it can."""
        tol = self.tol
        per_cell = [[] for _ in dec.cells]
        for node, c, _ in self.mids:
            per_cell[c].append(node)
        portal_nodes = []
        portal_pairs = []
        for p in dec.portals:
            n = portal_node.get(id(p))
            if n is None:
                m = _portal_mid(p)
                if on_boundary(m):
                    continue
                n = self._add_node(m)
            per_cell[p.cell_a].append(n)
            per_cell[p.cell_b].append(n)
            portal_nodes.append(n)
            portal_pairs.append((n, p))
        # A point on a fill line joins the line's midpoint along the line,
        # which lies in the region however it bends: a portal's midpoint
        # lies on the row the portal runs along. The points between are
        # plain nodes of two links, which _contract folds into one link, so
        # the graph searched does not grow with how finely lines are
        # flattened.
        # It drops across the rows as a walk end does (see the drops in
        # __init__): straight up and down onto the first and last line of
        # each cell the way reaches before it leaves the region or meets a
        # corner, and from each foot along that line. Across a cell with no
        # rows too, whose walls are other cells' lines.
        mid_of = {(c, k): m for m, c, k in self.mids}
        end_lines = []
        for c, f in enumerate(fills):
            if f.lines:
                end_lines.append((c, 0))
                if len(f.lines) > 1:
                    end_lines.append((c, len(f.lines) - 1))

        def along(n, q, c, k):
            m = mid_of.get((c, k))
            line = fills[c].lines[k]
            if m is None or m == n:
                return
            if len(line) <= 2 or _same(q, self.nodes[m], tol):
                # A portal on a cell of no area lies on that cell's one row:
                # its midpoint is the row's, and the two nodes are one place.
                self._link(n, m)
                return
            way = _along_to_mid(q, line, tol)
            if way is None or len(way) < 2:
                return
            chain = [n] + [self._add_node(v) for v in way[1:-1]] + [m]
            for a, b in zip(chain, chain[1:]):
                self._link(a, b)

        for n, _ in portal_pairs:
            q = self.nodes[n]
            up, down = [], []
            for c2, k in end_lines:
                line = fills[c2].lines[k]
                if _on_line(q, line, tol):
                    along(n, q, c2, k)
                    continue
                found = _foot_on_line(q, line, tol)
                if found is None or _dist(q, found[0]) <= tol:
                    continue
                foot, a, b = found
                above = (b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0]) > 0.0
                (down if above else up).append((_dist(q, foot), c2, k, foot))
            # Only the nearest line on each side: across a cell with no rows
            # that is the wall opposite, and beyond it the graph goes on.
            for side in (down, up):
                side.sort(key=lambda h: h[0])
                for _, c2, k, foot in side:
                    if self.pieces(q, foot) is None:
                        break
                    if (c2, k) not in mid_of or on_boundary(foot):
                        continue
                    f = self._add_node(foot)
                    self._link(n, f)
                    along(f, foot, c2, k)
                    break
        for c, cell in enumerate(dec.cells):
            ring = _strip_closing(list(cell.outline))
            area = polygon_area(ring)
            k = len(ring)
            for i in range(k):
                a, v, b = ring[i - 1], ring[i], ring[(i + 1) % k]
                cr = (v[0] - a[0]) * (b[1] - v[1]) - (v[1] - a[1]) * (b[0] - v[0])
                reflex = cr < -tol if area > 0 else cr > tol
                if not reflex or not on_boundary(v):
                    continue  # a fill line's vertex, or no turn in
                half = self._halfway(c, ring, i, area > 0)
                if half is not None:
                    n = self._add_node(half)
                    per_cell[c].append(n)
        done = set()
        self._cell_nodes = []  # per cell: its nodes, for the ends to join
        self._cell_sees = []  # per cell: (u, w) -> True where u sees w
        for c in range(len(dec.cells)):
            ns = list(dict.fromkeys(per_cell[c]))
            self._cell_nodes.append(ns)
            sees = {}
            self._cell_sees.append(sees)
            for i in range(len(ns)):
                for j in range(i + 1, len(ns)):
                    u, w = ns[i], ns[j]
                    a, b = self.nodes[u], self.nodes[w]
                    if _same(a, b, tol) or not self._sees_in(c, a, b):
                        continue
                    if not self._off_boundary(a, b):
                        continue
                    sees[(u, w)] = sees[(w, u)] = True
            # A third node X blocks uw when |aX|^2 + |bX|^2 < |ab|^2, that is
            # when X lies inside the circle on ab as diameter, so within the
            # circle's x-range: only the nodes there (by x, bisected) are
            # tested. The range is padded far beyond rounding, so no node
            # the test would pass is left out; the test itself is unchanged.
            by_x = sorted(ns, key=lambda x: self.nodes[x][0])
            xs = [self.nodes[x][0] for x in by_x]
            for i in range(len(ns)):
                for j in range(i + 1, len(ns)):
                    u, w = ns[i], ns[j]
                    if (u, w) not in sees:
                        continue
                    key = (u, w) if u < w else (w, u)
                    if key in done:
                        continue
                    a, b = self.nodes[u], self.nodes[w]
                    d2 = _sq(a, b)
                    if self._gabriel_box:
                        mx = 0.5 * (a[0] + b[0])
                        r = 0.5 * math.sqrt(d2) * (1.0 + 1e-6) + 1e-9 * (1.0 + abs(mx))
                        near = by_x[bisect.bisect_left(xs, mx - r):bisect.bisect_right(xs, mx + r)]
                    else:
                        near = ns
                    if any(
                            x != u and x != w
                            and _sq(a, self.nodes[x]) + _sq(b, self.nodes[x]) < d2
                            and (u, x) in sees and (x, w) in sees
                            for x in near):
                        continue
                    done.add(key)
                    self._link(u, w)  # seen, so its pieces exist

    def _halfway(self, c, ring, i, ccw):
        """Halfway from corner i of cell c's outline (ring, counter-clockwise
        if ccw) to the first wall the bisector into the cell meets; None if
        it meets none or the point is not in the cell."""
        k = len(ring)
        a, v, b = ring[i - 1], ring[i], ring[(i + 1) % k]

        def left(p, q):
            dx, dy = q[0] - p[0], q[1] - p[1]
            L = _norm(dx, dy)
            return (-dy / L, dx / L) if ccw else (dy / L, -dx / L)
        n1, n2 = left(a, v), left(v, b)
        dx, dy = n1[0] + n2[0], n1[1] + n2[1]
        L = _norm(dx, dy)
        if L <= 1e-12:
            return None
        dx, dy = dx / L, dy / L
        best = None
        for j in range(k):
            if j == i or (j + 1) % k == i:
                continue
            p, q = ring[j], ring[(j + 1) % k]
            ex, ey = q[0] - p[0], q[1] - p[1]
            den = dx * ey - dy * ex
            if abs(den) < 1e-15:
                continue
            wx, wy = p[0] - v[0], p[1] - v[1]
            t = (wx * ey - wy * ex) / den
            u = (wx * dy - wy * dx) / den
            if t > self.tol and -1e-12 <= u <= 1 + 1e-12 and (best is None or t < best):
                best = t
        if best is None:
            return None
        pt = (v[0] + 0.5 * best * dx, v[1] + 0.5 * best * dy)
        return pt if self._contains(c, pt) else None

    def _off_boundary(self, a, b):
        """ab stays in the region and no piece of it lies on the region
        boundary (it may start or end there). Remembered per segment, either
        way round: an order search asks for the same ends again and again."""
        key = (a, b) if a <= b else (b, a)
        found = self._off.get(key)
        if found is None:
            found = self._off[key] = self._find_off_boundary(*key)
        return found

    def _find_off_boundary(self, p, q):
        spans = self._cut_spans(p, q)
        if spans is None:
            return False
        for t0, t1, _, _ in spans:
            tm = 0.5 * (t0 + t1)
            if self._on_boundary((p[0] + tm * (q[0] - p[0]), p[1] + tm * (q[1] - p[1]))):
                return False
        return True

    def _sees_in(self, c, a, b):
        """ab lies in cell c: it crosses no edge of c and its middle is in c.
        Cheaper than pieces(), which cuts it against every cell near it."""
        tol = self.tol
        bx0, by0 = min(a[0], b[0]) - tol, min(a[1], b[1]) - tol
        bx1, by1 = max(a[0], b[0]) + tol, max(a[1], b[1]) + tol
        for q0, q1, _, _, _, _ in self._grids[c].near(bx0, by0, bx1, by1):
            d1 = (q1[0] - q0[0]) * (a[1] - q0[1]) - (q1[1] - q0[1]) * (a[0] - q0[0])
            d2 = (q1[0] - q0[0]) * (b[1] - q0[1]) - (q1[1] - q0[1]) * (b[0] - q0[0])
            d3 = (b[0] - a[0]) * (q0[1] - a[1]) - (b[1] - a[1]) * (q0[0] - a[0])
            d4 = (b[0] - a[0]) * (q1[1] - a[1]) - (b[1] - a[1]) * (q1[0] - a[0])
            if ((d1 > tol and d2 < -tol) or (d1 < -tol and d2 > tol)) and \
                    ((d3 > tol and d4 < -tol) or (d3 < -tol and d4 > tol)):
                return False
        return self._contains(c, _mid(a, b))

    def _contract(self):
        """Fold each run of plain midline nodes (two links, nothing else
        attached) into one link between the nodes at its ends, carrying the
        run's points as via and its pieces end to end. Searches then run
        over a few nodes per cell instead of one per fill line, and find the
        same costs. An end attached to a folded node unfolds it for that
        search (see route), through self.folded.

        A foot made for the drops hangs from its line's midpoint by its one
        link, so no search passes through it: a path that reaches it can
        only go back. It is left out, and folded like a run's node: a search
        adds it only when an end attaches to it. The graph searched is then
        the one without drops, where a foot in it would make every search
        settle all the feet it reaches."""
        n = len(self.nodes)
        hung = self._hung
        adj = [[] if i in hung else [e for e in a if e[0] not in hung]
               for i, a in enumerate(self.adj)]
        keep = [len(adj[i]) != 2 or i in self._anchors for i in range(n)]
        self.cadj = [[] for _ in range(n)]
        self.folded = {}  # node -> [(end, length, pieces, via)] toward both ends
        for u in range(n):
            if not keep[u]:
                continue
            for v, length, pieces in adj[u]:
                run, lengths, piece_runs = [], [length], [pieces]
                prev, cur = u, v
                while not keep[cur] and cur not in run:
                    run.append(cur)
                    nxt = [e for e in adj[cur] if e[0] != prev]
                    if not nxt:
                        break
                    prev, cur = cur, nxt[0][0]
                    lengths.append(nxt[0][1])
                    piece_runs.append(nxt[0][2])
                if not keep[cur]:
                    continue  # a run with no kept node at its far end
                via = [self.nodes[x] for x in run]
                self.cadj[u].append((cur, sum(lengths), _merge_pieces(piece_runs), via))
                for i, x in enumerate(run):
                    # Toward u: links 0..i, through run[:i] in reverse.
                    self.folded.setdefault(x, []).append(
                        (u, sum(lengths[:i + 1]), _merge_pieces(piece_runs[:i + 1]),
                         [self.nodes[y] for y in reversed(run[:i])]))
        for f, mid in hung.items():
            (m, length, pieces), = self.adj[f]
            self.folded[f] = [(m, length, pieces, [])]

    def _add_node(self, p):
        self.nodes.append(p)
        self.adj.append([])
        return len(self.nodes) - 1

    def _link(self, i, j):
        a, b = self.nodes[i], self.nodes[j]
        pieces = self.pieces(a, b)
        if pieces is None:
            return False
        length = _dist(a, b)
        self.adj[i].append((j, length, pieces))
        self.adj[j].append((i, length, pieces))
        return True

    def pieces(self, a, b):
        """Segment ab as (length, cells) pieces, or None if it leaves the
        region. A piece on a shared edge lies in both cells. Remembered per
        segment, either way round."""
        key = (a, b) if a <= b else (b, a)
        if key not in self._pieces:
            self._pieces[key] = self._cut_into_pieces(*key)
        return self._pieces[key]

    def _cells_at(self, p):
        """Cells whose closed outline holds p."""
        x, y = p
        out = []
        for c, (x0, y0, x1, y1) in enumerate(self._boxes):
            if x0 <= x <= x1 and y0 <= y <= y1 and self._contains(c, p):
                out.append(c)
        return out

    def _contains(self, c, p):
        if _in_banded_ring(p, self._bands[c]):
            return True
        x, y = p
        return any(_on_segment(p, e[0], e[1], self.tol) for e in self._grids[c].near(x, y, x, y))

    def _cut_into_pieces(self, a, b):
        spans = self._cut_spans(a, b)
        if spans is None:
            return None
        return [(piece, cells) for _, _, piece, cells in spans]

    def _cut_spans(self, a, b):
        """_cut_into_pieces with where each piece lies: (t0, t1, length,
        cells), t along ab."""
        tol = self.tol
        if not self._cells_at(a) or not self._cells_at(b):
            return None
        bx0, by0 = min(a[0], b[0]) - tol, min(a[1], b[1]) - tol
        bx1, by1 = max(a[0], b[0]) + tol, max(a[1], b[1]) + tol
        lo = bisect.bisect_left(self._corner_ys, by0)
        hi = bisect.bisect_right(self._corner_ys, by1)
        for v in self._corners_by_y[lo:hi]:
            if (bx0 <= v[0] <= bx1 and by0 <= v[1] <= by1 and not _same(v, a, tol)
                    and not _same(v, b, tol) and _on_segment(v, a, b, tol)):
                return None
        dx, dy = b[0] - a[0], b[1] - a[1]
        L = _norm(dx, dy)
        if L <= tol:
            return []
        near = []
        for c, (x0, y0, x1, y1) in enumerate(self._boxes):
            if x0 <= bx1 and bx0 <= x1 and y0 <= by1 and by0 <= y1:
                # In no particular order: _cut_params sorts what it finds.
                near.extend((e[0], e[1]) for e in self._grids[c].near(bx0, by0, bx1, by1))
        ts = _cut_params(a, b, near, tol)
        out = []
        for t0, t1 in zip(ts, ts[1:]):
            piece = (t1 - t0) * L
            if piece <= tol:
                continue
            tm = 0.5 * (t0 + t1)
            cells = frozenset(self._cells_at((a[0] + tm * dx, a[1] + tm * dy)))
            if not cells:
                return None
            out.append((t0, t1, piece, cells))
        return out

    def visible(self, path, hidden):
        return sum(_shown(self.pieces(a, b), hidden) for a, b in zip(path, path[1:]))

    def visible_parts(self, path, hidden):
        """The stretches of path that visible counts, as polylines: each
        piece outside the hidden cells, and a hop whole when it shows.
        Stretches that meet are joined."""
        tol = self.tol
        parts = []
        last = None
        for a, b in zip(path, path[1:]):
            key = (a, b) if a <= b else (b, a)
            if self.pieces(a, b) is None:
                continue
            if key in self._hops:
                cells = self._pieces[key][0][1]
                spans = [] if not cells.isdisjoint(hidden) else [(0.0, 1.0)]
            else:
                spans = [(t0, t1) for t0, t1, _, cells in self._cut_spans(*key)
                         if cells.isdisjoint(hidden)]
                if key != (a, b):
                    spans = [(1.0 - t1, 1.0 - t0) for t0, t1 in reversed(spans)]
            dx, dy = b[0] - a[0], b[1] - a[1]
            for t0, t1 in spans:
                p0 = a if t0 == 0.0 else (a[0] + t0 * dx, a[1] + t0 * dy)
                p1 = b if t1 == 1.0 else (a[0] + t1 * dx, a[1] + t1 * dy)
                if last is not None and _same(last[-1], p0, tol):
                    last.append(p1)
                else:
                    last = [p0, p1]
                    parts.append(last)
        return parts

    def _attach(self, p):
        """Links from p into the midline: to the midpoint of the line p lies
        on (a fill's entry and exit do), and, when that is the cell's top
        or bottom line, straight to the cell's ways out on that side: a fill
        that ends next to a portal leaves through it rather than back across
        its own fresh rows. And into the base layer (see above). Else to the
        nearest midpoint in sight. Remembered per point: an order asks for the same walk ends again
        and again."""
        if p not in self._attached:
            self._attached[p] = self._find_attachments(p)
        return self._attached[p]

    def _find_attachments(self, p):
        self._ensure_graph()
        targets = list(self.hops.get(p, []))
        targets.extend(self.drops.get(p, []))
        for c, f in enumerate(self.fills):
            for k, line in enumerate(f.lines):
                if not _on_line(p, line, self.tol):
                    continue
                if k == len(f.lines) - 1:
                    targets.extend(self.ways_up.get(c, []))
                if k == 0:
                    targets.extend(self.ways_down.get(c, []))
                targets.extend(self._line_feet.get((c, k), []))
        for node, c, k in self.mids:
            if _on_line(p, self.fills[c].lines[k], self.tol):
                targets.append(node)
        # The end also joins the base layer, as one more node of its cells,
        # by the same rule: to the nodes it sees off the boundary, except a
        # node X when another node W that it sees, and that sees X, lies in
        # the circle on pX as diameter.
        base = []
        for c in self._cells_at(p):
            seen = [node for node in self._cell_nodes[c]
                    if not _same(p, self.nodes[node], self.tol) and self._off_boundary(p, self.nodes[node])]
            sees = self._cell_sees[c]
            for x in seen:
                q = self.nodes[x]
                d2 = _sq(p, q)
                if any(
                        w != x and (w, x) in sees
                        and _sq(p, self.nodes[w]) + _sq(q, self.nodes[w]) < d2
                        for w in seen):
                    continue
                base.append(x)
        targets.extend(base)
        out = []
        for node in dict.fromkeys(targets):
            pieces = self.pieces(p, self.nodes[node])
            if pieces is not None:
                out.append((node, _dist(p, self.nodes[node]), pieces, ()))
        # And along its own line to the line's midpoint: the line lies in the
        # region however it bends, where the straight way to its midpoint
        # may not. The line's points ride on the link as via, so the graph
        # does not grow with how finely the line was flattened.
        for node, c, k in self.mids:
            line = self.fills[c].lines[k]
            if len(line) > 2 and _on_line(p, line, self.tol):
                way = _along_to_mid(p, line, self.tol)
                if way is None:
                    continue
                pieces = [self.pieces(a, b) for a, b in zip(way, way[1:])]
                if any(x is None for x in pieces):
                    continue
                out.append((node, sum(_dist(a, b) for a, b in zip(way, way[1:])),
                            _merge_pieces(pieces), tuple(way[1:-1])))
        if out:
            return out
        for node, _, _ in sorted(self.mids, key=lambda m: _dist(p, self.nodes[m[0]])):
            pieces = self.pieces(p, self.nodes[node])
            if pieces is not None:
                return [(node, _dist(p, self.nodes[node]), pieces, ())]
        return out

    def route(self, start, goals, hidden, paths=True, read=None):
        """The cheapest travel from start to each goal, as (cost, path),
        cost (visible length, length); path None only when the goal is in
        another piece of the region, or when paths is False. read, if
        given, is a set the cells whose hidden state the answer depends on
        are added to.

        The path is the one laid: the graph's cheapest, then shortcut, and
        the cost is that path's. An order search compares travels by what
        will be laid, not by the graph's route before the shortcut, which
        could be twice as long. Start and goal are joined straight too,
        when no piece of that runs along the boundary, which is the one
        place a travel must not be, with one exception: a join along the
        boundary between two cells' neighbouring line ends (see
        _side_joins) is the fill's own step, and goes first."""
        self._ensure_graph()
        n0 = len(self.nodes)
        nodes = self.nodes + [start] + list(goals)
        adj = [list(a) for a in self.cadj] + [[] for _ in range(1 + len(goals))]
        unfolded = set()

        def unfold(x):
            if x in self.folded and x not in unfolded:
                unfolded.add(x)
                for end, length, pieces, via in self.folded[x]:
                    adj[x].append((end, length, pieces, via))
                    adj[end].append((x, length, pieces, via[::-1]))
                if x in self._hung:
                    unfold(self._hung[x])  # the midpoint it hangs from, if folded

        for node, length, pieces, via in self._attach(start):
            unfold(node)
            adj[n0].append((node, length, pieces, via))
            adj[node].append((n0, length, pieces, via[::-1]))
        for g, goal in enumerate(goals):
            for node, length, pieces, via in self._attach(goal):
                unfold(node)
                adj[node].append((n0 + 1 + g, length, pieces, via[::-1]))  # into the goal only
            if not _same(start, goal, self.tol) and self._off_boundary(start, goal):
                adj[n0].append((n0 + 1 + g, _dist(start, goal), self.pieces(start, goal), ()))
        relaxed = [] if read is not None else None
        dist, prev = _search(adj, n0, hidden, range(n0 + 1, n0 + 1 + len(goals)), relaxed)
        if read is not None:
            for u in relaxed:
                for _, _, pieces, _ in adj[u]:
                    for _, cells in pieces:
                        read.update(cells)

        out = []
        for g, goal in enumerate(goals):
            if _same(start, goal, self.tol):
                out.append(((0.0, 0.0), [start, goal]))
                continue
            join = self.joins.get(start, {}).get(goal)
            if join is not None:
                # A join along the boundary goes first: it is the fill's own
                # step, laid as is, even where a hidden way is a little shorter.
                if read is not None:
                    read.update(join[1][0][1])
                path = [start] + list(join[2]) + [goal]
                out.append(((self.visible(path, hidden), join[0]), path if paths else None))
                continue
            if dist[n0 + 1 + g] is not None:
                path = _walk_back(nodes, prev, n0 + 1 + g)
            else:
                if read is not None:
                    read.update(range(len(self.fills)))  # the fallback reads it all
                cost, path = self._corner_route(start, goal, hidden)
                if path is None:
                    out.append((None, None))
                    continue
            path = self.shortcut(path, hidden, read)
            cost = (self.visible(path, hidden),
                    sum(_dist(a, b) for a, b in zip(path, path[1:])))
            out.append((cost, path if paths else None))
        return out

    def floors(self, start, goals, everything):
        """For each goal, a length no travel from start to it is shorter
        than, whatever is filled: the straight distance. A laid travel is
        the shortcut of a route, and a shortcut can be shorter for another
        filled set than for every cell to come, so the graph's route with
        nothing filled is no floor here."""
        return tuple(_dist(start, g) for g in goals)

    def costs(self, start, goals, hidden):
        """route's costs alone (None for an unreachable goal), remembered.

        An order search asks for the same exit and entries many times over,
        with filled sets that differ only in cells far away: moving one cell
        shifts every cell between its old and new place, and each travel in
        that stretch is asked again with that one cell changed. A search
        reads the filled set only through the pieces of the links it
        relaxes, so its answer holds for any filled set that agrees on
        those cells: the same steps run in the same order. Each answer is
        kept with the cells it read and their hidden state then."""
        key = (start, goals, hidden)
        found = self._costs.get(key)
        if found is not None:
            return found
        seen = self._read.setdefault((start, goals), [])
        for read, state, costs in seen:
            if hidden & read == state:
                self._costs[key] = costs
                return costs
        read = set()
        costs = [cost for cost, _ in self.route(start, list(goals), hidden, paths=False, read=read)]
        read = frozenset(read)
        seen.append((read, hidden & read, costs))
        self._costs[key] = costs
        return costs

    def _corner_route(self, start, goal, hidden):
        """The fallback, for ends the midline does not join (cells meeting
        only at a point have no portal): the same cost over the cells'
        corners, which passes wherever the region does. It hugs the
        boundary, which is why it is the fallback and not the rule."""
        tol = self.tol
        if self._corners is None:
            verts = []
            for ring in self.region:
                for v in ring:
                    if not any(_same(v, w, tol) for w in verts):
                        verts.append(v)
            adj = [[] for _ in verts]
            for i in range(len(verts)):
                for j in range(i + 1, len(verts)):
                    pieces = self.pieces(verts[i], verts[j])
                    if pieces is not None:
                        length = _dist(verts[i], verts[j])
                        adj[i].append((j, length, pieces, ()))
                        adj[j].append((i, length, pieces, ()))
            self._corners = (verts, adj)
        verts, base = self._corners
        nodes = verts + [start, goal]
        adj = [list(a) for a in base] + [[], []]
        s, g = len(verts), len(verts) + 1
        for end in (s, g):
            for i, v in enumerate(verts):
                pieces = self.pieces(nodes[end], v)
                if pieces is not None:
                    length = _dist(nodes[end], v)
                    adj[end].append((i, length, pieces, ()))
                    adj[i].append((end, length, pieces, ()))
        pieces = self.pieces(start, goal)
        if pieces is not None:
            adj[s].append((g, _dist(start, goal), pieces, ()))
        dist, prev = _search(adj, s, hidden)
        if dist[g] is None:
            return None, None
        return dist[g], _walk_back(nodes, prev, g)

    def shortcut(self, path, hidden, read=None):
        """Cut the doubling back that routing through midpoints leaves.

        Going to a line's midpoint and coming back is pointless when a later
        point of the path is nearer than the next one: from each point, jump
        to the farthest later point that is nearer than the next hop, when
        the jump stays in the region and shows no more than the stretch it
        replaces. The bound keeps the jumps local, so the path does not grow
        a long run along the boundary. read, if given, gets the cells of
        every piece it weighs: its answer depends on their hidden state.
        """
        def seen(pieces):
            if read is not None and pieces:
                for _, cells in pieces:
                    read.update(cells)
            return pieces
        shown = [0.0]
        for a, b in zip(path, path[1:]):
            shown.append(shown[-1] + _shown(seen(self.pieces(a, b)), hidden))
        out = [path[0]]
        i = 0
        while i < len(path) - 1:
            nxt = i + 1
            hop = _dist(path[i], path[nxt])
            for j in range(len(path) - 1, i + 1, -1):
                if _dist(path[i], path[j]) >= hop:
                    continue
                pieces = seen(self.pieces(path[i], path[j]))
                if pieces is not None and _shown(pieces, hidden) <= shown[j] - shown[i] + self.tol:
                    nxt = j
                    break
            # A portal's midpoint can coincide with a line's on it. The goal
            # replaces a point it coincides with rather than follow it.
            if not _same(path[nxt], out[-1], self.tol):
                out.append(path[nxt])
            elif nxt == len(path) - 1:
                if len(out) > 1:
                    out[-1] = path[nxt]
                else:
                    out.append(path[nxt])
            i = nxt
        return out


def travel(dec, fills, unfilled, start, goal, tol=DEFAULT_TOL):
    """A path from start to goal down the middle of the cells, hidden under
    later filling wherever it can be. Never None on a connected region:
    a trim is not an option, so a travel that cannot be hidden is shown,
    as little of it as possible.

    The path runs through the midpoints of the fill lines: line to line
    within a cell, and from a cell's last line through the midpoint of a
    portal into the neighbour's first line. Every cell takes part. A link's
    cost is (visible length, length), compared in that order: visible is
    the part outside the unfilled cells, which no later filling covers.
    So the path keeps to unfilled cells whenever they join start to goal
    (visible length 0), and otherwise crosses filled ones by the least
    visible length the midline allows. It keeps to the middle of the
    fabric by construction: the fill lines say where the middle is.

    start and goal are joined to the midpoint of the fill line they lie on
    (a fill's entry and exit do), or else to the nearest line midpoint in
    sight. Every link is checked to lie inside the region, so a cell whose
    sides bend sharply between two lines cannot let the path out.

    When the midline does not join the two ends (cells that meet only at a
    point, which is not a portal), the path falls back to the corners of
    the cells, at the same cost. Raises ValueError only when start and goal
    lie in separate pieces of the region, where any travel leaves it.
    Returns the polyline, start first, goal last; visible_length() says how
    much of it shows.
    """
    if tol < 0.0:
        raise ValueError("tol cannot be negative")
    if _same(start, goal, tol):
        return [start, goal]
    router = _Router(dec, fills, tol)
    hidden = frozenset(unfilled)
    _, path = router.route(start, [goal], hidden)[0]
    if path is None:
        raise ValueError("start and goal lie in separate pieces of the region")
    return path


def visible_length(path, dec, fills, unfilled, tol=DEFAULT_TOL):
    """How much of a travel no later filling covers: its length outside
    the unfilled cells, except a straight step across a portal between
    two cells' rows, which is the fill's own step and hidden while either
    cell is unfilled. The same rule travel and plan minimise. Raises
    ValueError if the path leaves the region."""
    router = _Router(dec, fills, tol)
    hidden = frozenset(unfilled)
    total = 0.0
    for a, b in zip(path, path[1:]):
        pieces = router.pieces(a, b)
        if pieces is None:
            raise ValueError("the path leaves the region")
        total += _shown(pieces, hidden)
    return total


def shortest_travel(dec, unfilled, start, goal, tol=DEFAULT_TOL):
    """The shortest path from start to goal inside the unfilled cells,
    regardless of where in the fabric it runs: the lower bound a travel's
    length is compared against, or None when they do not join the two.

    Exact: the shortest path in a polygon bends only at reflex vertices, so
    the visibility graph over the cell vertices, with start and goal added,
    contains it, and Dijkstra finds it. It hugs corners, which is why it is
    not the travel itself.
    """
    if tol < 0.0:
        raise ValueError("tol cannot be negative")
    rings = [dec.cells[i].outline for i in unfilled]
    if not rings:
        return None
    if _same(start, goal, tol):
        return [start]

    nodes = [start, goal]
    for ring in rings:
        for v in ring:
            if not any(_same(v, n, tol) for n in nodes):
                nodes.append(v)

    n = len(nodes)
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if _segment_inside_union(nodes[i], nodes[j], rings, tol):
                w = (_dist(nodes[i], nodes[j]),)
                adj[i].append((j, w))
                adj[j].append((i, w))
    return _dijkstra(nodes, adj, 0, 1)


# --- the order ---------------------------------------------------------------

FILL, TRAVEL = 0, 1

# Default restarts of the order search from a shaken copy of its best
# order. 0 keeps a 23-cell region near half a minute in Python; 20 reached
# the subset-DP optimum on every shape measured (5 to 11 cells), 5 left one
# 23% above it, each restart costing about one more search.
KICKS = 0


class Piece(object):
    """One stretch of the path: a cell's fill, or a travel.

    kind       FILL or TRAVEL
    points     the polyline; it starts where the previous piece ended
    cell       the cell filled (FILL), or None
    direction  the walk the cell is filled in (FILL), or None
    visible    length of the travel no filling covers (TRAVEL), else 0
    visible_parts  the stretches of the travel no filling covers, as
               polylines in path order (TRAVEL), else []: what visible
               measures
    """

    __slots__ = ("kind", "points", "cell", "direction", "visible", "visible_parts")

    def __init__(self, kind, points, cell=None, direction=None, visible=0.0, visible_parts=None):
        self.kind = kind
        self.points = points
        self.cell = cell
        self.direction = direction
        self.visible = visible
        self.visible_parts = visible_parts if visible_parts is not None else []

    @property
    def length(self):
        return sum(_dist(a, b) for a, b in zip(self.points, self.points[1:]))


class Plan(object):
    """The whole path: fills and travels in order, each piece
    starting where the last one ended.

    order  [(cell, direction)] in the order filled
    pieces [Piece], fills and travels alternating where a travel is needed
    parts  {index: (cell, first line, line count)}: where plan_outside
           filled a cell in two parts, the index each part has in order
           and pieces in place of the cell's own; empty otherwise
    """

    __slots__ = ("order", "pieces", "parts")

    def __init__(self, order, pieces, parts=None):
        self.order = order
        self.pieces = pieces
        self.parts = parts if parts is not None else {}

    @property
    def path(self):
        """Every piece joined into one polyline, no point repeated at a join."""
        out = []
        for piece in self.pieces:
            pts = piece.points
            if out and pts and _same(pts[0], out[-1], DEFAULT_TOL):
                pts = pts[1:]
            out.extend(pts)
        return out

    @property
    def visible_length(self):
        return sum(p.visible for p in self.pieces if p.kind == TRAVEL)

    @property
    def visible_parts(self):
        """Every travel's visible stretches, in path order."""
        return [part for p in self.pieces if p.kind == TRAVEL for part in p.visible_parts]

    @property
    def travel_length(self):
        return sum(p.length for p in self.pieces if p.kind == TRAVEL)

    @property
    def fill_length(self):
        return sum(p.length for p in self.pieces if p.kind == FILL)

    @property
    def cost(self):
        """What an order is judged by: visible length first, then travel."""
        return (self.visible_length, self.travel_length)


class Coverage(object):
    """A plan with the line grid it was laid on: what resample_on_lattice
    needs besides its own steps. The Grasshopper Plan Coverage hands one
    to Resample On Lattice, so the resample cannot be given another
    spacing or angle than the fills were laid with.

    plan     a Plan, in the working plane's coordinates
    spacing, angle, phase  the line grid, as fill_cells and decompose took it
    plane    the caller's working plane, carried along untouched
    """

    __slots__ = ("plan", "spacing", "angle", "phase", "plane")

    def __init__(self, plan, spacing, angle, phase, plane=None):
        self.plan = plan
        self.spacing = spacing
        self.angle = angle
        self.phase = phase
        self.plane = plane

    @property
    def runs(self):
        """The pieces as resample_on_lattice takes them: (points, free),
        free for a travel."""
        return [(p.points, p.kind == TRAVEL) for p in self.plan.pieces]


def plan(dec, fills, start=None, kicks=KICKS, tol=DEFAULT_TOL):
    """Order the cells and pick each one's walk, joining them with travels
    into one path. No trims: every travel exists, and the order is
    chosen to show as little of them as possible, then to travel least.

    A travel is hidden only by the cells not filled yet: over the cell
    just finished it shows like over any other, so a walk has to end next
    to the way on, not across the cell from it.

    Three steps. A greedy seed: from where the needle is, the cheapest next
    (cell, walk) by the travel to its entry. Then, for any order of cells,
    the best walk for every cell is exact: the filled set at each step
    depends on the order alone, so the walks are a shortest path through
    four states per cell. A local search rearranges the order (a run of
    up to three cells moved, as it was or reversed; two cells swapped; a
    stretch reversed), keeping a change whenever that exact cost
    improves, until a whole round of them finds none; then, `kicks`
    times, it shakes the best order and searches again from there. Costs
    are (visible length, travel length), compared in order. The seed only
    has to be somewhere to start from: the search moves any cell to the
    front.

    start: where the needle starts, or None to let the plan choose.
    kicks: restarts of the search. Each costs about one more search; more
        finds shorter travel on larger regions, 0 stops at the first
        local optimum. Seeded, so the same input gives the same plan.
    Cells too thin to hold a fill line are left out. Returns a Plan.
    """
    if kicks < 0:
        raise ValueError("kicks cannot be negative")
    if tol < 0.0:
        raise ValueError("tol cannot be negative")
    if len(fills) != len(dec.cells):
        raise ValueError("fills must be one per cell of dec")
    todo = [c for c in range(len(dec.cells)) if fills[c].lines]
    if not todo:
        return Plan([], [])
    if not _one_piece(dec, todo, tol):
        raise ValueError("the cells left lie in another piece of the region")
    router = _Router(dec, fills, tol)
    first = None if start is not None else (todo[0], FORWARD)
    seed = _greedy(router, fills, todo, start, first)
    cells = [c for c, _ in seed.order]
    cells, _, walks = _improve(router, fills, cells, start, tol, kicks)
    return _assemble(router, fills, cells, walks, start)


def _one_piece(dec, todo, tol):
    """Whether the cells in todo lie in one piece of the region: joined
    through cells sharing a portal, or touching at a point, as at a pinch,
    where the corner fallback passes. Checked before planning because the
    planner finds out only by searching: every travel to the other piece
    fails over to the corner search, which then covers the whole region,
    and a region of two large pieces ran for minutes before the greedy
    seed ran out of cells it could reach."""
    n = len(dec.cells)
    root = list(range(n))

    def find(c):
        while root[c] != c:
            root[c] = root[root[c]]
            c = root[c]
        return c

    for p in dec.portals:
        root[find(p.cell_a)] = find(p.cell_b)
    boxes = []
    for cell in dec.cells:
        xs = [v[0] for v in cell.outline]
        ys = [v[1] for v in cell.outline]
        boxes.append((min(xs) - tol, min(ys) - tol, max(xs) + tol, max(ys) + tol))

    def touch(a, b):
        for u, w in ((a, b), (b, a)):
            ring = dec.cells[w].outline
            for v in dec.cells[u].outline:
                for k in range(len(ring)):
                    if _on_segment(v, ring[k], ring[(k + 1) % len(ring)], tol):
                        return True
        return False

    for a in range(n):
        for b in range(a + 1, n):
            if find(a) == find(b):
                continue
            ba, bb = boxes[a], boxes[b]
            if ba[0] > bb[2] or bb[0] > ba[2] or ba[1] > bb[3] or bb[1] > ba[3]:
                continue
            if touch(a, b):
                root[find(a)] = find(b)
    return len({find(c) for c in todo}) == 1


def _greedy(router, fills, todo, start, first):
    order, pieces = [], []
    remaining = set(todo)
    pos = start

    def take(c, d):
        walk = fills[c].walks[d]
        order.append((c, d))
        pieces.append(Piece(FILL, list(walk), cell=c, direction=d))
        remaining.discard(c)
        return walk[-1]

    if first is not None:
        pos = take(*first)

    while remaining:
        hidden = frozenset(remaining)
        cands = [(c, d) for c in sorted(remaining) for d in range(4)]
        routes = router.route(pos, [fills[c].walks[d][0] for c, d in cands], hidden)
        reachable = [(cost, k) for k, (cost, path) in enumerate(routes) if path is not None]
        if not reachable:
            raise ValueError("the cells left lie in another piece of the region")
        _, k = min(reachable)
        c, d = cands[k]
        path = routes[k][1]
        if not _same(path[0], path[-1], router.tol):
            pieces.append(Piece(TRAVEL, path, visible=router.visible(path, hidden)))
        pos = take(c, d)
    return Plan(order, pieces)


def _entries(fills, c):
    return tuple(fills[c].walks[d][0] for d in range(4))


def _forward(router, fills, cells, start, table=None, lo=0):
    """The forward pass behind the best walks of a fixed order.

    Exact: with the order fixed, the cells still to come at each travel
    are fixed too, so a travel's cost depends only on the walk it leaves
    and the walk it enters, and a shortest path through four states per
    cell (one per walk) finds the best walks. table[k] is (cost, came_from)
    for cells[k]: the cheapest cost of reaching each of its walks, None
    where none can be reached, and the walk of cells[k - 1] it came from.

    Rows before lo are taken from table: an order changed only from
    position lo on has the same cells there and the same cells still to
    come after each, so those rows are the same.
    """
    out = list(table[:lo]) if table else []
    for k in range(len(out), len(cells)):
        out.append(_row(router, fills, cells, start, k, out[k - 1][0] if k else None))
    return out


def _row(router, fills, cells, start, k, prev, cut=None):
    """Row k of the forward table, from row k - 1's costs (prev).

    cut, if given, is (best, tol, rest): rest[dp] a floor on everything
    after leaving cells[k - 1] walked dp, in both terms, None if nothing
    can follow. A walk of cells[k - 1] whose cost plus its rest is no
    better than best is not travelled from, since nothing through it can
    beat best; the row is then exact for every order that does, which is
    all _spliced_cost needs."""
    if k == 0:
        if start is None:
            return [(0.0, 0.0)] * 4, None
        return router.costs(start, _entries(fills, cells[0]), frozenset(cells)), None
    hidden = frozenset(cells[k:])
    entries = _entries(fills, cells[k])
    cost, came_from = [None] * 4, [0] * 4
    for dp in range(4):
        if prev[dp] is None:
            continue
        if cut is not None:
            best, tol, rest = cut
            if rest[dp] is None or not _better(
                    (prev[dp][0] + rest[dp][0], prev[dp][1] + rest[dp][1]), best, tol):
                continue
        step = router.costs(fills[cells[k - 1]].walks[dp][-1], entries, hidden)
        for d in range(4):
            if step[d] is None:
                continue
            total = (prev[dp][0] + step[d][0], prev[dp][1] + step[d][1])
            if cost[d] is None or total < cost[d]:
                cost[d], came_from[d] = total, dp
    return cost, came_from


def _backward(router, fills, cells):
    """back[k][d]: the cheapest cost from the end of cells[k] walked d to
    the end of the order, each later cell in its best walk; None where the
    rest cannot be reached."""
    n = len(cells)
    back = [None] * n
    back[n - 1] = [(0.0, 0.0)] * 4
    for k in range(n - 2, -1, -1):
        hidden = frozenset(cells[k + 1:])
        entries = _entries(fills, cells[k + 1])
        row = []
        for d in range(4):
            step = router.costs(fills[cells[k]].walks[d][-1], entries, hidden)
            best = None
            for dn in range(4):
                if step[dn] is None or back[k + 1][dn] is None:
                    continue
                total = (step[dn][0] + back[k + 1][dn][0], step[dn][1] + back[k + 1][dn][1])
                if best is None or total < best:
                    best = total
            row.append(best)
        back[k] = row
    return back


def _lowest(costs):
    found = [c for c in costs if c is not None]
    return min(found) if found else None


def _floor(costs):
    """(least visible, least length) over costs, each taken on its own: a
    bound under every one of them in both terms, which the lexicographic
    least is not. None if there are none."""
    found = [c for c in costs if c is not None]
    if not found:
        return None
    return (min(c[0] for c in found), min(c[1] for c in found))


def _gaps(router, fills, a, b):
    """gaps[d][e]: no travel from the end of cell a walked d to the start
    of cell b walked e is shorter than this, whatever is filled. Each
    router says what holds for its travels (see floors)."""
    key = (a, b)
    found = router._gaps.get(key)
    if found is None:
        everything = frozenset(range(len(fills)))
        entries = _entries(fills, b)
        found = tuple(router.floors(fills[a].walks[d][-1], entries, everything) for d in range(4))
        router._gaps[key] = found
    return found


def _ahead(router, fills, cand, back, first, last, hi):
    """ahead[k][d] for k in first..last: a floor, in both terms, on the
    cost from the end of cand[k] walked d to the end of the order; None if
    nothing can follow. Past hi it is back[hi + 1]; before, each travel
    is floored by _gaps, and each cell is left by the walk it was entered
    by. That last part is what a floor per pair of cells misses: taking
    each pair's least gap on its own lets a cell be entered and left at
    the same end, as if crossing it were free."""
    n = len(cand)
    ahead = {last: list(back[hi + 1]) if hi + 1 < n else [(0.0, 0.0)] * 4}
    for k in range(last - 1, first - 1, -1):
        gaps, nxt = _gaps(router, fills, cand[k], cand[k + 1]), ahead[k + 1]
        row = []
        for d in range(4):
            found = [(nxt[e][0], gaps[d][e] + nxt[e][1]) for e in range(4) if nxt[e] is not None]
            row.append((min(f[0] for f in found), min(f[1] for f in found)) if found else None)
        ahead[k] = row
    return ahead


def _through(costs, ahead):
    """A floor, in both terms, on finishing the order from a row's costs:
    each walk's cost plus what lies ahead of it. None if no walk does."""
    found = [(c[0] + a[0], c[1] + a[1]) for c, a in zip(costs, ahead)
             if c is not None and a is not None]
    if not found:
        return None
    return (min(f[0] for f in found), min(f[1] for f in found))


def _spliced_cost(router, fills, cells, cand, start, table, back, lo, best, tol):
    """The cost of cand, an order equal to cells (whose forward table and
    back are given) before lo and after its last changed position hi.
    After hi the cells, and the cells still to come at each, are the
    current order's, so the cost from there on is back[hi + 1]: only rows
    lo to hi + 1 are computed.

    Gives up, returning None, once cand provably cannot beat best: each
    walk's cost so far plus _ahead's floor for it, the least over walks,
    is already no better. No travel is shorter than its _gaps and no part
    of it shows less than nothing, so this bound is under the true cost in
    both terms. The bound is tried before any row is computed, which is
    what saves the most."""
    n = len(cand)
    hi = n - 1
    while hi >= lo and cand[hi] == cells[hi]:
        hi -= 1
    if hi < lo:
        return None  # the same order
    last = min(hi + 1, n - 1)
    if hi + 1 < n and all(b is None for b in back[hi + 1]):
        return None
    ahead = None
    if best is not None:
        # Before any row: the row before lo, plus everything from there.
        ahead = _ahead(router, fills, cand, back, max(lo - 1, 0), last, hi)
        if lo == 0:
            if start is None:
                head = [(0.0, 0.0)] * 4
            else:
                head = [(0.0, _dist(start, q)) for q in _entries(fills, cand[0])]
            bound = _through(head, ahead[0])
        else:
            bound = _through(table[lo - 1][0], ahead[lo - 1])
        if bound is None or not _better(bound, best, tol):
            return None
    prev = table[lo - 1][0] if lo else None
    for k in range(lo, last + 1):
        cut = None
        if best is not None and k >= 1:
            cut = (best, tol, ahead[k - 1])
        row, _ = _row(router, fills, cand, start, k, prev, cut)
        if _floor(row) is None:
            return None
        if best is not None and k < last:
            bound = _through(row, ahead[k])
            if bound is None or not _better(bound, best, tol):
                return None
        prev = row
    if hi + 1 >= n:
        return _lowest(prev)
    ends = [(prev[d][0] + back[hi + 1][d][0], prev[d][1] + back[hi + 1][d][1])
            for d in range(4) if prev[d] is not None and back[hi + 1][d] is not None]
    return min(ends) if ends else None


def _best_walks(table):
    """(cost, walks) read back from a forward table, or (None, None)."""
    ends = [(c, d) for d, c in enumerate(table[-1][0]) if c is not None]
    if not ends:
        return None, None
    best, d = min(ends)
    walks = [d]
    for k in range(len(table) - 1, 0, -1):
        d = table[k][1][d]
        walks.append(d)
    return best, walks[::-1]


def _walks_for(router, fills, cells, start):
    """The best walk for every cell of a fixed order, and the total cost:
    (cost, walks), or (None, None) if some travel cannot be made."""
    return _best_walks(_forward(router, fills, cells, start))


def _better(a, b, tol):
    return a[0] < b[0] - tol or (a[0] <= b[0] + tol and a[1] < b[1] - tol)


def _rearrangements(cells):
    """Every order one move away, as (first changed position, order):
    a run of one to three cells taken out and put back elsewhere, as it
    was or reversed; two cells swapped; a stretch of the order reversed.
    Moving one cell at a time cannot take a run of neighbouring cells
    somewhere else together: each single step out of the run costs more,
    so the search never starts it."""
    n = len(cells)
    for size in (1, 2, 3):
        for i in range(n - size + 1):
            block = cells[i:i + size]
            rest = cells[:i] + cells[i + size:]
            for run in ((block, block[::-1]) if size > 1 else (block,)):
                for j in range(len(rest) + 1):
                    if j == i and run is block:
                        continue
                    yield min(i, j), rest[:j] + run + rest[j:]
    for i in range(n):
        for j in range(i + 2, n):
            out = list(cells)
            out[i], out[j] = out[j], out[i]
            yield i, out
    for i in range(n):
        for j in range(i + 4, n + 1):
            yield i, cells[:i] + cells[i:j][::-1] + cells[j:]


def _descend(router, fills, cells, start, tol):
    """Local search over the order, each order costed with its best walks.

    Takes every rearrangement that improves, carrying on from there through
    the next ones rather than starting over, and stops after a whole round
    in which none does. Starting over after each change made a region of
    thirty cells take minutes. Each candidate is costed by _spliced_cost:
    only the stretch it changes, and not even that once it cannot win.
    Returns (cells, cost, walks).
    """
    table = _forward(router, fills, cells, start)
    best, walks = _best_walks(table)
    back = _backward(router, fills, cells)
    moves = list(_rearrangements(cells))
    k, quiet = 0, 0
    while moves and quiet < len(moves):
        lo, cand = moves[k % len(moves)]
        cost = _spliced_cost(router, fills, cells, cand, start, table, back, lo, best, tol)
        if cost is not None and (best is None or _better(cost, best, tol)):
            cells = cand
            table = _forward(router, fills, cells, start, table, lo)
            best, walks = _best_walks(table)
            back = _backward(router, fills, cells)
            moves = list(_rearrangements(cells))
            quiet = 0
        else:
            quiet += 1
        k += 1
    return cells, best, walks


def _kick(cells, rng):
    """Cut the order in four and swap the middle two: A B C D -> A C B D.
    No single rearrangement undoes it, so the search restarts somewhere
    it could not walk to."""
    p, q, r = sorted(rng.sample(range(1, len(cells)), 3))
    return cells[:p] + cells[q:r] + cells[p:q] + cells[r:]


def _improve(router, fills, cells, start, tol, kicks):
    """Local search, then `kicks` times: shake the best order found and
    search again from there, keeping the result if it is better. Seeded,
    so a plan is the same every run."""
    cells, best, walks = _descend(router, fills, cells, start, tol)
    if len(cells) < 4:
        return cells, best, walks
    rng = random.Random(0)
    for _ in range(kicks):
        cand, cost, cand_walks = _descend(router, fills, _kick(cells, rng), start, tol)
        if cost is not None and (best is None or _better(cost, best, tol)):
            cells, best, walks = cand, cost, cand_walks
    return cells, best, walks


def _assemble(router, fills, cells, walks, start):
    order, pieces = [], []
    pos = start
    for i, (c, d) in enumerate(zip(cells, walks)):
        walk = fills[c].walks[d]
        if pos is not None:
            hidden = frozenset(cells[i:])
            _, path = router.route(pos, [walk[0]], hidden)[0]
            if not _same(path[0], path[-1], router.tol):
                pieces.append(Piece(TRAVEL, path, visible=router.visible(path, hidden),
                                    visible_parts=router.visible_parts(path, hidden)))
        order.append((c, d))
        pieces.append(Piece(FILL, list(walk), cell=c, direction=d))
        pos = walk[-1]
    return Plan(order, pieces)


# --- travel outside the region -----------------------------------------------

# Round a corner of the region, a travel outside keeps the clearance on an
# arc, drawn as a polygon about it: one side for each this much turn at most.
ARC_STEP = math.pi / 8

# A lead that cannot leave the region straight turns this much at a time
# until it can, short of turning back.
LEAD_STEP = math.pi / 36

_OUTSIDE_FAILED = "no order found keeps every travel outside the region"


def plan_outside(dec, fills, clearance, extend_angle=0.0, start=(0.0, 0.0), kicks=KICKS,
                 tol=DEFAULT_TOL):
    """Order the cells and pick each one's walk as plan does, with every
    travel outside the region: it crosses no cell, filled or not, so none
    of it shows and only its length counts.

    A travel leaves a walk straight on along its last line, out of the
    region until it is `clearance` from it (the lead out), takes the
    shortest way that keeps that clearance, and comes in along the next
    walk's first line the same way (the lead in). Travels may cross each
    other. A hole is outside too, but it is used only where the order cannot
    do without: costs are (travels inside a hole, travel length), compared
    in order.

    clearance: how far from the region a travel keeps; > 0. A hole or a gap
        narrower than twice that has no room for one.
    extend_angle: radians, |angle| < pi/2. Turns each lead about the end of
        its line, away from the cell's other lines when positive. A lead
        that would then enter the region goes straight instead, and one
        that cannot go straight either takes the shortest turn that gets
        clear (see _OutsideRouter._lead). An end no lead leaves is shut
        in: the last walk may end there, no other.
    start: where the path starts: outside the region, not in a hole, and
        at least the clearance from it. Always a point, so the first walk
        is entered from the outside like every other.
    kicks: restarts of the order search, as plan.
    For lines exactly spacing apart everywhere, fill with grid_only.

    A piece of the outside (a hole) that no cell carries the path into
    cannot be visited: a cell with an even count of lines, zig-zag, leaves
    on the side it entered, so a hole whose cells all have even counts is
    never reached, nor a cell lying only between such holes. Before the
    search, such a cell beside a piece already reached is split after its
    first line, into two parts of odd counts that each cross; repeated
    until every cell can be reached (_open_up). The lines stay where they
    were; only the part's join between them becomes a travel. A part has
    its own index past the cells, in plan.parts.

    The order search is plan's, on a fixed table: what a travel costs does
    not depend on which cells are filled. Its seed takes the cheapest next
    walk that still leaves every remaining cell reachable outside, as an
    Euler trail is found, so it does not strand cells that open onto a hole
    it has left. Raises ValueError when no order found keeps every travel
    outside, saying where: a cell no way into keeps the clearance, or else
    a travel the order could not avoid; and a smaller clearance that does
    plan, if one is found (_workable_clearance). Returns a Plan; its first
    piece is the travel from start.
    """
    if not clearance > 0.0:
        raise ValueError("clearance must be greater than 0")
    if not abs(extend_angle) < 0.5 * math.pi:
        raise ValueError("extend_angle must lie strictly between -pi/2 and pi/2")
    if kicks < 0:
        raise ValueError("kicks cannot be negative")
    if tol < 0.0:
        raise ValueError("tol cannot be negative")
    if len(fills) != len(dec.cells):
        raise ValueError("fills must be one per cell of dec")
    if start is None:
        raise ValueError("start must be a point outside the region")
    start = (float(start[0]), float(start[1]))
    todo = [c for c in range(len(dec.cells)) if fills[c].lines]
    if not todo:
        return Plan([], [])
    router = _OutsideRouter(dec, fills, todo, clearance, extend_angle, start, tol)
    hatch, cells_todo = fills, todo
    fills, todo, parts = _open_up(router, list(fills), todo, start)
    stuck = _unreachable(router, fills, todo, start)
    if stuck is not None:
        limit = _workable_clearance(dec, hatch, cells_todo, clearance, extend_angle, start, tol)
        raise ValueError(_unreachable_message(_middle(fills[stuck]), limit))
    cells = _seed_outside(router, fills, todo, start)
    cells, _, walks = _improve(router, fills, cells, start, tol, kicks)
    blocked = _first_blocked(router, fills, cells, walks, start)
    if blocked is not None:
        limit = _workable_clearance(dec, hatch, cells_todo, clearance, extend_angle, start, tol)
        raise ValueError(_blocked_message(blocked[0], blocked[1], limit))
    plan = _assemble_outside(router, fills, cells, walks, start)
    plan.parts = parts
    return plan


class _OutsideRouter(object):
    """Travel outside the region, for plan_outside: the order search's
    questions answered as _Router answers them, from a fixed table, so
    `hidden` is ignored.

    The graph's nodes are the leads' outer ends, the start, and the corners
    of the polygons drawn about the region's convex corners at the
    clearance (ARC_STEP); a link joins two nodes when the segment between
    them keeps the clearance from every edge of the region, tested against
    all of them. Distances are Dijkstra's, from each node as it is asked.

    A cost is (travels inside a hole, length). Where the outside does not
    join the two ends, it is (blocked, straight distance): blocked is more
    than any count of holes, so the search still compares orders that need
    such a travel, and gets rid of them first."""

    def __init__(self, dec, fills, todo, clearance, extend_angle, start, tol):
        self.tol = tol
        self._gaps = {}
        self._clear = clearance - tol
        self._rings = dec.rings
        self._edges = [(r[i], r[(i + 1) % len(r)]) for r in dec.rings for i in range(len(r))]
        self._grid_edges(clearance)
        self.blocked = float(len(fills) + 1)
        self.nodes, self.lead_length, self.adj = [], [], []
        self._node = {}
        self.shut = 0
        self._clearance = clearance
        # No sweep direction (coverage_along): each lead finds its own.
        self._nrm = None if dec.angle is None else (-math.sin(dec.angle), math.cos(dec.angle))
        self._turn = (math.cos(extend_angle), math.sin(extend_angle))
        self._turns = [(math.cos(k * LEAD_STEP), math.sin(k * LEAD_STEP))
                       for k in range(1, int(math.ceil(math.pi / LEAD_STEP - 1e-9)))]
        for c in todo:
            self._leads(fills[c])
        if not self._free(start) or any(_point_in_ring(start, r) for r in self._rings):
            raise ValueError("start must lie outside the region, not in a hole, "
                             "and at least the clearance from it")
        self._node[start] = self._add(start, 0.0)
        for node in self._arc_nodes(clearance):
            if self._free(node):
                self._add(node, 0.0)
        self._link(0)

    def add_fills(self, fills):
        """Leads for the ends of further fills (the parts of a split cell),
        linked into the graph."""
        first = len(self.nodes)
        for fill in fills:
            self._leads(fill)
        self._link(first)

    def _leads(self, fill):
        for walk in fill.walks:
            for end, inner in ((walk[0], walk[1]), (walk[-1], walk[-2])):
                if end not in self._node:
                    self._node[end] = self._lead(end, inner, fill)
                    self.shut += self._node[end] is None

    def _add(self, p, length):
        self.nodes.append(p)
        self.lead_length.append(length)
        self.adj.append([])
        return len(self.nodes) - 1

    def _link(self, first):
        """Join every node from first on to every node before it that it
        sees, then label the pieces of the outside afresh."""
        for j in range(first, len(self.nodes)):
            for i in range(j):
                if self._segment_free(self.nodes[i], self.nodes[j]):
                    w = _dist(self.nodes[i], self.nodes[j])
                    self.adj[i].append((j, w))
                    self.adj[j].append((i, w))
        n = len(self.nodes)
        root = list(range(n))

        def find(i):
            while root[i] != i:
                root[i] = root[root[i]]
                i = root[i]
            return i

        for i in range(n):
            for j, _ in self.adj[i]:
                root[find(i)] = find(j)
        self.comp = [find(i) for i in range(n)]
        self.hole = [1.0 if any(_point_in_ring(p, r) for r in self._rings) else 0.0
                     for p in self.nodes]
        self._trees = {}
        self._gaps = {}

    def _lead(self, end, inner, fill):
        """The node a lead from end reaches, or None where none can leave.
        It runs on from inner through end, turned by the extend angle away
        from the cell's other lines. Where that would enter the region it
        goes straight, and where straight would too (a line near the top or
        bottom of a round hole crosses it on a chord too short to get
        clear), it takes the shortest of the turns by a multiple of
        LEAD_STEP short of turning back that get clear: the first found of
        equal ones, smaller turns first, away from the other lines before
        toward them. Turns past a right angle are for a line ending near a
        hole's sharp tip, whose only way out is up the hole. A cell of one
        line counts +sweep as away. With no sweep direction (dec.angle
        None), the sweep is taken at the end itself (_end_normal)."""
        nrm, turn, clearance = self._nrm, self._turn, self._clearance
        ux, uy = end[0] - inner[0], end[1] - inner[1]
        L = _norm(ux, uy)
        ux, uy = ux / L, uy / L
        s = 1.0
        if nrm is None:
            nrm = _end_normal(fill, end, (ux, uy))
            if len(fill.lines) > 1 and end in _line_ends(fill.lines[0]):
                s = -1.0
        elif len(fill.lines) > 1:
            y = end[0] * nrm[0] + end[1] * nrm[1]
            y0 = fill.lines[0][0][0] * nrm[0] + fill.lines[0][0][1] * nrm[1]
            y1 = fill.lines[-1][0][0] * nrm[0] + fill.lines[-1][0][1] * nrm[1]
            s = -1.0 if abs(y - y0) <= abs(y - y1) else 1.0
        ax, ay = s * nrm[0], s * nrm[1]
        ways = []
        if turn[1] != 0.0 and len(fill.lines) > 1:
            ways.append((turn[0] * ux + turn[1] * ax, turn[0] * uy + turn[1] * ay))
        ways.append((ux, uy))
        for w in ways:
            t = self._clear_along(end, w, clearance)
            q = (end[0] + t * w[0], end[1] + t * w[1])
            if not self._enters(end, q):
                return self._add(q, t)
        best = None
        for c, sn in self._turns:
            for w in ((c * ux + sn * ax, c * uy + sn * ay), (c * ux - sn * ax, c * uy - sn * ay)):
                t = self._clear_along(end, w, clearance)
                if best is not None and t >= best[0]:
                    continue
                q = (end[0] + t * w[0], end[1] + t * w[1])
                if not self._enters(end, q):
                    best = (t, q)
        return None if best is None else self._add(best[1], best[0])

    def _clear_along(self, p, w, r):
        """The least t >= 0 at which p + t w (w a unit vector) is at least r
        from every edge: each edge holds the ray within r over one interval
        of t, its capsule being convex, so the first t outside all of them
        is found by running through the intervals in order of their start."""
        spans = []
        for a, b in self._edges:
            span = _capsule_span(p, w, a, b, r)
            if span is not None and span[1] > 0.0:
                spans.append(span)
        spans.sort()
        t = 0.0
        for t0, t1 in spans:
            if t0 > t:
                break
            if t1 > t:
                t = t1
        return t

    def _enters(self, p, q):
        """Whether the segment pq passes into the region, through it or
        along nothing but its boundary: cut where it meets an edge, a piece
        whose midpoint lies inside does."""
        dx, dy = q[0] - p[0], q[1] - p[1]
        L = _norm(dx, dy)
        if L <= self.tol:
            return False
        ts = _cut_params(p, q, self._edges, self.tol)
        for t0, t1 in zip(ts, ts[1:]):
            if (t1 - t0) * L <= self.tol:
                continue
            tm = 0.5 * (t0 + t1)
            if self._inside((p[0] + tm * dx, p[1] + tm * dy)):
                return True
        return False

    def _inside(self, p):
        """In the region and off its boundary."""
        for a, b in self._edges:
            if _on_segment(p, a, b, self.tol):
                return False
        return sum(_point_in_ring(p, r) for r in self._rings) % 2 == 1

    def _free(self, p):
        """Outside the region and at least the clearance from it."""
        for a, b in self._edges:
            if _point_segment_distance(p, a, b) < self._clear:
                return False
        return sum(_point_in_ring(p, r) for r in self._rings) % 2 == 0

    def _grid_edges(self, clearance):
        """Bucket the edges in square cells of side h >= 2 * clearance, each
        in every cell its bounding box meets, for _segment_free."""
        xs = [p[0] for r in self._rings for p in r]
        ys = [p[1] for r in self._rings for p in r]
        self._x0, self._y0 = min(xs), min(ys)
        self._h = max(2.0 * clearance, max(max(xs) - self._x0, max(ys) - self._y0) / 256.0)
        self._cells = {}
        for k, (c, d) in enumerate(self._edges):
            i0, j0 = self._cell(min(c[0], d[0]), min(c[1], d[1]))
            i1, j1 = self._cell(max(c[0], d[0]), max(c[1], d[1]))
            for i in range(i0, i1 + 1):
                for j in range(j0, j1 + 1):
                    self._cells.setdefault((i, j), []).append(k)

    def _cell(self, x, y):
        return (int(math.floor((x - self._x0) / self._h)), int(math.floor((y - self._y0) / self._h)))

    def _segment_free(self, a, b):
        """Whether the segment ab keeps the clearance from every edge. Its
        ends do, so it cannot cross into the region without coming nearer.

        Only the edges in the cells round samples of ab are tested, which
        are all that can come near: samples lie at most h/2 apart, so every
        point of ab is within h/4 of one, and an edge point within the
        clearance (at most h/2) of it is within 3h/4 of that sample, in
        its cell or a neighbour. The answer is the same as testing every
        edge; nearer edges are only met first."""
        r = self._clear
        n = int(_dist(a, b) / (0.5 * self._h)) + 1
        seen = set()
        for k in range(n + 1):
            t = k / n
            ci, cj = self._cell(a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]))
            for i in (ci - 1, ci, ci + 1):
                for j in (cj - 1, cj, cj + 1):
                    for e in self._cells.get((i, j), ()):
                        if e in seen:
                            continue
                        seen.add(e)
                        c, d = self._edges[e]
                        if not _segments_apart(a, b, c, d, r):
                            return False
        return True

    def _arc_nodes(self, clearance):
        """Corners of the polygons about the region's convex corners, ring
        by ring, vertex by vertex. The region lies left of a ring walked in
        its own order when the ring's orientation and its nesting depth
        agree: counter-clockwise at an even depth, clockwise at an odd one.
        Each polygon's sides touch the circle of the clearance about the
        corner, the first and last along the offsets of its two edges."""
        out = []
        for k, ring in enumerate(self._rings):
            depth = sum(1 for j, other in enumerate(self._rings)
                        if j != k and _point_in_ring(ring[0], other))
            left = (polygon_area(ring) > 0.0) == (depth % 2 == 0)
            n = len(ring)
            for i in range(n):
                p, v, q = ring[i - 1], ring[i], ring[(i + 1) % n]
                e1 = (v[0] - p[0], v[1] - p[1])
                e2 = (q[0] - v[0], q[1] - v[1])
                cross = e1[0] * e2[1] - e1[1] * e2[0]
                if cross == 0.0 or (cross > 0.0) != left:
                    continue
                L1, L2 = _norm(*e1), _norm(*e2)
                if left:
                    n1 = (e1[1] / L1, -e1[0] / L1)
                    n2 = (e2[1] / L2, -e2[0] / L2)
                else:
                    n1 = (-e1[1] / L1, e1[0] / L1)
                    n2 = (-e2[1] / L2, e2[0] / L2)
                dot = n1[0] * n2[0] + n1[1] * n2[1]
                tau = math.atan2(abs(cross) / (L1 * L2), dot)
                m = max(1, int(math.ceil(tau / ARC_STEP - 1e-9)))
                if m == 1:
                    k1 = clearance / (1.0 + dot)
                    out.append((v[0] + k1 * (n1[0] + n2[0]), v[1] + k1 * (n1[1] + n2[1])))
                    continue
                delta = tau / m
                r = clearance / math.cos(0.5 * delta)
                sense = 1.0 if cross > 0.0 else -1.0
                for j in range(m):
                    phi = sense * (j + 0.5) * delta
                    c, s = math.cos(phi), math.sin(phi)
                    out.append((v[0] + r * (c * n1[0] - s * n1[1]),
                                v[1] + r * (s * n1[0] + c * n1[1])))
        return out

    def _tree(self, i):
        """(dist, prev) from node i by Dijkstra; dist None where unreachable."""
        found = self._trees.get(i)
        if found is None:
            n = len(self.nodes)
            dist, prev = [None] * n, [-1] * n
            dist[i] = 0.0
            heap = [(0.0, i)]
            while heap:
                d, u = heapq.heappop(heap)
                if d > dist[u]:
                    continue
                for v, w in self.adj[u]:
                    nd = d + w
                    if dist[v] is None or nd < dist[v]:
                        dist[v], prev[v] = nd, u
                        heapq.heappush(heap, (nd, v))
            found = self._trees[i] = (dist, prev)
        return found

    def component(self, p):
        """Which piece of the outside the end p opens onto, None if shut in."""
        i = self._node.get(p)
        return None if i is None else self.comp[i]

    def floors(self, start, goals, everything):
        """For each goal, a length no travel from start to it is shorter
        than, whatever is filled: the shortest such travel when every cell
        is still to come, so that none shows and only length counts. Every
        travel runs on the same table, so its length is at least that.
        Where the table does not join them, the straight distance."""
        return tuple(cost[1] if cost is not None else _dist(start, q)
                     for q, cost in zip(goals, self.costs(start, goals, everything)))

    def costs(self, start, goals, hidden=None):
        i = self._node.get(start)
        out = []
        for g in goals:
            if _same(start, g, self.tol):
                out.append((0.0, 0.0))
                continue
            j = self._node.get(g)
            d = self._tree(i)[0][j] if i is not None and j is not None else None
            if d is None:
                out.append((self.blocked, _dist(start, g)))
            else:
                out.append((self.hole[i], self.lead_length[i] + d + self.lead_length[j]))
        return out

    def path(self, start, goal):
        """The travel from start to goal: lead out, the way round, lead in.
        Straight where the outside does not join them."""
        i, j = self._node.get(start), self._node.get(goal)
        if _same(start, goal, self.tol) or i is None or j is None or self._tree(i)[0][j] is None:
            return [start, goal]
        prev = self._tree(i)[1]
        chain = []
        while j != -1:
            chain.append(self.nodes[j])
            j = prev[j]
        out = [start]
        for p in chain[::-1] + [goal]:
            if not _same(p, out[-1], self.tol):
                out.append(p)
        if len(out) == 1:
            out.append(goal)
        return out

    def route(self, start, goals, hidden=None, paths=True, read=None):
        return [(cost, self.path(start, g) if paths else None)
                for g, cost in zip(goals, self.costs(start, goals))]

    def shortcut(self, path, hidden=None):
        return path

    def visible(self, path, hidden=None):
        return 0.0

    def visible_parts(self, path, hidden=None):
        return []


def _capsule_span(p, w, a, b, r):
    """(t0, t1): the t where p + t w (w a unit vector) is nearer than r to
    the segment ab, or None. The union of the two end discs and the band
    beside the segment, which is one interval because the capsule is convex."""
    found = []
    for c in (a, b):
        fx, fy = p[0] - c[0], p[1] - c[1]
        B = fx * w[0] + fy * w[1]
        disc = B * B - (fx * fx + fy * fy - r * r)
        if disc > 0.0:
            s = math.sqrt(disc)
            found.append((-B - s, -B + s))
    ex, ey = b[0] - a[0], b[1] - a[1]
    L = _norm(ex, ey)
    if L > 0.0:
        ux, uy = ex / L, ey / L
        fx, fy = p[0] - a[0], p[1] - a[1]
        lo, hi = -math.inf, math.inf
        for v0, dv, vmin, vmax in ((fx * ux + fy * uy, w[0] * ux + w[1] * uy, 0.0, L),
                                   (fy * ux - fx * uy, w[1] * ux - w[0] * uy, -r, r)):
            if dv == 0.0:
                if not vmin < v0 < vmax:
                    lo, hi = 1.0, 0.0
                    break
            else:
                t0, t1 = (vmin - v0) / dv, (vmax - v0) / dv
                lo, hi = max(lo, min(t0, t1)), min(hi, max(t0, t1))
        if lo < hi:
            found.append((lo, hi))
    if not found:
        return None
    return (min(f[0] for f in found), max(f[1] for f in found))


def _point_segment_distance(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    L2 = dx * dx + dy * dy
    if L2 == 0.0:
        return _dist(p, a)
    t = min(max(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2, 0.0), 1.0)
    return _dist(p, (a[0] + t * dx, a[1] + t * dy))


def _segments_apart(a, b, c, d, r):
    """Whether segments ab and cd are at least r apart. Unless they cross,
    the nearest pair of points has an end of one of them in it."""
    o1 = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    o2 = (b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0])
    o3 = (d[0] - c[0]) * (a[1] - c[1]) - (d[1] - c[1]) * (a[0] - c[0])
    o4 = (d[0] - c[0]) * (b[1] - c[1]) - (d[1] - c[1]) * (b[0] - c[0])
    if ((o1 > 0.0 and o2 < 0.0) or (o1 < 0.0 and o2 > 0.0)) and \
            ((o3 > 0.0 and o4 < 0.0) or (o3 < 0.0 and o4 > 0.0)):
        return False
    return (_point_segment_distance(a, c, d) >= r and _point_segment_distance(b, c, d) >= r
            and _point_segment_distance(c, a, b) >= r and _point_segment_distance(d, a, b) >= r)


def _open_up(router, fills, todo, start):
    """Split cells until every cell in todo can be reached from start:
    (fills, todo, parts), fills extended by the parts, todo naming them in
    place of the cells split, parts {index: (cell, first line, count)}.

    Reachable pieces of the outside grow from start's through every walk
    that enters on one and leaves on another. While a cell has no walk
    entering on one, the first cell with ends on a reached piece and on
    another, two lines or more, is split after its first line: both parts
    have odd counts when it had an even one, so each crosses between its
    sides. A cell with an odd count crosses already, so the cells split
    are ones that could not."""
    parts = {}
    origin = {}
    while True:
        reach = _reach(router, fills, todo, router.component(start))
        if all(any(router.component(w[0]) in reach for w in fills[c].walks) for c in todo):
            break
        found = None
        for c in todo:
            if len(fills[c].lines) < 2:
                continue
            sides = [router.component(w[0]) for w in fills[c].walks]
            if None in sides:
                continue
            if any(p in reach for p in sides) and any(p not in reach for p in sides):
                found = c
                break
        if found is None:
            break
        cell, first = origin.get(found, (found, 0))
        a, b = _split_fill(fills[found], 1)
        for part, offset in ((a, 0), (b, 1)):
            fills.append(part)
            parts[len(fills) - 1] = (cell, first + offset, len(part.lines))
            origin[len(fills) - 1] = (cell, first + offset)
        parts.pop(found, None)
        todo = [c for c in todo if c != found] + [len(fills) - 2, len(fills) - 1]
        router.add_fills([a, b])
        router.blocked = float(len(fills) + 1)
    return fills, todo, parts


def _unreachable(router, fills, todo, start):
    """The first cell in todo no walk of which enters on a piece of the
    outside reachable from start, or None."""
    reach = _reach(router, fills, todo, router.component(start))
    for c in todo:
        if not any(router.component(w[0]) in reach for w in fills[c].walks):
            return c
    return None


def _plans(dec, fills, todo, clearance, extend_angle, start, tol):
    """Whether plan_outside succeeds at this clearance, judged by its seed
    walked the best way: the search starts there and keeps only what costs
    less, and any order with a blocked travel costs more than any without.
    So True means it plans; False may be wrong only where the search would
    have found a way the seed missed."""
    router = _OutsideRouter(dec, fills, todo, clearance, extend_angle, start, tol)
    more, rest, _ = _open_up(router, list(fills), todo, start)
    if _unreachable(router, more, rest, start) is not None:
        return False
    cost, _ = _walks_for(router, more, _seed_outside(router, more, rest, start), start)
    return cost is not None and cost[0] < router.blocked


def _workable_clearance(dec, fills, todo, clearance, extend_angle, start, tol, rounds=10,
                        tries=10):
    """A clearance below `clearance`, to three significant figures, at
    which _plans holds, or 0 if none was found. Halves the interval `rounds`
    times, as if a smaller clearance never hurt; then the value shown is
    itself tried, rounded down, and lowered a step at a time if it fails,
    since a rounded value is not one the halving tried. Fen's shape showed
    why the test is a whole plan: every cell could be reached at 3.09, but
    from 3.07 on no order avoided a blocked travel."""
    lo, hi = 0.0, clearance
    for _ in range(rounds):
        mid = 0.5 * (lo + hi)
        if _plans(dec, fills, todo, mid, extend_angle, start, tol):
            lo = mid
        else:
            hi = mid
    if lo == 0.0:
        return 0.0
    q = 10.0 ** (math.floor(math.log10(lo)) - 2)
    x = math.floor(lo / q) * q
    for _ in range(tries):
        if x <= 0.0:
            break
        if _plans(dec, fills, todo, x, extend_angle, start, tol):
            return x
        x -= q
    return 0.0


def _first_blocked(router, fills, cells, walks, start):
    """(exit, entry) of the first travel of the order the outside does not
    join, or None."""
    pos = start
    for c, d in zip(cells, walks):
        walk = fills[c].walks[d]
        if router.costs(pos, [walk[0]])[0][0] >= router.blocked:
            return pos, walk[0]
        pos = walk[-1]
    return None


def _end_normal(fill, end, u):
    """The sweep at a walk's end, for a decomposition without one
    (coverage_along): the unit normal on the left of the first or last
    line, which ends there, taken in the line's own direction, which
    coverage_along points so that the cell's later lines lie on its left.
    The left of u, the way the lead runs on, if no line ends there."""
    for line in (fill.lines[0], fill.lines[-1]):
        if end == line[-1]:
            a, b = line[-2], line[-1]
        elif end == line[0]:
            a, b = line[0], line[1]
        else:
            continue
        L = _dist(a, b)
        if L > 0.0:
            return (-(b[1] - a[1]) / L, (b[0] - a[0]) / L)
    return (-u[1], u[0])


def _middle(fill):
    """A point in the cell: the middle of its middle line."""
    return _line_mid(fill.lines[len(fill.lines) // 2])


def _hint(limit):
    if limit > 0.0:
        return "; a clearance of %.6g works" % limit
    return "; no smaller clearance was found that works"


def _unreachable_message(at, limit):
    return "%s: the cell at (%.2f, %.2f) has no way in that keeps the clearance%s" % (
        _OUTSIDE_FAILED, at[0], at[1], _hint(limit))


def _blocked_message(a, b, limit):
    return "%s: none joins (%.2f, %.2f) to (%.2f, %.2f)%s" % (
        _OUTSIDE_FAILED, a[0], a[1], b[0], b[1], _hint(limit))


def _reach(router, fills, todo, here):
    """The pieces of the outside reachable from piece here through walks
    of the cells in todo."""
    reach = {here}
    grown = True
    while grown:
        grown = False
        for c in todo:
            for walk in fills[c].walks:
                if router.component(walk[0]) in reach:
                    out = router.component(walk[-1])
                    if out is not None and out not in reach:
                        reach.add(out)
                        grown = True
    return reach


def _split_fill(fill, k):
    """The fill's lines before k and from k on, as two fills cut from its
    walks: the forward and mirrored walks cut after line k - 1 and before
    line k. The second part's forward walk is whichever cut piece starts
    at line k's left end."""
    left_prev, right_prev = _line_ends(fill.lines[k - 1])
    left, right = _line_ends(fill.lines[k])
    heads, tails = [], []
    for walk in (fill.walks[FORWARD], fill.walks[MIRRORED]):
        end = max(walk.index(left_prev), walk.index(right_prev))
        begin = min(walk.index(left), walk.index(right))
        heads.append(walk[:end + 1])
        tails.append(walk[begin:])
    if tails[0][0] != left:
        tails.reverse()
    return (Fill(fill.cell, heads[0], heads[1], fill.lines[:k]),
            Fill(fill.cell, tails[0], tails[1], fill.lines[k:]))


def _seed_outside(router, fills, todo, start):
    """A first order for plan_outside, every travel outside where it can be.

    Greedy from start, as plan's seed, but a walk is taken only if every
    remaining cell can still be reached from where it leaves, through the
    remaining walks and the pieces of the outside they join: Fleury's rule
    for an Euler trail, with the pieces of the outside as vertices and the
    cells as edges. The plain greedy strands a cell between two holes once
    it has left both. Where no walk keeps everything reachable, the
    cheapest goes; where none can be reached at all, the cheapest blocked
    one, for the search to get rid of."""
    remaining = set(todo)
    cells = []
    pos = start
    while remaining:
        cands = [(c, d) for c in sorted(remaining) for d in range(4)]
        steps = router.costs(pos, [fills[c].walks[d][0] for c, d in cands])
        ranked = sorted(range(len(cands)), key=lambda k: (steps[k], k))
        pick = None
        for k in ranked:
            if steps[k][0] >= router.blocked:
                break
            c, d = cands[k]
            if _all_reachable(router, fills, remaining - {c}, fills[c].walks[d][-1]):
                pick = k
                break
        if pick is None:
            pick = ranked[0]
        c, d = cands[pick]
        cells.append(c)
        remaining.discard(c)
        pos = fills[c].walks[d][-1]
    return cells


def _all_reachable(router, fills, rest, exit_):
    """Whether every cell in rest can be entered, from the piece of the
    outside exit_ opens onto, through walks of cells in rest."""
    if not rest:
        return True
    here = router.component(exit_)
    if here is None:
        return False
    reach = {here}
    grown = True
    while grown:
        grown = False
        for c in sorted(rest):
            for walk in fills[c].walks:
                if router.component(walk[0]) in reach:
                    out = router.component(walk[-1])
                    if out is not None and out not in reach:
                        reach.add(out)
                        grown = True
    return all(any(router.component(w[0]) in reach for w in fills[c].walks) for c in rest)


def _assemble_outside(router, fills, cells, walks, start):
    order, pieces = [], []
    pos = start
    for c, d in zip(cells, walks):
        walk = fills[c].walks[d]
        if pos is not None:
            path = router.path(pos, walk[0])
            if not _same(path[0], path[-1], router.tol):
                pieces.append(Piece(TRAVEL, path))
        order.append((c, d))
        pieces.append(Piece(FILL, list(walk), cell=c, direction=d))
        pos = walk[-1]
    return Plan(order, pieces)
