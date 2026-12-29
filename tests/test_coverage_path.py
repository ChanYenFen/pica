"""Tests for coverage_path.decompose; cases are inline, plain floats.

The invariants below are what the later stages rely on: the cells tile the
region (areas add up, nothing overlaps), every cell is monotone along the
sweep, and portals join exactly the cells that share an open interval of
scanline. Shapes are chosen to hit the slab machinery where it can go wrong:
a vertex exactly on a slab boundary, a horizontal edge, a hole, a pinch.
"""

import itertools
import math
import os
import random
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "src"))

from pica_core.coverage_path import (
    FORWARD,
    MIRRORED,
    MIRRORED_REVERSE,
    ONE_WAY,
    ONE_WAY_SEAMS,
    REVERSE,
    ZIGZAG,
    FILL,
    TRAVEL,
    _EdgeGrid,
    _Router,
    _backward,
    _foot_on_segment,
    _forward,
    _rearrangements,
    _segment_inside_union,
    _spliced_cost,
    _walks_for,
    decompose,
    fill_cells,
    hatch_region,
    plan,
    polygon_area,
    region_area,
    shortest_travel,
    travel,
    visible_length,
)

SQUARE = [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]
HOLE = [(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0)]

# A U, open at the top: one bar and two arms.
#
#   (0,3) +--+     +--+ (3,3)
#         |  |     |  |
#   (0,1) |  +-----+  |
#         |  (1,1) (2,1)
#   (0,0) +-----------+ (3,0)
U_SHAPE = [(0.0, 0.0), (3.0, 0.0), (3.0, 3.0), (2.0, 3.0),
           (2.0, 1.0), (1.0, 1.0), (1.0, 3.0), (0.0, 3.0)]

# Two triangles meeting at one point: a pinch, not a portal.
HOURGLASS = [(0.0, 0.0), (2.0, 0.0), (1.0, 1.0), (2.0, 2.0), (0.0, 2.0), (1.0, 1.0)]

DIAMOND = [(1.0, 0.0), (2.0, 1.0), (1.0, 2.0), (0.0, 1.0)]

# A comb: a bar with three prongs up. Filling the bar between two prongs
# leaves the last prong reachable only over it, so the order matters.
COMB = [(0.0, 0.0), (5.0, 0.0), (5.0, 3.0), (4.0, 3.0), (4.0, 1.0), (3.0, 1.0),
        (3.0, 3.0), (2.0, 3.0), (2.0, 1.0), (1.0, 1.0), (1.0, 3.0), (0.0, 3.0)]


def _rotated(ring, angle):
    c, s = math.cos(angle), math.sin(angle)
    return [(c * x - s * y, s * x + c * y) for x, y in ring]


def _cells_tile_region(dec, rings):
    """Cell areas add up to the region's, and every cell is CCW."""
    total = 0.0
    for cell in dec.cells:
        a = polygon_area(cell.outline)
        assert a > 0.0, "cell outline is not counter-clockwise"
        total += a
    assert total == pytest.approx(region_area(rings))


def _is_monotone(cell):
    """Any horizontal line in the sweep frame meets the cell in one interval:
    rows ascend in y and keep x_left < x_right."""
    rows = cell.rows
    for k in range(1, len(rows)):
        assert rows[k][0] >= rows[k - 1][0]
    for _, xl, xr in rows:
        assert xl <= xr


def _portals_are_symmetric(dec):
    for i in range(len(dec.cells)):
        for j in dec.neighbours(i):
            assert i in dec.neighbours(j)


# --- plumbing ----------------------------------------------------------------

def test_negative_tol_is_refused():
    with pytest.raises(ValueError):
        decompose([SQUARE], tol=-1.0)


def test_degenerate_ring_is_refused():
    with pytest.raises(ValueError):
        decompose([[(0.0, 0.0), (1.0, 0.0)]])


def test_closing_vertex_may_be_repeated():
    closed = SQUARE + [SQUARE[0]]
    assert len(decompose([closed]).cells) == 1


def test_ring_orientation_does_not_matter():
    cw = list(reversed(SQUARE))
    dec = decompose([cw, HOLE])
    _cells_tile_region(dec, [cw, HOLE])
    assert len(dec.cells) == 4


# --- the cut -----------------------------------------------------------------

def test_convex_region_is_one_cell():
    dec = decompose([SQUARE])
    assert len(dec.cells) == 1
    assert dec.portals == []
    _cells_tile_region(dec, [SQUARE])


def test_vertex_on_every_slab_boundary():
    """A diamond puts a vertex on every level, and the top and bottom slabs
    taper to a point. Still one cell."""
    dec = decompose([DIAMOND])
    assert len(dec.cells) == 1
    _cells_tile_region(dec, [DIAMOND])


def test_u_shape_is_bar_plus_two_arms():
    dec = decompose([U_SHAPE])
    assert len(dec.cells) == 3
    assert len(dec.portals) == 2
    _cells_tile_region(dec, [U_SHAPE])
    _portals_are_symmetric(dec)
    for cell in dec.cells:
        _is_monotone(cell)
    # The bar is the cell both arms open onto.
    degrees = sorted(len(dec.neighbours(i)) for i in range(3))
    assert degrees == [1, 1, 2]


def test_hole_makes_four_cells_in_a_ring():
    dec = decompose([SQUARE, HOLE])
    assert len(dec.cells) == 4
    assert len(dec.portals) == 4
    _cells_tile_region(dec, [SQUARE, HOLE])
    _portals_are_symmetric(dec)
    # Every cell has exactly two neighbours: the ring is a cycle.
    assert all(len(dec.neighbours(i)) == 2 for i in range(4))


def test_pinch_is_not_a_portal():
    dec = decompose([HOURGLASS])
    assert len(dec.cells) == 2
    assert dec.portals == []
    _cells_tile_region(dec, [HOURGLASS])


def test_portal_is_the_shared_interval():
    """The U's left arm meets the bar across y = 1, x in (0, 1)."""
    dec = decompose([U_SHAPE])
    spans = sorted((min(p.p0[0], p.p1[0]), max(p.p0[0], p.p1[0]), p.p0[1])
                   for p in dec.portals)
    assert spans[0] == pytest.approx((0.0, 1.0, 1.0))
    assert spans[1] == pytest.approx((2.0, 3.0, 1.0))


def test_sweep_angle_follows_the_shape():
    """The U rotated by 90 degrees, swept at 90 degrees, cuts as the upright
    U does: three cells. Swept at 0 it is a C lying on its side, which every
    horizontal line meets once, so it is a single cell."""
    angle = math.pi / 2
    sideways = _rotated(U_SHAPE, angle)

    along = decompose([sideways], angle=angle)
    assert len(along.cells) == 3
    _cells_tile_region(along, [sideways])
    for cell in along.cells:
        _is_monotone(cell)
    # Outlines come back in the input frame: the bar is now at x in [0, 1]
    # after rotation, i.e. the cell whose outline has the smallest x extent.
    xs = [max(x for x, _ in c.outline) - min(x for x, _ in c.outline) for c in along.cells]
    assert min(xs) == pytest.approx(1.0)

    across = decompose([sideways], angle=0.0)
    _cells_tile_region(across, [sideways])
    assert len(across.cells) == 1
    _is_monotone(across.cells[0])


def test_horizontal_edge_inside_a_cell_keeps_it_one_cell():
    """A step on the right side: a horizontal edge the sweep crosses, with
    one span before and after. The cell steps sideways, it does not split.

      (0,2) +-----+ (2,2)
            |     |
      (0,1) |     +---+ (3,1)
            |         |
      (0,0) +---------+ (3,0)
    """
    step = [(0.0, 0.0), (3.0, 0.0), (3.0, 1.0), (2.0, 1.0), (2.0, 2.0), (0.0, 2.0)]
    dec = decompose([step])
    assert len(dec.cells) == 1
    _cells_tile_region(dec, [step])
    _is_monotone(dec.cells[0])
    # The outline must carry the step, so the horizontal edge is traced.
    assert (3.0, 1.0) in [(round(x, 9), round(y, 9)) for x, y in dec.cells[0].outline]
    assert (2.0, 1.0) in [(round(x, 9), round(y, 9)) for x, y in dec.cells[0].outline]


def test_rings_sharing_an_edge_are_one_region():
    """Two squares sharing an edge: the shared edge cancels under even-odd
    and the two spans on every scanline touch, so they are one 8x4 cell.
    Two cells side by side would have no portal between them, and a travel
    could never cross."""
    left = SQUARE
    right = [(4.0, 0.0), (8.0, 0.0), (8.0, 4.0), (4.0, 4.0)]
    dec = decompose([left, right])
    _cells_tile_region(dec, [left, right])
    assert len(dec.cells) == 1


# --- the fill ----------------------------------------------------------------

def _inside_cell(cell, pt, angle=0.0, tol=1e-9):
    """pt (input frame) lies in the cell: on a scanline through its rows,
    within that scanline's interval."""
    c, s = math.cos(-angle), math.sin(-angle)
    x, y = c * pt[0] - s * pt[1], s * pt[0] + c * pt[1]
    rows = cell.rows
    if not rows[0][0] - tol <= y <= rows[-1][0] + tol:
        return False
    for k in range(len(rows) - 1):
        y0, l0, r0 = rows[k]
        y1, l1, r1 = rows[k + 1]
        if y0 - tol <= y <= y1 + tol:
            if y1 == y0:
                lo, hi = min(l0, l1), max(r0, r1)
            else:
                t = min(max((y - y0) / (y1 - y0), 0.0), 1.0)
                lo, hi = l0 + t * (l1 - l0), r0 + t * (r1 - r0)
            if lo - tol <= x <= hi + tol:
                return True
    return False


def test_zero_spacing_is_refused():
    with pytest.raises(ValueError):
        fill_cells(decompose([SQUARE]), 0.0)


def test_square_fill_is_a_zigzag_on_the_grid():
    fills = fill_cells(decompose([SQUARE]), 1.0)
    f = fills[0]
    assert f.line_count == 5
    # Bottom-left in, alternating ends, top out.
    assert f.forward[0] == pytest.approx((0.0, 0.0))
    assert f.forward[1] == pytest.approx((4.0, 0.0))
    assert f.forward[2] == pytest.approx((4.0, 1.0))
    assert f.forward[3] == pytest.approx((0.0, 1.0))
    assert f.forward[-1][1] == pytest.approx(4.0)
    assert f.reverse == f.forward[::-1]


@pytest.mark.parametrize("spacing", [1.0, 4.0 / 3.0])
def test_the_four_walks_enter_at_the_four_corners(spacing):
    """Odd (5) and even (4) line counts alike: between them the four walks
    enter the square at all four corners, and each is a zig-zag over the
    same lines."""
    f = fill_cells(decompose([SQUARE]), spacing)[0]
    entries = sorted((round(w[0][0], 9), round(w[0][1], 9)) for w in f.walks)
    assert entries == [(0.0, 0.0), (0.0, 4.0), (4.0, 0.0), (4.0, 4.0)]
    assert f.walks[MIRRORED][0] == pytest.approx((4.0, 0.0))
    assert f.walks[MIRRORED][1] == pytest.approx((0.0, 0.0))
    assert f.walks[REVERSE] == f.walks[FORWARD][::-1]
    assert f.walks[MIRRORED_REVERSE] == f.walks[MIRRORED][::-1]
    for w in f.walks:
        assert len(w) == 2 * f.line_count


def test_fill_stays_inside_its_cell():
    rings = [U_SHAPE]
    dec = decompose(rings)
    for f in fill_cells(dec, 0.3, phase=0.1):
        cell = dec.cells[f.cell]
        for w in f.walks:
            for p in w:
                assert _inside_cell(cell, p)


@pytest.mark.parametrize("rings,angle", [([SQUARE, HOLE], 0.5), ([COMB], 0.5),
                                         ([U_SHAPE], 0.3)],
                         ids=["donut", "comb", "u"])
def test_zigzag_joins_keep_only_the_corners(rings, angle):
    """A join follows the cell's side through the corners where the side
    turns, and through no other point. The cut puts a row vertex on every
    side at the height of every vertex of the region, and joins used to
    carry each of them: tilted, these shapes had points on straight
    stretches. The walk's segments still lie in the cell, so a side that
    bends inward is still followed round."""
    dec = decompose(rings, angle=angle)
    for f in fill_cells(dec, 0.3, phase=0.1):
        cell = dec.cells[f.cell]
        for w in f.walks:
            for a, p, b in zip(w, w[1:], w[2:]):
                assert not _on_segment_pt(p, a, b), (f.cell, p)
            for a, b in zip(w, w[1:]):
                assert _inside_cell(cell, ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2), angle)


def test_lines_of_neighbouring_cells_share_the_grid():
    """Across the U's portals, the arms' lines sit on the same y values as
    the bar's would: every line is on the global grid."""
    dec = decompose([U_SHAPE])
    for f in fill_cells(dec, 0.5):
        ys = sorted(set(round(p[1], 9) for p in f.forward))
        for y in ys:
            assert (y / 0.5) == pytest.approx(round(y / 0.5))


def test_a_line_on_a_portal_is_filled_once():
    """With spacing 0.5 the grid lands on y = 1, the U's portals: the arms
    take that row, the bar stops below it."""
    dec = decompose([U_SHAPE])
    fills = fill_cells(dec, 0.5)
    bar = _cell_at(dec, (1.5, 0.5))
    rows = [(round(a[1], 9), round(a[0], 9), round(b[0], 9))
            for f in fills for a, b in f.lines]
    assert len(rows) == len(set(rows))
    assert max(a[1] for a, _ in fills[bar].lines) == pytest.approx(0.5)
    for f in fills:
        if f.cell != bar:
            assert min(a[1] for a, _ in f.lines) == pytest.approx(1.0)


def test_connection_follows_a_bent_side():
    """A notch on the right between two lines: the join must go through the
    notch vertices, not cut across the gap.

      (0,2) +-------+ (3,2)
            |       |
      (0,1.5)|   +---+ (3,1.5)
            |   | (2,1.5)
      (0,.5)|   +---+ (3,0.5)
            |       |
      (0,0) +-------+ (3,0)
    """
    notch = [(0.0, 0.0), (3.0, 0.0), (3.0, 0.5), (2.0, 0.5), (2.0, 1.5),
             (3.0, 1.5), (3.0, 2.0), (0.0, 2.0)]
    dec = decompose([notch])
    assert len(dec.cells) == 1
    f = fill_cells(dec, 2.0)[0]
    assert f.line_count == 2
    rounded = [(round(x, 9), round(y, 9)) for x, y in f.forward]
    # (3,0) -> down the notch and back -> (3,2)
    assert rounded == [(0.0, 0.0), (3.0, 0.0), (3.0, 0.5), (2.0, 0.5),
                       (2.0, 1.5), (3.0, 1.5), (3.0, 2.0), (0.0, 2.0)]
    for p in f.forward:
        assert _inside_cell(dec.cells[0], p)


def test_mirrored_walk_follows_a_bent_side_too():
    """The notch reflected to the left side: the mirrored walk climbs that
    side, so it must go through the notch exactly as the forward walk does
    on the unreflected shape."""
    notch = [(0.0, 0.0), (3.0, 0.0), (3.0, 0.5), (2.0, 0.5), (2.0, 1.5),
             (3.0, 1.5), (3.0, 2.0), (0.0, 2.0)]
    reflected = [(3.0 - x, y) for x, y in notch]
    dec = decompose([reflected])
    f = fill_cells(dec, 2.0)[0]
    rounded = [(round(x, 9), round(y, 9)) for x, y in f.walks[MIRRORED]]
    assert rounded == [(3.0, 0.0), (0.0, 0.0), (0.0, 0.5), (1.0, 0.5),
                       (1.0, 1.5), (0.0, 1.5), (0.0, 2.0), (3.0, 2.0)]


def test_thin_cell_gets_one_line_through_its_middle():
    sliver = [(0.0, 0.0), (4.0, 0.0), (4.0, 0.2), (0.0, 0.2)]
    f = fill_cells(decompose([sliver]), 1.0, phase=0.5)[0]
    assert f.line_count == 1
    assert f.forward[0][1] == pytest.approx(0.1)


# A square with its left side bent in to (7, 5): one cell, and with lines
# at y = 0 and y = 10 the straight join across, either way, passes x = 5
# at y = 5, outside.
BENT = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0), (7.0, 5.0)]


def _walk_inside(cell, walk):
    for a, b in zip(walk, walk[1:]):
        assert _segment_inside_union(a, b, [cell.outline], 1e-9), (a, b)


def test_unknown_link_is_refused():
    with pytest.raises(ValueError):
        fill_cells(decompose([SQUARE]), 1.0, link=3)


@pytest.mark.parametrize("spacing", [1.0, 4.0 / 3.0])
def test_one_way_runs_every_line_the_same_way(spacing):
    """Same lines as the zig-zag, each walked left to right in FORWARD,
    right to left in MIRRORED; the joins are straight across the square.
    Every walk leaves at the corner across from its entry, odd line count
    or even."""
    dec = decompose([SQUARE])
    zig = fill_cells(dec, spacing)[0]
    f = fill_cells(dec, spacing, link=ONE_WAY)[0]
    assert f.lines == zig.lines
    fw, mi = f.walks[FORWARD], f.walks[MIRRORED]
    assert len(fw) == len(mi) == 2 * f.line_count
    for k in range(0, len(fw), 2):
        assert fw[k][0] == pytest.approx(0.0) and fw[k + 1][0] == pytest.approx(4.0)
        assert mi[k][0] == pytest.approx(4.0) and mi[k + 1][0] == pytest.approx(0.0)
    assert f.walks[REVERSE] == fw[::-1]
    assert f.walks[MIRRORED_REVERSE] == mi[::-1]
    entries = sorted((round(w[0][0], 9), round(w[0][1], 9)) for w in f.walks)
    assert entries == [(0.0, 0.0), (0.0, 4.0), (4.0, 0.0), (4.0, 4.0)]
    for w in f.walks:
        assert w[-1] == pytest.approx((4.0 - w[0][0], 4.0 - w[0][1]))


def test_one_way_join_bends_round_a_side_in_its_way():
    dec = decompose([BENT])
    assert len(dec.cells) == 1
    f = fill_cells(dec, 10.0, link=ONE_WAY)[0]
    assert f.line_count == 2
    rounded = [(round(x, 9), round(y, 9)) for x, y in f.walks[FORWARD]]
    assert rounded == [(0.0, 0.0), (10.0, 0.0), (7.0, 5.0), (0.0, 10.0), (10.0, 10.0)]
    rounded = [(round(x, 9), round(y, 9)) for x, y in f.walks[MIRRORED]]
    assert rounded == [(10.0, 0.0), (0.0, 0.0), (7.0, 5.0), (10.0, 10.0), (0.0, 10.0)]
    for w in f.walks:
        _walk_inside(dec.cells[0], w)


@pytest.mark.parametrize("rings", [[U_SHAPE], [SQUARE, HOLE], [COMB], [BENT], [DIAMOND]],
                         ids=["u", "donut", "comb", "bent", "diamond"])
@pytest.mark.parametrize("angle", [0.0, 0.7])
def test_one_way_stays_inside_its_cell(rings, angle):
    dec = decompose(rings, angle=angle)
    for f in fill_cells(dec, 0.3, phase=0.1, link=ONE_WAY):
        for w in f.walks:
            _walk_inside(dec.cells[f.cell], w)


def test_hatch_region_is_decompose_then_fill():
    dec, fills = hatch_region([SQUARE, HOLE], 0.3, angle=0.4, phase=0.1, link=ONE_WAY)
    ref = decompose([SQUARE, HOLE], angle=0.4)
    assert [c.outline for c in dec.cells] == [c.outline for c in ref.cells]
    for f, g in zip(fills, fill_cells(ref, 0.3, phase=0.1, link=ONE_WAY)):
        assert f.walks == g.walks and f.lines == g.lines


def _path_length(path):
    return sum(math.dist(a, b) for a, b in zip(path, path[1:]))


def _cell_at(dec, pt):
    """Index of the cell whose interior holds pt; the test shapes keep their
    probe points off every boundary."""
    hits = [i for i, c in enumerate(dec.cells) if _inside_cell(c, pt)]
    assert len(hits) == 1
    return hits[0]


# --- the travel --------------------------------------------------------------

def _fill_ends(dec, fills, from_cell, to_cell):
    return fills[from_cell].forward[-1], fills[to_cell].forward[0]


def _check_path(dec, unfilled, path, start, goal):
    """Ends in place, every segment inside the unfilled cells."""
    assert path[0] == start and path[-1] == goal
    rings = [dec.cells[i].outline for i in unfilled]
    for a, b in zip(path, path[1:]):
        assert _segment_inside_union(a, b, rings, 1e-9)


def test_travel_to_self_is_one_point():
    dec = decompose([SQUARE])
    fills = fill_cells(dec, 1.0)
    """Two points for the caller's polyline, zero length."""
    assert travel(dec, fills, [0], (1.0, 1.0), (1.0, 1.0)) == [(1.0, 1.0), (1.0, 1.0)]


def test_travel_runs_down_the_middle_of_the_arm():
    """Left arm to right arm of the U with the bar unfilled: down the left
    arm's midline (x = 0.5), through the portal, along the bar's midline,
    up the right arm's (x = 2.5). Nothing on a corner, nothing on an edge."""
    dec = decompose([U_SHAPE])
    fills = fill_cells(dec, 0.5, phase=0.25)
    left, right = _cell_at(dec, (0.5, 2.0)), _cell_at(dec, (2.5, 2.0))
    start, goal = _fill_ends(dec, fills, left, right)
    every = list(range(len(dec.cells)))

    path = travel(dec, fills, every, start, goal)
    assert path is not None
    _check_path(dec, every, path, start, goal)
    xs = sorted(set(round(x, 9) for x, _ in path[1:-1]))
    assert xs == [0.5, 1.5, 2.5]
    for p in path[1:-1]:
        assert p not in [(1.0, 1.0), (2.0, 1.0)]


def test_travel_over_a_filled_bar_shows_only_the_crossing():
    """The bar is already filled and the arms are joined only through it:
    no trim, the travel crosses the bar, and only that crossing shows."""
    dec = decompose([U_SHAPE])
    fills = fill_cells(dec, 0.5, phase=0.25)
    left, right = _cell_at(dec, (0.5, 2.0)), _cell_at(dec, (2.5, 2.0))
    start, goal = _fill_ends(dec, fills, left, right)
    path = travel(dec, fills, [left, right], start, goal)
    every = list(range(len(dec.cells)))
    _check_path(dec, every, path, start, goal)
    shown = visible_length(path, dec, fills, [left, right])
    assert 0.0 < shown < _path_length(path)
    # Everything above the bar is in the arms, hidden.
    assert shown == pytest.approx(visible_length(
        [p for p in path if p[1] <= 1.0 + 1e-9], dec, fills, [left, right]))


def test_travel_is_hidden_whenever_unfilled_cells_join_the_ends():
    """With the bar unfilled the same travel shows nothing."""
    dec = decompose([U_SHAPE])
    fills = fill_cells(dec, 0.5, phase=0.25)
    left, right = _cell_at(dec, (0.5, 2.0)), _cell_at(dec, (2.5, 2.0))
    start, goal = _fill_ends(dec, fills, left, right)
    every = list(range(len(dec.cells)))
    path = travel(dec, fills, every, start, goal)
    assert visible_length(path, dec, fills, every) == 0.0


def test_hidden_detour_beats_a_shorter_visible_way():
    """Donut, the bottom cell filled: from the left cell to the right the
    way under the bottom is shorter but shows; the way over the top is
    longer and hidden, and is the one taken."""
    rings = [SQUARE, HOLE]
    dec = decompose(rings)
    fills = fill_cells(dec, 0.3, phase=0.1)
    bottom = _cell_at(dec, (2.0, 0.5))
    left, right = _cell_at(dec, (0.5, 2.0)), _cell_at(dec, (3.5, 2.0))
    start = fills[left].lines[0][0]
    goal = fills[right].lines[0][1]
    unfilled = [i for i in range(len(dec.cells)) if i != bottom]
    path = travel(dec, fills, unfilled, start, goal)
    assert visible_length(path, dec, fills, unfilled) == 0.0
    assert max(y for _, y in path) > 3.0


def test_goal_in_a_filled_cell_is_still_reached():
    dec = decompose([U_SHAPE])
    fills = fill_cells(dec, 0.5, phase=0.25)
    bar = _cell_at(dec, (1.5, 0.5))
    left = _cell_at(dec, (0.5, 2.0))
    start, goal = _fill_ends(dec, fills, left, bar)
    unfilled = [i for i in range(len(dec.cells)) if i != bar]
    path = travel(dec, fills, unfilled, start, goal)
    _check_path(dec, list(range(len(dec.cells))), path, start, goal)
    assert visible_length(path, dec, fills, unfilled) > 0.0


def test_cells_meeting_at_a_point_are_joined_through_it():
    """The hourglass's two cells share no portal, only the pinch: the
    midline cannot cross, the corner fallback does, through (1, 1)."""
    dec = decompose([HOURGLASS])
    fills = fill_cells(dec, 0.2, phase=0.1)
    lower, upper = _cell_at(dec, (1.0, 0.3)), _cell_at(dec, (1.0, 1.7))
    start, goal = _fill_ends(dec, fills, lower, upper)
    every = list(range(len(dec.cells)))
    path = travel(dec, fills, every, start, goal)
    _check_path(dec, every, path, start, goal)
    assert any(_on_segment_pt((1.0, 1.0), a, b) for a, b in zip(path, path[1:]))


# A bar on two legs. With spacing 0.5 the bar's bottom line lies on both
# portals; the link from the right portal's midpoint to that line's runs
# through the notch tip (8, 1).
#
#   (0,3) +-------------------+ (10,3)
#         |                   |
#         |              (8,1)|
#         |               /\  |
#   (0,0) +--------------+  +-+ (10,0)
#                     (7,0) (9,0)
NOTCH = [(0.0, 0.0), (7.0, 0.0), (8.0, 1.0), (9.0, 0.0), (10.0, 0.0), (10.0, 3.0), (0.0, 3.0)]


def test_a_line_on_two_portals_still_joins_both_legs_on_the_midline():
    """Every fill end reaches every other cell along the midline, without
    the corner fallback."""
    dec = decompose([NOTCH])
    fills = fill_cells(dec, 0.5)
    bar = _cell_at(dec, (5.0, 2.0))
    assert len(dec.portals) == 2
    assert min(a[1] for a, _ in fills[bar].lines) == pytest.approx(1.0)
    router = _Router(dec, fills, 1e-9)

    def no_fallback(start, goal, hidden):
        pytest.fail("corner fallback from %r to %r" % (start, goal))

    router._corner_route = no_fallback
    n = len(dec.cells)
    for f in range(n):
        goals = [fills[t].walks[d][0] for t in range(n) if t != f for d in range(4)]
        for d in range(4):
            router.route(fills[f].walks[d][-1], goals, frozenset(), paths=False)


def test_separate_pieces_cannot_be_joined():
    far = [(10.0, 0.0), (11.0, 0.0), (11.0, 1.0), (10.0, 1.0)]
    dec = decompose([SQUARE, far])
    fills = fill_cells(dec, 0.5, phase=0.25)
    every = list(range(len(dec.cells)))
    with pytest.raises(ValueError):
        travel(dec, fills, every, (2.0, 2.0), (10.5, 0.5))


def test_every_pair_of_donut_cells_is_joined_from_fill_end_to_fill_start():
    """What the component asks for: from the end of one cell's fill to the
    start of another's, the cell just filled still open to leave through.
    No point of any travel sits on the hole's boundary."""
    rings = [SQUARE, HOLE]
    dec = decompose(rings)
    fills = fill_cells(dec, 0.3, phase=0.1)
    n = len(dec.cells)
    for f in range(n):
        for t in range(n):
            if f == t:
                continue
            for fd in range(4):
                for td in range(4):
                    start, goal = fills[f].walks[fd][-1], fills[t].walks[td][0]
                    path = travel(dec, fills, list(range(n)), start, goal)
                    _check_path(dec, list(range(n)), path, start, goal)
                    for p in path[1:-1]:
                        assert not any(_on_segment_pt(p, HOLE[i], HOLE[(i + 1) % 4])
                                       for i in range(4)), (f, fd, t, td)


def _on_segment_pt(p, a, b, tol=1e-9):
    dx, dy = b[0] - a[0], b[1] - a[1]
    if dx == 0.0 and dy == 0.0:
        return math.dist(p, a) <= tol
    t = min(max(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy), 0.0), 1.0)
    return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy) <= tol


def test_travel_is_longer_than_the_shortest_path_but_off_the_corners():
    """The midline travel pays for staying central: longer than the exact
    shortest path, which hugs the hole's corner."""
    dec = decompose([SQUARE, HOLE])
    fills = fill_cells(dec, 0.3, phase=0.1)
    every = list(range(len(dec.cells)))
    start, goal = (0.5, 0.5), (3.5, 3.5)
    tight = shortest_travel(dec, every, start, goal)
    assert tight[1] in [(1.0, 3.0), (3.0, 1.0)]
    mid = travel(dec, fills, every, start, goal)
    assert mid is not None
    assert _path_length(mid) > _path_length(tight)
    assert (1.0, 3.0) not in mid and (3.0, 1.0) not in mid


def test_an_end_off_every_line_attaches_to_the_nearest_midpoint_in_sight():
    """A start that lies on no fill line (here between two lines) still
    gets a path, through the nearest midpoint it can see."""
    dec = decompose([SQUARE])
    fills = fill_cells(dec, 1.0)
    path = travel(dec, fills, [0], (0.3, 0.5), (3.7, 3.5))
    assert path is not None
    _check_path(dec, [0], path, (0.3, 0.5), (3.7, 3.5))


def test_no_doubling_back_to_a_midpoint_when_the_goal_is_nearer():
    """Two fill ends one line apart on the same side: out to the middle and
    back would be 5 long for a 1 long hop. Straight there instead."""
    dec = decompose([SQUARE])
    fills = fill_cells(dec, 1.0)
    path = travel(dec, fills, [0], (0.0, 0.0), (0.0, 1.0))
    assert path == [(0.0, 0.0), (0.0, 1.0)]


def test_shortcut_never_leaves_the_unfilled_cells():
    """Across the U's notch the two arms' fill ends are 1 apart, nearer than
    any midpoint, but the straight hop crosses the notch; the path still
    goes down through the bar."""
    dec = decompose([U_SHAPE])
    fills = fill_cells(dec, 0.5, phase=0.25)
    left, right = _cell_at(dec, (0.5, 2.0)), _cell_at(dec, (2.5, 2.0))
    start = fills[left].lines[-1][1]   # right end of the left arm's top line
    goal = fills[right].lines[-1][0]   # left end of the right arm's top line
    every = list(range(len(dec.cells)))
    path = travel(dec, fills, every, start, goal)
    assert path is not None
    _check_path(dec, every, path, start, goal)
    assert min(y for _, y in path) < 1.0


def test_segment_inside_union_refuses_a_line_through_the_hole():
    """Across the hole the cells have nothing, so a line through its middle
    leaves the union; a line along the ring's band stays inside."""
    dec = decompose([SQUARE, HOLE])
    rings = [c.outline for c in dec.cells]
    assert not _segment_inside_union((0.0, 2.0), (4.0, 2.0), rings, 1e-9)
    assert _segment_inside_union((0.5, 0.5), (3.5, 0.5), rings, 1e-9)


def test_fill_lines_run_along_the_angle():
    angle = math.radians(30.0)
    dec = decompose([SQUARE], angle=angle)
    f = fill_cells(dec, 0.5)[0]
    # The segments along +-angle are the fill lines; the rest follow the
    # cell's sides between them (the tilted square has a corner there).
    along = 0
    for k in range(len(f.forward) - 1):
        (x0, y0), (x1, y1) = f.forward[k], f.forward[k + 1]
        heading = math.atan2(y1 - y0, x1 - x0) % math.pi
        if abs(heading - angle) < 1e-9:
            along += 1
    assert along == f.line_count
    for p in f.forward:
        assert _inside_cell(dec.cells[0], p, angle)


# --- the order ---------------------------------------------------------------

def _check_plan(dec, fills, p):
    """Every cell filled once by one of its walks; each piece starts where
    the last ended; no two travels in a row; every travel inside the
    region; path is the pieces joined."""
    filled = [piece.cell for piece in p.pieces if piece.kind == FILL]
    assert sorted(filled) == list(range(len(dec.cells)))
    assert [(piece.cell, piece.direction) for piece in p.pieces if piece.kind == FILL] == p.order
    for piece in p.pieces:
        if piece.kind == FILL:
            assert piece.points == list(fills[piece.cell].walks[piece.direction])
    for a, b in zip(p.pieces, p.pieces[1:]):
        assert a.points[-1] == pytest.approx(b.points[0])
        assert not (a.kind == TRAVEL and b.kind == TRAVEL)
    every = list(range(len(dec.cells)))
    corners = [v for r in dec.rings for v in r]
    for piece in p.pieces:
        if piece.kind == TRAVEL:
            _check_path(dec, every, piece.points, piece.points[0], piece.points[-1])
            # No travel runs through a corner of the outline.
            for a, b in zip(piece.points, piece.points[1:]):
                for v in corners:
                    if math.dist(v, a) > 1e-9 and math.dist(v, b) > 1e-9:
                        assert not _on_segment_pt(v, a, b), (v, a, b)
    assert _path_length(p.path) == pytest.approx(p.fill_length + p.travel_length)


def _order_cost(router, fills, cells, walks, start=None):
    """The cost of one order and its walks, straight from the definition:
    each travel's (visible, length), hidden by the cells still to come."""
    total = (0.0, 0.0)
    pos = start
    for i, (c, d) in enumerate(zip(cells, walks)):
        if pos is not None:
            step = router.costs(pos, (fills[c].walks[d][0],), frozenset(cells[i:]))[0]
            total = (total[0] + step[0], total[1] + step[1])
        pos = fills[c].walks[d][-1]
    return total


def _exhaustive(router, fills, n, start=None):
    """The best cost over every order and every walk of every cell."""
    return min(_order_cost(router, fills, list(cells), list(walks), start)
               for cells in itertools.permutations(range(n))
               for walks in itertools.product(range(4), repeat=n))


def _subset_dp(router, fills, n):
    """The best cost over every order and walk, by dynamic programming
    over (filled set, last cell, its walk): exact because a travel's
    cost depends only on where it leaves, where it enters and the cells
    not filled yet, the complement of the set. Reaches about a dozen
    cells where enumerating every order reaches six."""
    full = (1 << n) - 1
    best = {(1 << c, c, d): (0.0, 0.0) for c in range(n) for d in range(4)}
    for mask in sorted(range(1, full), key=lambda m: bin(m).count("1")):
        rest = [c for c in range(n) if not mask >> c & 1]
        hidden = frozenset(rest)
        goals = tuple(fills[c].walks[d][0] for c in rest for d in range(4))
        for last in range(n):
            for w in range(4):
                cur = best.get((mask, last, w))
                if cur is None:
                    continue
                steps = iter(router.costs(fills[last].walks[w][-1], goals, hidden))
                for c in rest:
                    for d in range(4):
                        step = next(steps)
                        total = (cur[0] + step[0], cur[1] + step[1])
                        key = (mask | 1 << c, c, d)
                        if key not in best or total < best[key]:
                            best[key] = total
    return min(v for (m, _, _), v in best.items() if m == full)


def _holes_row(m):
    """A 2m+1 by 3 rectangle with m unit holes along its middle."""
    w = 2.0 * m + 1.0
    rings = [[(0.0, 0.0), (w, 0.0), (w, 3.0), (0.0, 3.0)]]
    for i in range(m):
        x = 1.0 + 2.0 * i
        rings.append([(x, 1.0), (x + 1.0, 1.0), (x + 1.0, 2.0), (x, 2.0)])
    return rings


def _cost_close(a, b):
    return a[0] == pytest.approx(b[0], abs=1e-9) and a[1] == pytest.approx(b[1], abs=1e-9)


def test_best_walks_for_an_order_are_exact():
    """For every order of the comb's cells, the walks chosen are as good as
    the best of all 4^n."""
    dec = decompose([COMB])
    fills = fill_cells(dec, 0.3, phase=0.1)
    router = _Router(dec, fills, 1e-9)
    n = len(dec.cells)
    for cells in itertools.permutations(range(n)):
        cells = list(cells)
        cost, walks = _walks_for(router, fills, cells, None)
        best = min(_order_cost(router, fills, cells, list(w))
                   for w in itertools.product(range(4), repeat=n))
        assert _cost_close(cost, best)
        assert _cost_close(_order_cost(router, fills, cells, walks), best)


@pytest.mark.parametrize("link", [ZIGZAG, ONE_WAY], ids=["zigzag", "one_way"])
@pytest.mark.parametrize("rings", [[U_SHAPE], [SQUARE, HOLE], [COMB]],
                         ids=["u", "donut", "comb"])
def test_plan_reaches_the_exhaustive_optimum(rings, link):
    """Small enough to try every order and every walk: the plan's order and
    walks cost exactly the best of them."""
    dec = decompose(rings)
    fills = fill_cells(dec, 0.3, phase=0.1, link=link)
    router = _Router(dec, fills, 1e-9)
    p = plan(dec, fills)
    _check_plan(dec, fills, p)
    cells = [c for c, _ in p.order]
    walks = [d for _, d in p.order]
    assert _cost_close(_order_cost(router, fills, cells, walks),
                       _exhaustive(router, fills, len(dec.cells)))


@pytest.mark.parametrize("rings", [[SQUARE], [U_SHAPE], [COMB]],
                         ids=["square", "u", "comb"])
def test_plan_hides_every_travel_when_an_order_can(rings):
    """Each of these has an order whose every travel runs under cells still
    to come, the cell just left counted as filled; the plan finds one."""
    dec = decompose(rings)
    fills = fill_cells(dec, 0.3, phase=0.1)
    p = plan(dec, fills)
    _check_plan(dec, fills, p)
    assert p.visible_length == 0.0


def test_subset_dp_is_exhaustive():
    """The DP baseline agrees with trying every order and every walk."""
    dec = decompose(_holes_row(2))
    fills = fill_cells(dec, 0.3, phase=0.1)
    router = _Router(dec, fills, 1e-9)
    assert _cost_close(_subset_dp(router, fills, len(dec.cells)),
                       _exhaustive(router, fills, len(dec.cells)))


@pytest.mark.parametrize("link", [ZIGZAG, ONE_WAY], ids=["zigzag", "one_way"])
@pytest.mark.parametrize("rings,angle", [(_holes_row(2), 0.0), (_holes_row(3), 0.0),
                                         ([COMB], 0.5)],
                         ids=["holes2", "holes3", "comb-tilted"])
def test_plan_reaches_the_subset_dp_optimum(rings, angle, link):
    """Beyond what enumeration reaches. Moving and swapping single cells
    alone stopped 16% (two holes, zig-zag) and 7% (three holes, one-way)
    above the optimum, ad hoc; runs, reversals and 20 kicks reach it."""
    dec = decompose(rings, angle=angle)
    fills = fill_cells(dec, 0.3, phase=0.1, link=link)
    router = _Router(dec, fills, 1e-9)
    p = plan(dec, fills, kicks=20)
    _check_plan(dec, fills, p)
    cells = [c for c, _ in p.order]
    walks = [d for _, d in p.order]
    assert _cost_close(_order_cost(router, fills, cells, walks),
                       _subset_dp(router, fills, len(dec.cells)))


@pytest.mark.parametrize("rings", [_holes_row(3), [COMB]], ids=["holes3", "comb"])
def test_costs_reused_across_filled_sets_are_exact(rings):
    """Router.costs reuses an answer for any filled set that agrees on the
    cells the search read. Every exit to every entry, under every filled
    set from an order's suffixes and those with one cell flipped, must
    equal a fresh search's, to the bit. Reusing on (exit, entries) alone,
    ignoring what was read, fails this."""
    dec = decompose(rings)
    fills = fill_cells(dec, 0.3, phase=0.1)
    n = len(dec.cells)
    router = _Router(dec, fills, 1e-9)
    fresh = _Router(dec, fills, 1e-9)
    sets = set()
    for k in range(n + 1):
        base = frozenset(range(k, n))
        sets.add(base)
        sets.update(base ^ {c} for c in range(n))
    reused = 0
    for hidden in sorted(sets, key=sorted):
        for a in range(n):
            for b in range(n):
                if a == b:
                    continue
                entries = tuple(fills[b].walks[e][0] for e in range(4))
                for d in range(4):
                    exit_ = fills[a].walks[d][-1]
                    searched = len(router._read.get((exit_, entries), ()))
                    got = router.costs(exit_, entries, hidden)
                    want = [c for c, _ in fresh.route(exit_, list(entries), hidden, paths=False)]
                    assert got == want
                    reused += len(router._read[(exit_, entries)]) == searched
    assert reused > 0


@pytest.mark.parametrize("start", [None, (0.1, 0.1)], ids=["free", "start"])
@pytest.mark.parametrize("link", [ZIGZAG, ONE_WAY], ids=["zigzag", "one_way"])
@pytest.mark.parametrize("rings,angle", [(_holes_row(3), 0.0), ([COMB], 0.5)],
                         ids=["holes3", "comb-tilted"])
def test_spliced_cost_never_drops_an_order_that_wins(rings, angle, link, start):
    """The guard on _spliced_cost's pruning. Every order one move from the
    seed is offered against a best it beats by a hair; a floor anywhere
    above the true cost drops it, and the search would then keep a worse
    order than it was shown. Gap floors made only 1% too high fail every
    holes3 case; the tilted comb's floors are too loose to show 1%."""
    dec = decompose(rings, angle=angle)
    fills = fill_cells(dec, 0.3, phase=0.1, link=link)
    router = _Router(dec, fills, 1e-9)
    cells = list(range(len(dec.cells)))
    table = _forward(router, fills, cells, start)
    back = _backward(router, fills, cells)
    tried = 0
    for lo, cand in _rearrangements(cells):
        exact, _ = _walks_for(router, fills, cand, start)
        if cand == cells or exact is None:
            continue
        best = (exact[0], exact[1] + 1e-6)
        got = _spliced_cost(router, fills, cells, cand, start, table, back, lo, best, 1e-9)
        assert got is not None and _cost_close(got, exact), (lo, cand)
        tried += 1
    assert tried > 50


def test_travel_back_across_the_cell_just_finished_shows():
    """The left arm filled bottom to top ends at its top, and the way to
    the bar is back down the whole arm, over fresh rows: visible. Walked
    top to bottom, it ends by the portal and only the step across shows."""
    dec = decompose([U_SHAPE])
    fills = fill_cells(dec, 0.5, phase=0.25)
    bar = _cell_at(dec, (1.5, 0.5))
    left, right = _cell_at(dec, (0.5, 2.0)), _cell_at(dec, (2.5, 2.0))
    goal = fills[bar].walks[FORWARD][0]
    unfilled = [bar, right]
    up = travel(dec, fills, unfilled, fills[left].walks[FORWARD][-1], goal)
    down = travel(dec, fills, unfilled, fills[left].walks[REVERSE][-1], goal)
    assert visible_length(up, dec, fills, unfilled) > 1.5
    assert visible_length(down, dec, fills, unfilled) < 0.6


@pytest.mark.parametrize("rings", [[U_SHAPE], [COMB], _holes_row(2)], ids=["u", "comb", "holes2"])
def test_visible_parts_are_what_visible_measures(rings):
    """With only the goal cell unfilled most of a travel shows. Its
    visible parts add up to the visible length and lie on the path."""
    dec = decompose(rings)
    fills = fill_cells(dec, 0.3, phase=0.1)
    router = _Router(dec, fills, 1e-9)
    n = len(dec.cells)
    shown = 0
    for a in range(n):
        for b in range(n):
            if a == b:
                continue
            hidden = frozenset([b])
            for d in range(4):
                cost, path = router.route(fills[a].walks[d][-1], [fills[b].walks[0][0]], hidden)[0]
                path = router.shortcut(path, hidden)
                parts = router.visible_parts(path, hidden)
                total = sum(_path_length(part) for part in parts)
                assert total == pytest.approx(router.visible(path, hidden), abs=1e-9)
                for part in parts:
                    for q in part:
                        assert any(_on_segment_pt(q, u, v) for u, v in zip(path, path[1:]))
                shown += total > 0
    assert shown > 0


def _band(m):
    """A 2m+1 by 2 band with m teeth below and m above, staggered."""
    bot = [(0.0, 0.0)]
    for i in range(m):
        bot += [(2.0 * i + 1, 0.0), (2.0 * i + 1, -1.5), (2.0 * i + 2, -1.5), (2.0 * i + 2, 0.0)]
    bot += [(2.0 * m + 1, 0.0)]
    top = [(2.0 * m + 1, 2.0)]
    for i in range(m - 1, -1, -1):
        top += [(2.0 * i + 1.5, 2.0), (2.0 * i + 1.5, 3.5), (2.0 * i + 0.5, 3.5), (2.0 * i + 0.5, 2.0)]
    top += [(0.0, 2.0)]
    return [bot + top]


@pytest.mark.parametrize("rings,angle", [([COMB], 0.0), (_holes_row(3), 0.0), ([SQUARE, HOLE], 0.0),
                                         (_band(3), 1.1)], ids=["comb", "holes3", "donut", "band"])
def test_a_travel_can_drop_across_the_rows_to_its_entry(rings, angle):
    """From any walk end to any other cell's entry, under any filled set
    of one cell: no worse than dropping straight across the rows onto the
    entry's line and running along it, wherever that way is open. Before
    drops, a line was entered only at its midpoint, and an entry at the
    far end of a long line was reached by running past it and back."""
    dec = decompose(rings, angle=angle)
    fills = fill_cells(dec, 0.3, phase=0.1)
    router = _Router(dec, fills, 1e-9)
    n = len(dec.cells)
    beaten = 0
    for a in range(n):
        exits = {w[-1] for w in fills[a].walks}
        for b in range(n):
            if a == b or not fills[b].lines:
                continue
            for d in range(4):
                g = fills[b].walks[d][0]
                line = next(ln for ln in (fills[b].lines[0], fills[b].lines[-1])
                            if _on_segment_pt(g, ln[0], ln[1]))
                for e in exits:
                    foot = _foot_on_segment(e, line[0], line[1], 1e-9)
                    # A foot on the outline would run the way along it,
                    # which no travel may do.
                    if foot is None or any(_on_segment_pt(foot, r[i], r[(i + 1) % len(r)])
                                           for r in rings for i in range(len(r))):
                        continue
                    way = [e, foot, g]
                    if any(router.pieces(p, q) is None for p, q in zip(way, way[1:]) if p != q):
                        continue
                    for hidden in (frozenset(range(n)), frozenset(range(n)) - {a}):
                        mine = (router.visible(way, hidden), _path_length(way))
                        cost, _ = router.route(e, [g], hidden, paths=False)[0]
                        assert cost[0] <= mine[0] + 1e-9, (a, b, d, e)
                        if cost[0] >= mine[0] - 1e-9:
                            assert cost[1] <= mine[1] + 1e-9, (a, b, d, e)
                        beaten += 1
    assert beaten > 0


def test_plan_visible_is_what_its_travels_show():
    """Each travel's visible length, recomputed from scratch against the
    cells not yet filled."""
    dec = decompose([COMB])
    fills = fill_cells(dec, 0.3, phase=0.1)
    p = plan(dec, fills, start=(4.5, 2.9))
    done = set()
    for piece in p.pieces:
        if piece.kind == FILL:
            done.add(piece.cell)
        else:
            hidden = [c for c in range(len(dec.cells)) if c not in done]
            assert piece.visible == pytest.approx(visible_length(piece.points, dec, fills, hidden))


# A hexagon round the square hole: its left and right sides slant, so a
# cell's line ends sit on them half a row's run apart.
HEX = [(1.0, 0.0), (3.0, 0.0), (4.0, 2.0), (3.0, 4.0), (1.0, 4.0), (0.0, 2.0)]


def test_a_travel_from_cell_to_cell_takes_the_join_along_the_side():
    """The bottom cell's top line and the left cell's bottom line end one
    row apart on the slanted side. The travel between those ends is that
    stretch of side, the join a zig-zag over both cells would make, and it
    is hidden while either cell is still to be filled. Before, it crossed
    the rows straight up onto the left cell's line and ran along it to
    the end: 0.75 long against 0.559."""
    dec = decompose([HEX, HOLE])
    fills = fill_cells(dec, 0.5, phase=0.25)
    bottom, left = _cell_at(dec, (2.0, 0.5)), _cell_at(dec, (0.5, 2.0))
    e, g = fills[bottom].lines[-1][0], fills[left].lines[0][0]
    assert (e, g) == ((0.625, 0.75), (0.375, 1.25))
    router = _Router(dec, fills, 1e-9)
    every = frozenset(range(len(dec.cells)))
    for hidden in (every - {bottom}, frozenset([bottom]), frozenset([left])):
        cost, path = router.route(e, [g], hidden)[0]
        assert path == [e, g]
        assert cost == pytest.approx((0.0, math.dist(e, g)))
    # It goes first even when neither cell hides it.
    cost, path = router.route(e, [g], every - {bottom, left})[0]
    assert path == [e, g]
    assert cost == pytest.approx((math.dist(e, g), math.dist(e, g)))


@pytest.mark.parametrize("rings,angle", [([HEX, HOLE], 0.0), ([SQUARE, HOLE], 0.4), ([COMB], 0.3),
                                         (_band(3), 1.1)], ids=["hex", "donut", "comb", "band"])
def test_every_join_runs_round_the_ring_inside_its_two_cells(rings, angle):
    """Each join goes from one line end to the next round a ring, through
    the ring's vertices between and no other line end, inside the two
    cells the ends belong to; route lays it as it is, hidden while either
    cell is unfilled."""
    dec = decompose(rings, angle=angle)
    fills = fill_cells(dec, 0.3, phase=0.1)
    router = _Router(dec, fills, 1e-9)
    ends = {}
    for c, f in enumerate(fills):
        for line in f.lines:
            for q in (line[0], line[-1]):
                ends.setdefault(q, set()).add(c)
    edges = [(r[i], r[(i + 1) % len(r)]) for r in dec.rings for i in range(len(r))]
    vertices = {v for r in dec.rings for v in r}
    joined = 0
    for p, others in router.joins.items():
        for q, (length, _, via) in others.items():
            way = [p] + list(via) + [q]
            cells = ends[p] | ends[q]
            assert len(cells) == 2
            assert all(v in vertices for v in via)
            for a, b in zip(way, way[1:]):
                assert any(_on_segment_pt(a, u, v) and _on_segment_pt(b, u, v) for u, v in edges)
                assert all(not (_on_segment_pt(x, a, b) and x != a and x != b) for x in ends)
            outlines = [dec.cells[c].outline for c in cells]
            for a, b in zip(way, way[1:]):
                assert _segment_inside_union(a, b, outlines, 1e-9)
            assert length == pytest.approx(_path_length(way))
            for hidden in [frozenset([c]) for c in cells]:
                cost, path = router.route(p, [q], hidden)[0]
                assert path == way
                assert cost == pytest.approx((0.0, length))
            joined += 1
    assert joined > 0


def _round(cx, cy, r, n):
    return [(cx + r * math.cos(-2 * math.pi * k / n), cy + r * math.sin(-2 * math.pi * k / n))
            for k in range(n)]


@pytest.mark.parametrize("rings,angle,spacing", [
    ([SQUARE], 0.0, 0.05),
    ([SQUARE, HOLE], 0.4, 0.1),
    ([HEX, _round(2.0, 2.0, 1.0, 96)], 0.2, 0.1),
    ([COMB], 0.3, 0.07),
    (_band(3), 1.1, 0.1),
], ids=["square", "donut", "hex-round", "comb", "band"])
def test_the_gabriel_box_links_what_testing_every_node_links(rings, angle, spacing):
    """The base layer's Gabriel test looks only at the nodes in the
    circle's x-range (_gabriel_box). Against testing every node of the
    cell, on cells of twenty nodes and more, the graph is the same, link
    for link and in the same order."""
    dec = decompose(rings, angle=angle)
    fills = fill_cells(dec, spacing, phase=0.1)
    boxed = _Router(dec, fills, 1e-9)
    boxed._ensure_graph()
    every = _Router(dec, fills, 1e-9)
    every._gabriel_box = False
    every._ensure_graph()
    assert max(map(len, boxed._cell_nodes)) > 20
    assert boxed.adj == every.adj


@pytest.mark.parametrize("rings,angle", [
    ([SQUARE, HOLE], 0.4),
    ([HEX, _round(2.0, 2.0, 1.0, 96)], 0.2),
    ([COMB], 0.3),
    (_band(3), 1.1),
], ids=["donut", "hex-round", "comb", "band"])
def test_the_edge_grid_finds_what_testing_every_edge_finds(rings, angle, monkeypatch):
    """Containment, sight within a cell and the cutting of a segment into
    pieces look only at the edges on the grid squares their box meets
    (_EdgeGrid). Against testing every edge, on random points and
    segments and on the outline's own vertices and edge midpoints (where
    the touching cases are), every answer is the same. The grid is used
    on every cell here, however few its edges."""
    rng = random.Random(7)
    dec = decompose(rings, angle=angle)
    fills = fill_cells(dec, 0.3, phase=0.1)
    router = _Router(dec, fills, 1e-9)
    xs = [v[0] for r in dec.rings for v in r]
    ys = [v[1] for r in dec.rings for v in r]
    on_outline = [v for r in dec.rings for v in r]
    on_outline += [((r[i][0] + r[i - 1][0]) / 2, (r[i][1] + r[i - 1][1]) / 2)
                   for r in dec.rings for i in range(len(r))]
    points = on_outline + [(rng.uniform(min(xs), max(xs)), rng.uniform(min(ys), max(ys)))
                           for _ in range(300)]
    segments = [(rng.choice(points), rng.choice(points)) for _ in range(1500)]
    segments += [(r[i - 1], r[i]) for r in dec.rings for i in range(len(r))]

    def answers():
        cells = range(len(dec.cells))
        return ([[router._contains(c, p) for c in cells] for p in points],
                [router._cut_spans(a, b) for a, b in segments],
                [[router._sees_in(c, a, b) for c in cells] for a, b in segments])
    monkeypatch.setattr(_EdgeGrid, "linear_below", 0)
    gridded = answers()
    monkeypatch.setattr(_EdgeGrid, "linear_below", math.inf)
    every = answers()
    assert gridded == every
    assert any(spans for spans in every[1])


def test_a_plan_that_routes_nothing_builds_no_base_layer(monkeypatch):
    """One cell and no start: nothing is routed, so the base layer is
    never built. Given a start, it is, before the first route."""
    dec = decompose([SQUARE])
    fills = fill_cells(dec, 0.2, phase=0.1)

    def refuse(*args):
        raise AssertionError("base layer built")
    with monkeypatch.context() as m:
        m.setattr(_Router, "_base_layer", refuse)
        _check_plan(dec, fills, plan(dec, fills))
        with pytest.raises(AssertionError, match="base layer built"):
            plan(dec, fills, start=(2.0, 2.0))
    _check_plan(dec, fills, plan(dec, fills, start=(2.0, 2.0)))


def test_plan_from_a_given_start_travels_from_it_first():
    dec = decompose([U_SHAPE])
    fills = fill_cells(dec, 0.5, phase=0.25)
    p = plan(dec, fills, start=(1.5, 0.1))
    _check_plan(dec, fills, p)
    assert p.pieces[0].kind == TRAVEL and p.pieces[0].points[0] == (1.5, 0.1)


def _shifted(ring, dx):
    return [(x + dx, y) for x, y in ring]


def test_plan_refuses_two_pieces_before_searching(monkeypatch):
    """Two combs apart: refused from the cells alone, before the router
    is built. Found by searching, it took minutes on two large pieces."""
    import pica_core.coverage_path as cp
    dec = decompose([COMB, _shifted(COMB, 20.0)])
    fills = fill_cells(dec, 0.3, phase=0.1)

    def no_router(*args):
        raise AssertionError("the router was built")
    monkeypatch.setattr(cp, "_Router", no_router)
    with pytest.raises(ValueError, match="another piece"):
        plan(dec, fills)


def test_plan_crosses_a_pinch():
    dec = decompose([HOURGLASS])
    fills = fill_cells(dec, 0.2, phase=0.1)
    p = plan(dec, fills)
    _check_plan(dec, fills, p)


@pytest.mark.parametrize("rings", [[SQUARE, HOLE], [COMB], [U_SHAPE]],
                         ids=["donut", "comb", "u"])
def test_folding_the_midline_keeps_every_cost(rings):
    """Searches run over the graph with each cell's run of line midpoints
    folded into one link. Against the unfolded graph, every route between
    every pair of walk ends, under every filled set, costs the same: the
    length exactly, the visible length within the search's snapping, which
    rounds each link to 2**-30 and so a folded run once, not per line."""
    dec = decompose(rings)
    fills = fill_cells(dec, 0.3, phase=0.1)
    folded = _Router(dec, fills, 1e-9)
    plain = _Router(dec, fills, 1e-9)
    folded._ensure_graph()
    plain._ensure_graph()
    plain.cadj = [[(v, length, pieces, ()) for v, length, pieces in a] for a in plain.adj]
    plain.folded = {}
    assert sum(map(len, folded.cadj)) < sum(map(len, plain.cadj))
    n = len(dec.cells)
    ends = [w[i] for f in fills for w in f.walks for i in (0, -1)]
    goals = tuple(dict.fromkeys(ends))
    for hidden in itertools.chain.from_iterable(
            itertools.combinations(range(n), k) for k in range(n + 1)):
        hidden = frozenset(hidden)
        for start in goals:
            a = folded.route(start, list(goals), hidden)
            b = plain.route(start, list(goals), hidden)
            for (ca, pa), (cb, pb) in zip(a, b):
                assert ca[0] == pytest.approx(cb[0], abs=1e-7)
                assert ca[1] == pytest.approx(cb[1], abs=1e-9)
                assert _path_length(pa) == pytest.approx(_path_length(pb))


def test_feet_left_out_of_the_search_keep_every_cost():
    """A foot made for the drops hangs from its line's midpoint by one link,
    and is left out of the searched graph until an end attaches to it (see
    _contract). Against the graph with every foot in it, every route from a
    walk end to every other, with any one cell filled, costs the same.
    Tilted, because there some routes need a foot's link to its midpoint:
    this fails when the feet are not added back, which the folding test
    above, at angle 0, does not notice."""
    dec = decompose([COMB], angle=0.5)
    fills = fill_cells(dec, 0.3, phase=0.1)
    hung = _Router(dec, fills, 1e-9)
    plain = _Router(dec, fills, 1e-9)
    hung._ensure_graph()
    plain._ensure_graph()
    plain.cadj = [[(v, length, pieces, ()) for v, length, pieces in a] for a in plain.adj]
    plain.folded = {}
    assert hung._hung
    n = len(dec.cells)
    ends = list(dict.fromkeys(w[i] for f in fills for w in f.walks for i in (0, -1)))
    for a in range(n):
        hidden = frozenset(range(n)) - {a}
        for e in ends:
            goals = [g for g in ends if g != e]
            for (ca, _), (cb, _) in zip(hung.route(e, goals, hidden, paths=False),
                                        plain.route(e, goals, hidden, paths=False)):
                assert ca[0] == pytest.approx(cb[0], abs=1e-7)
                assert ca[1] == pytest.approx(cb[1], abs=1e-9)


# --- ONE_WAY_SEAMS -------------------------------------------------------------

def _legs(y_portal):
    """A bar resting on two legs, the portals at y_portal: the seam band
    between the legs' top lines and the bar's bottom line."""
    return [[(-10.0, -56.0), (-7.5, -56.0), (-7.5, y_portal), (-3.5, y_portal), (-3.5, -56.0),
             (11.8, -56.0), (11.8, -53.0), (-10.0, -53.0)]]


@pytest.mark.parametrize("y_portal,owner", [(-54.55, "bar"), (-54.45, "legs")])
def test_seam_line_runs_through_the_middle_of_each_portal_band(y_portal, owner):
    dec = decompose(_legs(y_portal))
    plain = fill_cells(dec, 0.2, link=ONE_WAY)
    seamed = fill_cells(dec, 0.2, link=ONE_WAY_SEAMS)
    bar = max(range(len(dec.cells)), key=lambda c: dec.cells[c].rows[-1][0])
    legs = [c for c in range(len(dec.cells)) if c != bar]
    for p in dec.portals:
        y_mid = 0.5 * (plain[p.cell_a].lines[-1][0][1] + plain[p.cell_b].lines[0][0][1])
        holder = bar if owner == "bar" else p.cell_a
        ys = [a[1] for a, _ in seamed[holder].lines]
        assert any(abs(y - y_mid) < 1e-9 for y in ys)
    # One extra line per owning cell, and nowhere else.
    owners = [bar] if owner == "bar" else legs
    for c in range(len(dec.cells)):
        extra = len(seamed[c].lines) - len(plain[c].lines)
        assert extra == (1 if c in owners else 0)
        for w in seamed[c].walks:
            ys = sorted(set(round(q[1], 9) for q in w))
            assert all(round(a[1], 9) in ys for a, _ in seamed[c].lines)


@pytest.mark.parametrize("name", ["legs-low", "legs-high", "comb", "donut", "u"])
def test_seamed_plan_is_a_valid_plan(name):
    rings = {"legs-low": _legs(-54.55), "legs-high": _legs(-54.45), "comb": [COMB],
             "donut": [SQUARE, HOLE], "u": [U_SHAPE]}[name]
    dec = decompose(rings)
    fills = fill_cells(dec, 0.2 if name.startswith("legs") else 0.3, link=ONE_WAY_SEAMS)
    _check_plan(dec, fills, plan(dec, fills))


def test_seams_leave_cells_without_neighbours_as_one_way():
    dec = decompose([SQUARE])
    a = fill_cells(dec, 0.3, link=ONE_WAY)
    b = fill_cells(dec, 0.3, link=ONE_WAY_SEAMS)
    assert a[0].walks == b[0].walks and a[0].lines == b[0].lines
