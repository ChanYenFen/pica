"""Tests for coverage_along: decompose_along and fill_along.

The invariants checked on every shape are what the plan relies on, taken
from the definition rather than from the code: the cells tile the region
(the areas add up, each outline counter-clockwise), each row (a fill
line's stretch inside the region) is in exactly one cell, a cell's rows
come from consecutive lines and point the same way, its sides run along
the boundary, and every walk lays the cell's rows end to end, turning only
along its sides.
"""

import math
import os
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "src"))

from pica_core.coverage_along import decompose_along, fill_along
from pica_core.coverage_path import (
    FILL,
    FORWARD,
    MIRRORED,
    MIRRORED_REVERSE,
    ONE_WAY,
    REVERSE,
    TRAVEL,
    ZIGZAG,
    _Router,
    _segment_inside_union,
    plan,
    polygon_area,
    region_area,
)

from test_coverage_outside import _edges, _point_segment

SQUARE = [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]
HOLE = [(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0)]
# A U, open at the top: one bar and two arms.
U_SHAPE = [(0.0, 0.0), (3.0, 0.0), (3.0, 3.0), (2.0, 3.0),
           (2.0, 1.0), (1.0, 1.0), (1.0, 3.0), (0.0, 3.0)]
# Vertices at y = 1.5, between the lines at 1 and 2.
HEXAGON = [(1.0, 0.0), (3.0, 0.0), (4.0, 1.5), (3.0, 3.0), (1.0, 3.0), (0.0, 1.5)]
# A V cut down from the top edge, its tip touching the line y = 2.
NOTCH = [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (2.5, 4.0), (2.0, 2.0), (1.5, 4.0), (0.0, 4.0)]
TRIANGLE = [(0.0, 0.0), (4.0, 0.0), (2.0, 4.0)]
SMALL_HOLE = [(1.5, 1.2), (2.5, 1.2), (2.5, 1.8), (1.5, 1.8)]


def _across(ys, x0=-1.0, x1=5.0):
    """Horizontal fill lines, left to right, past the region on both sides."""
    return [[(x0, y), (x1, y)] for y in ys]


def _wavy(count, n=50):
    """Lines bending up and down across the square, ending outside it."""
    return [[(-0.5 + 5.0 * k / n, 1.0 + i + 0.3 * math.sin(1.5 * (-0.5 + 5.0 * k / n)))
             for k in range(n + 1)] for i in range(count)]


# --- the definition, checked -------------------------------------------------

def _on_boundary(p, rings, tol=1e-9):
    return any(_point_segment(p, a, b) <= tol for a, b in _edges(rings))


def _check(rings, lines, dec, fills, rows, unswept=0.0):
    """Everything decompose_along and fill_along promise. rows: how many
    rows the lines make inside the region."""
    assert dec.angle is None
    assert dec.rings == [[(float(x), float(y)) for x, y in r] for r in rings]

    # The cells tile the region, plus any hole no row reaches.
    total = 0.0
    for cell in dec.cells:
        a = polygon_area(cell.outline)
        assert a >= 0.0, "cell outline is not counter-clockwise"
        if a == 0.0:
            assert len(cell.rows) == 1, "only a cell of one row may have no area"
        total += a
    assert total == pytest.approx(region_area(rings) + unswept)

    # Each row in exactly one cell, from consecutive lines, pointing the
    # same way, both ends on the boundary.
    seen = []
    for cell in dec.cells:
        assert len(cell.row_ids) == len(cell.rows)
        assert len(cell.sides) == max(0, len(cell.rows) - 1)
        assert cell.row_ids == list(range(cell.row_ids[0], cell.row_ids[0] + len(cell.rows))) \
            if cell.rows else cell.row_ids == []
        for row, i in zip(cell.rows, cell.row_ids):
            assert 0 <= i < len(lines)
            assert _on_boundary(row[0], rings) and _on_boundary(row[-1], rings)
            seen.append((i, row[0], row[-1]))
        for k in range(len(cell.rows) - 1):
            # The next row lies on the left of this one.
            a, b = cell.rows[k][0], cell.rows[k][-1]
            nxt = cell.rows[k + 1][len(cell.rows[k + 1]) // 2]
            assert (b[0] - a[0]) * (nxt[1] - a[1]) - (b[1] - a[1]) * (nxt[0] - a[0]) > 0.0
            # Each side runs along the boundary, row end to row end.
            left, right = cell.sides[k]
            for path in ([cell.rows[k][0]] + left + [cell.rows[k + 1][0]],
                         [cell.rows[k][-1]] + right + [cell.rows[k + 1][-1]]):
                for p, q in zip(path, path[1:]):
                    assert _on_boundary(((p[0] + q[0]) / 2, (p[1] + q[1]) / 2), rings)
    assert len(seen) == rows
    assert len(set(seen)) == rows

    for p in dec.portals:
        assert 0 <= p.cell_a < len(dec.cells) and 0 <= p.cell_b < len(dec.cells)
        assert p.cell_a != p.cell_b
        assert p.path[0] == p.p0 and p.path[-1] == p.p1

    # Every walk lays the cell's rows whole, alternating, joined along the
    # sides only.
    assert len(fills) == len(dec.cells)
    for c, (cell, f) in enumerate(zip(dec.cells, fills)):
        assert f.cell == c
        assert f.lines == [list(r) for r in cell.rows]
        if not cell.rows:
            assert all(len(w) == 0 for w in f.walks)
            continue
        assert f.walks[FORWARD][0] == cell.rows[0][0]
        assert f.walks[MIRRORED][0] == cell.rows[0][-1]
        assert f.walks[REVERSE] == f.walks[FORWARD][::-1]
        assert f.walks[MIRRORED_REVERSE] == f.walks[MIRRORED][::-1]
        for d, start_left in ((FORWARD, True), (MIRRORED, False)):
            expect = []
            for k, row in enumerate(cell.rows):
                left = start_left == (k % 2 == 0)
                if k:
                    side = cell.sides[k - 1][0 if left else 1]
                    expect.extend(side)
                for p in (row if left else row[::-1]):
                    if not expect or expect[-1] != p:
                        expect.append(p)
            assert list(f.walks[d]) == expect


def _run(rings, lines, rows, unswept=0.0, **kw):
    dec = decompose_along(rings, lines, **kw)
    fills = fill_along(dec)
    _check(rings, lines, dec, fills, rows, unswept)
    return dec, fills


SHAPES = {
    "square": ([SQUARE], _across([1.0, 2.0, 3.0]), 3),
    "hexagon": ([HEXAGON], _across([1.0, 2.0]), 2),
    "u": ([U_SHAPE], _across([0.5, 1.5, 2.5]), 5),
    "hole": ([SQUARE, HOLE], _across([0.5, 1.5, 2.5, 3.5]), 6),
    "notch": ([NOTCH], _across([1.0, 2.0, 3.0]), 4),
    "triangle": ([TRIANGLE], _across([1.0, 2.0, 3.0]), 3),
    "wavy": ([SQUARE], _wavy(3), 3),
    "fan": ([SQUARE], [[(0.0, 0.0), (4.0, 1.0)], [(0.0, 0.0), (4.0, 2.0)],
                       [(0.0, 0.0), (4.0, 3.0)]], 3),
}


@pytest.mark.parametrize("name", sorted(SHAPES))
def test_every_shape_keeps_the_definition(name):
    rings, lines, rows = SHAPES[name]
    _run(rings, lines, rows)


# --- the example -------------------------------------------------------------

def test_square_with_three_lines_is_one_cell_walked_in_a_zigzag():
    dec, fills = _run([SQUARE], [[(0.0, 1.0), (4.0, 1.0)], [(0.0, 2.0), (4.0, 2.0)],
                                 [(0.0, 3.0), (4.0, 3.0)]], 3)
    assert len(dec.cells) == 1
    assert dec.cells[0].row_ids == [0, 1, 2]
    assert dec.portals == []
    f = fills[0]
    assert len(f.lines) == 3
    assert f.walks[FORWARD] == [(0.0, 1.0), (4.0, 1.0), (4.0, 2.0), (0.0, 2.0), (0.0, 3.0), (4.0, 3.0)]
    assert f.walks[REVERSE] == f.walks[FORWARD][::-1]
    assert f.walks[MIRRORED] == [(4.0, 1.0), (0.0, 1.0), (0.0, 2.0), (4.0, 2.0), (4.0, 3.0), (0.0, 3.0)]
    assert f.walks[MIRRORED_REVERSE] == f.walks[MIRRORED][::-1]


def test_lines_may_point_either_way():
    same = decompose_along([SQUARE], _across([1.0, 2.0, 3.0]))
    mixed = [[(-1.0, 1.0), (5.0, 1.0)], [(5.0, 2.0), (-1.0, 2.0)], [(-1.0, 3.0), (5.0, 3.0)]]
    dec = decompose_along([SQUARE], mixed)
    assert [c.rows for c in dec.cells] == [c.rows for c in same.cells]
    assert fill_along(dec)[0].walks == fill_along(same)[0].walks


def test_a_closing_point_is_dropped():
    closed = SQUARE + [SQUARE[0]]
    dec = decompose_along([closed], _across([1.0, 2.0]))
    assert dec.rings == [SQUARE]


def test_a_turn_passes_the_boundary_vertices_between_two_lines():
    dec, fills = _run([HEXAGON], _across([1.0, 2.0]), 2)
    assert dec.cells[0].sides == [([(0.0, 1.5)], [(4.0, 1.5)])]
    walk = fills[0].walks[FORWARD]
    assert walk[2] == (4.0, 1.5)
    assert len(walk) == 5


# --- how the region is cut ---------------------------------------------------

def test_the_u_branches_into_its_bar_and_two_arms():
    dec, _ = _run([U_SHAPE], _across([0.5, 1.5, 2.5]), 5)
    assert sorted(c.row_ids for c in dec.cells) == [[0], [1, 2], [1, 2]]
    bar = next(i for i, c in enumerate(dec.cells) if c.row_ids == [0])
    # The bar takes the face where the region branches: up to the arms.
    assert polygon_area(dec.cells[bar].outline) == pytest.approx(4.0)
    assert sorted((p.cell_a, p.cell_b) for p in dec.portals) == \
        sorted((bar, i) for i in range(3) if i != bar)


def test_a_hole_the_lines_cross_splits_the_cells_around_it():
    dec, _ = _run([SQUARE, HOLE], _across([0.5, 1.5, 2.5, 3.5]), 6)
    assert sorted(c.row_ids for c in dec.cells) == [[0], [1, 2], [1, 2], [3]]
    assert len(dec.portals) == 4


def test_a_hole_no_line_reaches_is_left_inside_its_cell():
    dec, _ = _run([SQUARE, SMALL_HOLE], _across([1.0, 2.0, 3.0]), 3,
                  unswept=abs(polygon_area(SMALL_HOLE)))
    assert len(dec.cells) == 1
    assert dec.cells[0].row_ids == [0, 1, 2]


def test_a_line_touching_the_boundary_is_not_cut_there():
    dec, _ = _run([NOTCH], _across([1.0, 2.0, 3.0]), 4)
    rows = [r for c in dec.cells for r in c.rows]
    touching = [r for r in rows if r[0][1] == 2.0]
    assert len(touching) == 1
    assert touching[0][0] == (0.0, 2.0) and touching[0][-1] == (4.0, 2.0)
    assert (2.0, 2.0) in touching[0]


def test_a_stretch_along_the_boundary_is_no_row():
    dec, _ = _run([SQUARE], _across([0.0, 1.0, 2.0]), 2)
    assert [c.row_ids for c in dec.cells] == [[1, 2]]


def test_a_single_line_through_a_hole_makes_cells_of_no_area():
    """Two rows, each with the region around it on both sides: each is a
    cell of its own, the row out and back, between two cells of no rows."""
    dec, fills = _run([SQUARE, HOLE], _across([2.0]), 2)
    lone = [c for c in dec.cells if c.rows]
    assert len(lone) == 2
    for c in lone:
        assert polygon_area(c.outline) == 0.0
        assert c.outline == [c.rows[0][0], c.rows[0][-1]]
    assert sum(1 for c in dec.cells if not c.rows) == 2


def test_curved_lines_stay_whole():
    dec, fills = _run([SQUARE], _wavy(3), 3)
    for line in fills[0].lines:
        assert len(line) > 2


def test_an_end_inside_is_carried_on_to_the_boundary_within_reach():
    dec, _ = _run([SQUARE], [[(0.5, 1.0), (3.5, 1.0)], [(3.6, 2.0), (0.4, 2.0)]], 2, reach=0.5)
    rows = dec.cells[0].rows
    assert (rows[0][0], rows[0][-1]) == ((0.0, 1.0), (4.0, 1.0))
    assert (rows[1][0], rows[1][-1]) == ((0.0, 2.0), (4.0, 2.0))


def test_an_island_in_a_hole_no_line_reaches_is_left_with_the_hole():
    island = [(1.5, 1.5), (2.5, 1.5), (2.5, 2.5), (1.5, 2.5)]
    dec = decompose_along([SQUARE, HOLE, island], _across([0.5]))
    assert [c.row_ids for c in dec.cells] == [[0]]
    assert polygon_area(dec.cells[0].outline) == pytest.approx(16.0)


# --- refusals ----------------------------------------------------------------

@pytest.mark.parametrize("rings,lines,kwargs,message", [
    ([[(0.0, 0.0), (1.0, 0.0), (0.0, 0.0)]], _across([0.5]), {}, r"curves\[0\] has fewer than 3"),
    ([SQUARE], [[(1.0, 1.0)]], {}, r"fill_curves\[0\] has fewer than 2"),
    ([SQUARE], [[(1.0, 1.0), (1.0, 1.0)]], {}, r"fill_curves\[0\] has fewer than 2"),
    ([SQUARE], [[(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 1.0)]], {}, r"fill_curves\[0\] is closed"),
    ([SQUARE], [[(0.5, 1.0), (3.5, 1.0)]], {}, r"fill_curves\[0\] starts inside.*reach"),
    ([SQUARE], [[(0.5, 1.0), (3.5, 1.0)]], dict(reach=0.4), r"fill_curves\[0\] starts inside.*reach"),
    ([SQUARE], [[(-1.0, 1.0), (3.5, 1.0)]], dict(reach=0.4), r"fill_curves\[0\] ends inside.*reach"),
    ([SQUARE], [[(-1.0, 1.0), (5.0, 2.0)], [(-1.0, 2.0), (5.0, 1.0)]], {},
     r"fill_curves\[0\] and fill_curves\[1\] cross inside the region"),
    ([SQUARE], [[(-1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (2.0, 3.0), (2.0, 0.5), (5.0, 0.5)]], {},
     r"fill_curves\[0\] crosses itself"),
    ([SQUARE], _across([1.0, 3.0, 2.0]), {}, "out of order"),
    ([SQUARE], _across([2.0, 1.0, 3.0]), {}, "out of order"),
    ([[(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (0.0, 4.0)], [(1.0, 1.0), (2.0, 1.0), (2.0, 3.0), (1.0, 3.0)],
      [(4.0, 1.0), (5.0, 1.0), (5.0, 3.0), (4.0, 3.0)]],
     [[(1.5, y), (4.5, y)] for y in (1.5, 2.0, 2.5)], {}, "reach no boundary"),
    ([SQUARE], _across([1.0]), dict(reach=-1.0), "reach cannot be negative"),
])
def test_bad_input_is_refused(rings, lines, kwargs, message):
    with pytest.raises(ValueError, match=message):
        decompose_along(rings, lines, **kwargs)


def test_lines_meeting_on_the_boundary_do_not_cross():
    _run([SQUARE], SHAPES["fan"][1], 3)


def test_fill_along_links_zigzag_only():
    dec = decompose_along([SQUARE], _across([1.0, 2.0]))
    fill_along(dec, link=ZIGZAG)
    with pytest.raises(ValueError, match="ZIGZAG only"):
        fill_along(dec, link=ONE_WAY)


# --- handed to plan ----------------------------------------------------------

def _check_plan(dec, fills, p):
    """Every cell with rows filled once by one of its walks; each piece
    starts where the last ended; no two travels in a row; every travel
    inside the cells."""
    todo = [c for c, f in enumerate(fills) if f.lines]
    assert sorted(c for c, _ in p.order) == todo
    for piece in p.pieces:
        if piece.kind == FILL:
            assert piece.points == list(fills[piece.cell].walks[piece.direction])
    for a, b in zip(p.pieces, p.pieces[1:]):
        assert a.points[-1] == pytest.approx(b.points[0])
        assert not (a.kind == TRAVEL and b.kind == TRAVEL)
    outlines = [c.outline for c in dec.cells]
    for piece in p.pieces:
        if piece.kind == TRAVEL:
            for a, b in zip(piece.points, piece.points[1:]):
                assert _segment_inside_union(a, b, outlines, 1e-9), (a, b)


@pytest.mark.parametrize("name", sorted(SHAPES))
def test_plan_takes_the_cells_as_they_are(name):
    rings, lines, _ = SHAPES[name]
    dec = decompose_along(rings, lines)
    fills = fill_along(dec)
    p = plan(dec, fills)
    _check_plan(dec, fills, p)
    assert p.visible_length == pytest.approx(0.0, abs=1e-9)


def test_plan_passes_cells_with_no_rows():
    dec = decompose_along([SQUARE, HOLE], _across([2.0]))
    fills = fill_along(dec)
    _check_plan(dec, fills, plan(dec, fills))


def _wavy_at(ys, amp, n=50):
    """Lines bending up and down by amp about each height in ys."""
    return [[(-0.5 + 5.0 * k / n, y + amp * math.sin(1.5 * (-0.5 + 5.0 * k / n)))
             for k in range(n + 1)] for y in ys]


@pytest.mark.parametrize("rings,lines", [
    ([SQUARE, HOLE], _wavy_at([0.5, 1.5, 2.5, 3.5], 0.3)),
    ([U_SHAPE], _wavy_at([0.5, 1.5, 2.5], 0.4)),
    ([SQUARE, HOLE], _across([2.0])),
    ([SQUARE, HOLE], _wavy_at([0.5, 1.5, 2.5, 3.5], 0.6)),
], ids=["arching-rows", "arching-arms", "no-rows", "no-area"])
def test_every_walk_end_reaches_every_entry_without_the_fallback(rings, lines, monkeypatch):
    """From each walk end to each other cell's entry, everything unfilled
    or only the goal's cell, the travel graph finds a way inside the cells:
    the corner fallback is never asked. Before the base layer it was, on
    all four: a cell whose one row arches over a hole took no straight
    link in, a cell with no rows had no nodes, and so the cells beyond
    were cut off. On the last, two cells of no area lie on a row from the
    hole to the outer boundary, and the portals on either side of each
    meet at that row's midpoint: they must be joined there."""
    dec = decompose_along(rings, lines)
    fills = fill_along(dec)
    router = _Router(dec, fills, 1e-9)

    def fallback(*args):
        raise AssertionError("corner fallback asked")

    monkeypatch.setattr(router, "_corner_route", fallback)
    outlines = [c.outline for c in dec.cells]
    n = len(dec.cells)
    asked = 0
    for a in range(n):
        for b in range(n):
            if a == b or not fills[a].lines or not fills[b].lines:
                continue
            for e in {w[-1] for w in fills[a].walks}:
                for g in {w[0] for w in fills[b].walks}:
                    for hidden in (frozenset(range(n)), frozenset([b])):
                        _, path = router.route(e, [g], hidden)[0]
                        assert path[0] == e and path[-1] == g
                        for p, q in zip(path, path[1:]):
                            assert _segment_inside_union(p, q, outlines, 1e-9), (p, q)
                        asked += 1
    assert asked > 0


def test_plan_from_a_given_start():
    dec = decompose_along([U_SHAPE], _across([0.5, 1.5, 2.5]))
    fills = fill_along(dec)
    p = plan(dec, fills, start=(0.5, 2.9))
    _check_plan(dec, fills, p)
    assert p.pieces[0].points[0] == (0.5, 2.9)
