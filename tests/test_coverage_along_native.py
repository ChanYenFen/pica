"""The C++ coverage along given fill lines against coverage_along.py, the
reference.

The port must give what the Python gives for the same input: the same cells
(outline, rows, row ids, sides), the same portals and their paths, the same
fills, the same plan and plan outside, and the same message when it refuses.
"""

import math
import os
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "src"))
sys.path.insert(0, _HERE)

from pica_core.coverage_along import decompose_along, fill_along
from pica_core.coverage_path import plan, plan_outside
from pica_core.geometry_utils import (hatch_along_native, plan_coverage_along_native,
                                      plan_coverage_outside_along_native)

from test_coverage_along import (HOLE, SHAPES, SMALL_HOLE, SQUARE, U_SHAPE, _across, _check,
                                 _check_plan, _wavy, _wavy_at)
import test_coverage_outside as outside
from test_coverage_native import _close, _same_points


def _round(n=120, r=10.0, c=(0.0, 0.0)):
    return [(c[0] + r * math.cos(2 * math.pi * k / n), c[1] + r * math.sin(2 * math.pi * k / n))
            for k in range(n)]


def _bent_lines(count, y0, y1, x0=-11.0, x1=11.0, n=40):
    step = (y1 - y0) / (count + 1)
    return [[(x0 + (x1 - x0) * k / n, y0 + step * (i + 1) + 0.2 * math.sin(0.7 * (x0 + (x1 - x0) * k / n)))
             for k in range(n + 1)] for i in range(count)]


ISLAND = [(1.5, 1.5), (2.5, 1.5), (2.5, 2.5), (1.5, 2.5)]

# Name -> (rings, fill_curves, kwargs): the Python tests' shapes and the
# cases they single out, and a round region with two round holes.
CASES = {name: (rings, lines, {}) for name, (rings, lines, _) in SHAPES.items()}
CASES.update({
    "small-hole": ([SQUARE, SMALL_HOLE], _across([1.0, 2.0, 3.0]), {}),
    "one-line-through-hole": ([SQUARE, HOLE], _across([2.0]), {}),
    "along-the-boundary": ([SQUARE], _across([0.0, 1.0, 2.0]), {}),
    "reach": ([SQUARE], [[(0.5, 1.0), (3.5, 1.0)], [(3.6, 2.0), (0.4, 2.0)]], {"reach": 0.5}),
    "island-unreached": ([SQUARE, HOLE, ISLAND], _across([0.5]), {}),
    "wavy-fine": ([SQUARE], _wavy(3, n=200), {}),
    "round-holes": ([_round(), _round(24, 2.5, (-4.0, 1.0)), _round(24, 2.0, (4.0, -2.0))],
                    _bent_lines(39, -10.0, 10.0), {}),
    # The base layer's cases: rows arching over a hole, and cells of no area.
    "arching-rows": ([SQUARE, HOLE], _wavy_at([0.5, 1.5, 2.5, 3.5], 0.3), {}),
    "arching-arms": ([U_SHAPE], _wavy_at([0.5, 1.5, 2.5], 0.4), {}),
    "no-area": ([SQUARE, HOLE], _wavy_at([0.5, 1.5, 2.5, 3.5], 0.6), {}),
})


def _same_dec(dec, got):
    assert got.angle is None
    assert len(got.cells) == len(dec.cells)
    for a, b in zip(dec.cells, got.cells):
        _same_points(a.outline, b.outline)
        assert len(a.rows) == len(b.rows)
        for ra, rb in zip(a.rows, b.rows):
            _same_points(ra, rb)
        assert a.row_ids == b.row_ids
        assert len(a.sides) == len(b.sides)
        for sa, sb in zip(a.sides, b.sides):
            _same_points(sa[0], sb[0])
            _same_points(sa[1], sb[1])
    assert len(got.portals) == len(dec.portals)
    for p, q in zip(dec.portals, got.portals):
        assert (p.cell_a, p.cell_b) == (q.cell_a, q.cell_b)
        _same_points(p.path, q.path)
        assert _close(p.p0, q.p0) and _close(p.p1, q.p1)
    assert got.rings == dec.rings


def _same_fills(fills, got):
    assert len(got) == len(fills)
    for f, g in zip(fills, got):
        assert len(f.lines) == len(g.lines)
        for a, b in zip(f.lines, g.lines):
            _same_points(a, b)
        for d in range(4):
            _same_points(f.walks[d], g.walks[d])


def _same_plan(ref, got):
    assert got.order == ref.order
    assert got.parts == ref.parts
    assert len(got.pieces) == len(ref.pieces)
    for a, b in zip(ref.pieces, got.pieces):
        assert a.kind == b.kind
        _same_points(a.points, b.points)
        assert a.visible == pytest.approx(b.visible, abs=1e-9)
        assert len(a.visible_parts) == len(b.visible_parts)
        for pa, pb in zip(a.visible_parts, b.visible_parts):
            _same_points(pa, pb)


@pytest.mark.parametrize("name", sorted(CASES))
def test_hatch_along_matches_python(name):
    rings, lines, kw = CASES[name]
    dec = decompose_along(rings, lines, **kw)
    fills = fill_along(dec)
    got_dec, got_fills = hatch_along_native(rings, lines, **kw)
    _same_dec(dec, got_dec)
    _same_fills(fills, got_fills)


def _in_a_cell(dec, p):
    from pica_core.coverage_path import _in_closed_polygon
    return any(c.rows and _in_closed_polygon(p, c.outline, 1e-9) for c in dec.cells)


@pytest.mark.parametrize("kicks", [0, 5])
@pytest.mark.parametrize("name", sorted(CASES))
def test_plan_along_matches_python(name, kicks):
    """Same order, same pieces: plan gets the same cells and portals, and
    the port replays it step for step."""
    rings, lines, kw = CASES[name]
    for start in (None, (0.1, 1.1), (-3.0, -4.0)):
        dec = decompose_along(rings, lines, **kw)
        fills = fill_along(dec)
        if start is not None and not _in_a_cell(dec, start):
            continue
        ref = plan(dec, fills, start=start, kicks=kicks)
        got_dec, got_fills, got = plan_coverage_along_native(rings, lines, start=start, kicks=kicks, **kw)
        _same_dec(dec, got_dec)
        _same_fills(fills, got_fills)
        _check_plan(dec, fills, got)
        _same_plan(ref, got)


def _outside_both(rings, lines, clearance, extend=0.0, start=outside.START, kicks=0, **kw):
    """Python's plan_outside and the port's, or the message both raise."""
    try:
        dec = decompose_along(rings, lines, **kw)
        fills = fill_along(dec)
        ref = plan_outside(dec, fills, clearance, extend_angle=extend, start=start, kicks=kicks)
    except ValueError as e:
        with pytest.raises(ValueError) as got:
            plan_coverage_outside_along_native(rings, lines, clearance, extend_angle=extend,
                                               start=start, kicks=kicks, **kw)
        assert str(got.value) == str(e)
        return None
    got_dec, got_fills, got = plan_coverage_outside_along_native(
        rings, lines, clearance, extend_angle=extend, start=start, kicks=kicks, **kw)
    _same_dec(dec, got_dec)
    _same_fills(fills, got_fills)
    _same_plan(ref, got)
    return dec, fills, got


@pytest.mark.parametrize("name", ["one-line-through-hole", "no-area"])
def test_visible_parts_match_python_where_travel_shows(name):
    """Most plans show nothing, so their parts are empty. Here some travel
    shows, across cells with no rows, and Python's router costs the
    native plan's own travels."""
    from pica_core.coverage_path import FILL, _Router
    rings, lines, kw = CASES[name]
    _, _, got = plan_coverage_along_native(rings, lines, **kw)
    assert got.visible_length > 0.0
    dec = decompose_along(rings, lines, **kw)
    fills = fill_along(dec)
    router = _Router(dec, fills, 1e-9)
    left = set(c for c, _ in got.order)
    for piece in got.pieces:
        if piece.kind == FILL:
            left.discard(piece.cell)
            continue
        hidden = frozenset(left)
        want = router.visible_parts(piece.points, hidden)
        assert len(piece.visible_parts) == len(want)
        for a, b in zip(piece.visible_parts, want):
            _same_points(a, b)
        total = sum(math.dist(p, q) for part in piece.visible_parts for p, q in zip(part, part[1:]))
        assert total == pytest.approx(piece.visible, abs=1e-9)


@pytest.mark.parametrize("extend", [0.0, 0.3, -0.3])
@pytest.mark.parametrize("name", sorted(CASES))
def test_plan_outside_along_matches_python(name, extend):
    rings, lines, kw = CASES[name]
    start = (-12.0, -12.0) if name == "round-holes" else outside.START
    found = _outside_both(rings, lines, 0.2, extend=extend, start=start, **kw)
    assert found is not None
    dec, fills, got = found
    outside._check(rings, dec, fills, got, 0.2, start, extend)


@pytest.mark.parametrize("name", ["hole", "u", "wavy", "round-holes"])
def test_plan_outside_along_kicks_match_python(name):
    rings, lines, kw = CASES[name]
    start = (-12.0, -12.0) if name == "round-holes" else outside.START
    _outside_both(rings, lines, 0.2, start=start, kicks=5, **kw)


@pytest.mark.parametrize("clearance", [0.6, 1.0, 1.5])
def test_plan_outside_along_matches_python_at_wide_clearance(clearance):
    """Wide enough that some leads must turn, or no order works: both sides
    give the same plan or the same refusal."""
    rings, lines, _ = CASES["round-holes"]
    _outside_both(rings, lines, clearance, start=(-12.0, -12.0))


@pytest.mark.parametrize("rings,lines,kwargs", [
    ([[(0.0, 0.0), (1.0, 0.0), (0.0, 0.0)]], _across([0.5]), {}),
    ([SQUARE], [[(1.0, 1.0)]], {}),
    ([SQUARE], [[(1.0, 1.0), (1.0, 1.0)]], {}),
    ([SQUARE], [[(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 1.0)]], {}),
    ([SQUARE], [[(0.5, 1.0), (3.5, 1.0)]], {}),
    ([SQUARE], [[(0.5, 1.0), (3.5, 1.0)]], dict(reach=0.4)),
    ([SQUARE], [[(-1.0, 1.0), (3.5, 1.0)]], dict(reach=0.4)),
    ([SQUARE, HOLE, ISLAND], [[(1.6, 2.0), (2.4, 2.0)]], {}),
    ([SQUARE], [[(-1.0, 1.0), (5.0, 2.0)], [(-1.0, 2.0), (5.0, 1.0)]], {}),
    ([SQUARE], [[(-1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (2.0, 3.0), (2.0, 0.5), (5.0, 0.5)]], {}),
    ([SQUARE], _across([1.0, 3.0, 2.0]), {}),
    ([SQUARE], _across([2.0, 1.0, 3.0]), {}),
    ([SQUARE, HOLE], [[(-1.0, 2.0), (1.5, 2.0)], [(2.5, 2.0), (5.0, 2.0)]], {}),
    ([[(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (0.0, 4.0)], [(1.0, 1.0), (2.0, 1.0), (2.0, 3.0), (1.0, 3.0)],
      [(4.0, 1.0), (5.0, 1.0), (5.0, 3.0), (4.0, 3.0)]],
     [[(1.5, y), (4.5, y)] for y in (1.5, 2.0, 2.5)], {}),
    ([SQUARE, HOLE, ISLAND], [[(1.2, 2.0), (2.8, 2.0)]], {}),
    ([SQUARE], _across([1.0]), dict(reach=-1.0)),
    ([SQUARE], _across([1.0]), dict(tol=-1.0)),
], ids=["curve-short", "line-short", "line-one-point", "line-closed", "inside", "inside-reach",
        "ends-inside", "never-reaching", "cross", "cross-itself", "order-face", "order-face-2",
        "order-sides", "no-boundary", "in-hole", "reach", "tol"])
def test_native_refuses_as_python_does(rings, lines, kwargs):
    """Word for word: the port sends back where, and the message is
    coverage_along's own."""
    with pytest.raises(ValueError) as ref:
        decompose_along(rings, lines, **kwargs)
    for call in (lambda: hatch_along_native(rings, lines, **kwargs),
                 lambda: plan_coverage_along_native(rings, lines, **kwargs),
                 lambda: plan_coverage_outside_along_native(rings, lines, 0.2, **kwargs)):
        with pytest.raises(ValueError) as got:
            call()
        assert str(got.value) == str(ref.value)


def test_native_plan_outside_along_refuses_what_python_refuses():
    for kwargs in (dict(clearance=0.0), dict(extend=0.5 * math.pi), dict(kicks=-1),
                   dict(start=(2.0, 0.5))):
        args = dict(clearance=0.2)
        args.update(kwargs)
        assert _outside_both([SQUARE, HOLE], _across([0.5, 1.5, 2.5, 3.5]), **args) is None


def test_native_plan_along_refuses_negative_kicks():
    with pytest.raises(ValueError, match="kicks"):
        plan_coverage_along_native([SQUARE], _across([1.0, 2.0]), kicks=-1)


def test_native_plan_outside_along_needs_a_start():
    with pytest.raises(ValueError, match="start must be a point"):
        plan_coverage_outside_along_native([SQUARE], _across([1.0]), 0.2, start=None)


def test_native_passes_the_python_checks():
    """The port's own output keeps decompose_along's definition."""
    for name, (rings, lines, rows) in SHAPES.items():
        dec, fills = hatch_along_native(rings, lines)
        _check(rings, lines, dec, fills, rows)
