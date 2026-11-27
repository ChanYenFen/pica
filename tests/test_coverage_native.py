"""The C++ coverage path against the pure-Python one, the reference.

Each native stage must give what coverage_path.py gives for the same input:
the same cells, the same fill lines, the same four walks of each cell, to
within rounding. Shapes are the Python tests' own plus a few that stress the
fill: a bent side the one-way join has to go round, a sawtooth, sweep angles
that put no vertex on a grid line.
"""

import math
import os
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "src"))
sys.path.insert(0, _HERE)

from pica_core.coverage_path import ONE_WAY, ONE_WAY_SEAMS, ZIGZAG, hatch_region
from pica_core.geometry_utils import hatch_region_native
from test_coverage_path import BENT, COMB, _legs, DIAMOND, HOLE, HOURGLASS, NOTCH, SQUARE, U_SHAPE, _holes_row

SAWTOOTH = [(0.0, 0.0), (6.0, 0.0), (6.0, 3.0), (5.0, 2.0), (4.0, 3.0), (3.0, 2.0),
            (2.0, 3.0), (1.0, 2.0), (0.0, 3.0)]

SHAPES = {
    "square": [SQUARE],
    "donut": [SQUARE, HOLE],
    "u": [U_SHAPE],
    "comb": [COMB],
    "hourglass": [HOURGLASS],
    "diamond": [DIAMOND],
    "bent": [BENT],
    "legs-low": _legs(-54.55),
    "legs-high": _legs(-54.45),
    "sawtooth": [SAWTOOTH],
    "holes3": _holes_row(3),
    "closed-ring": [SQUARE + [SQUARE[0]], HOLE],
}


def _close(a, b, tol=1e-9):
    return math.dist(a, b) <= tol


def _same_points(ps, qs):
    assert len(ps) == len(qs)
    for p, q in zip(ps, qs):
        assert _close(p, q), (p, q)


@pytest.mark.parametrize("link", [ZIGZAG, ONE_WAY, ONE_WAY_SEAMS], ids=["zigzag", "one_way", "seams"])
@pytest.mark.parametrize("angle", [0.0, 0.5, math.pi / 2, 2.0])
@pytest.mark.parametrize("name", sorted(SHAPES))
def test_hatch_region_matches_python(name, angle, link):
    rings = SHAPES[name]
    for spacing, phase in ((0.3, 0.1), (1.0, 0.0), (0.25, 0.05)):
        dec, fills = hatch_region(rings, spacing, angle=angle, phase=phase, link=link)
        outlines, nfills = hatch_region_native(rings, spacing, angle=angle, phase=phase, link=link)
        assert len(outlines) == len(dec.cells)
        for cell, outline in zip(dec.cells, outlines):
            _same_points(cell.outline, outline)
        assert len(nfills) == len(fills)
        for f, g in zip(fills, nfills):
            assert len(f.lines) == len(g.lines)
            for (a0, a1), (b0, b1) in zip(f.lines, g.lines):
                assert _close(a0, b0) and _close(a1, b1)
            for d in range(4):
                _same_points(f.walks[d], g.walks[d])


@pytest.mark.parametrize("rings,kwargs,message", [
    ([SQUARE], {"spacing": 0.0}, "spacing"),
    ([SQUARE], {"spacing": 1.0, "link": 3}, "link"),
    ([SQUARE], {"spacing": 1.0, "tol": -1.0}, "tol"),
    ([[(0.0, 0.0), (1.0, 0.0)]], {"spacing": 1.0}, "three distinct"),
    ([[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]], {"spacing": 1.0}, "no height"),
], ids=["spacing", "link", "tol", "short-ring", "flat"])
def test_native_refuses_what_python_refuses(rings, kwargs, message):
    with pytest.raises(ValueError, match=message):
        hatch_region(rings, **kwargs)
    with pytest.raises(ValueError, match=message):
        hatch_region_native(rings, **kwargs)


# --- the plan ----------------------------------------------------------------

from pica_core.coverage_path import _Router, decompose, fill_cells, plan
from pica_core.geometry_utils import plan_coverage_native
from test_coverage_path import _check_plan, _cost_close, _order_cost

PLAN_SHAPES = ["square", "donut", "u", "comb", "hourglass", "bent", "sawtooth", "holes3",
               "legs-low", "legs-high"]


@pytest.mark.parametrize("link", [ZIGZAG, ONE_WAY, ONE_WAY_SEAMS], ids=["zigzag", "one_way", "seams"])
@pytest.mark.parametrize("angle", [0.0, 0.5])
@pytest.mark.parametrize("name", PLAN_SHAPES)
def test_plan_matches_python(name, angle, link):
    """Same order, same walks, same pieces: the port replays the reference
    step for step, ties included."""
    rings = SHAPES[name]
    for start in (None, (0.1, 0.1)):
        dec = decompose(rings, angle=angle)
        fills = fill_cells(dec, 0.3, phase=0.1, link=link)
        if start is not None and not any(_inside(c.outline, start) for c in dec.cells):
            continue
        ref = plan(dec, fills, start=start)
        _, _, got = plan_coverage_native(rings, 0.3, angle=angle, phase=0.1, link=link, start=start)
        _check_plan(dec, fills, got)
        assert got.order == ref.order
        assert len(got.pieces) == len(ref.pieces)
        for a, b in zip(got.pieces, ref.pieces):
            assert a.kind == b.kind
            _same_points(a.points, b.points)
            assert a.visible == pytest.approx(b.visible, abs=1e-9)
            assert len(a.visible_parts) == len(b.visible_parts)
            for pa, pb in zip(a.visible_parts, b.visible_parts):
                _same_points(pa, pb)


@pytest.mark.parametrize("name", ["comb", "holes3", "sawtooth"])
def test_kicks_match_python(name):
    """The kicks draw the same random cuts as Python's random.Random(0)."""
    rings = SHAPES[name]
    dec = decompose(rings, angle=0.5)
    fills = fill_cells(dec, 0.3, phase=0.1)
    ref = plan(dec, fills, kicks=5)
    _, _, got = plan_coverage_native(rings, 0.3, angle=0.5, phase=0.1, kicks=5)
    assert got.order == ref.order
    router = _Router(dec, fills, 1e-9)
    assert _cost_close(_order_cost(router, fills, [c for c, _ in got.order], [d for _, d in got.order]),
                       _order_cost(router, fills, [c for c, _ in ref.order], [d for _, d in ref.order]))


@pytest.mark.parametrize("link", [ZIGZAG, ONE_WAY, ONE_WAY_SEAMS], ids=["zigzag", "one_way", "seams"])
def test_plan_matches_python_with_a_line_on_two_portals(link):
    """A grid line on two portals: the port links the same way."""
    dec = decompose([NOTCH])
    fills = fill_cells(dec, 0.5, link=link)
    ref = plan(dec, fills)
    _, _, got = plan_coverage_native([NOTCH], 0.5, link=link)
    _check_plan(dec, fills, got)
    assert got.order == ref.order
    assert len(got.pieces) == len(ref.pieces)
    for a, b in zip(got.pieces, ref.pieces):
        assert a.kind == b.kind
        _same_points(a.points, b.points)
        assert a.visible == pytest.approx(b.visible, abs=1e-9)


def test_native_plan_refuses_negative_kicks():
    with pytest.raises(ValueError, match="kicks"):
        plan_coverage_native([SQUARE], 1.0, kicks=-1)


def _toothed_band(m):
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


def test_visible_parts_match_python_where_travel_shows():
    """The plans above show nothing, so their parts are empty. Here some
    travel shows (a toothed band across the teeth: 17 cells), and Python's
    router costs the native plan's own travels."""
    from pica_core.coverage_path import FILL
    rings = _toothed_band(4)
    _, _, got = plan_coverage_native(rings, 0.45, angle=1.1, phase=0.1, link=ZIGZAG)
    assert got.visible_length > 0.0
    dec = decompose(rings, angle=1.1)
    fills = fill_cells(dec, 0.45, phase=0.1, link=ZIGZAG)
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


def test_native_plan_refuses_two_pieces():
    far = [(x + 20.0, y) for x, y in COMB]
    with pytest.raises(ValueError, match="another piece"):
        plan_coverage_native([COMB, far], 0.3, phase=0.1)


def _inside(ring, p):
    from pica_core.coverage_path import _in_closed_polygon
    return _in_closed_polygon(p, ring, 1e-9)


def _shortest_step(points):
    return min((math.dist(a, b) for a, b in zip(points, points[1:])), default=math.inf)


@pytest.mark.parametrize("link", [ZIGZAG, ONE_WAY, ONE_WAY_SEAMS], ids=["zigzag", "one_way", "seams"])
@pytest.mark.parametrize("angle", [0.0, 0.5])
@pytest.mark.parametrize("name", sorted(SHAPES) + ["notch"])
def test_no_step_of_no_length(name, angle, link):
    """No walk, piece or path has a step of no length, in Python or the
    port: Rhino calls such a polyline invalid."""
    rings = [NOTCH] if name == "notch" else SHAPES[name]
    spacing, phase = (0.5, 0.0) if name == "notch" else (0.3, 0.1)
    dec = decompose(rings, angle=angle)
    fills = fill_cells(dec, spacing, phase=phase, link=link)
    _, native_fills, got = plan_coverage_native(rings, spacing, angle=angle, phase=phase, link=link)
    for f in list(fills) + list(native_fills):
        for walk in f.walks:
            assert _shortest_step(walk) > 1e-9
    for p in (plan(dec, fills), got):
        for piece in p.pieces:
            assert len(piece.points) >= 2
            assert _shortest_step(piece.points) > 1e-9, (piece.kind, piece.points)
        assert _shortest_step(p.path) > 1e-9


# --- the plan outside ----------------------------------------------------------

from pica_core.coverage_path import plan_outside
from pica_core.geometry_utils import plan_coverage_outside_native
import test_coverage_outside as outside


def _outside_both(rings, spacing, phase, clearance, angle=0.0, link=ZIGZAG, extend=0.0,
                  start=outside.START, kicks=0):
    """Python's plan and the port's for the same input, or the message both
    raise: they must agree on which."""
    try:
        dec = decompose(rings, angle=angle)
        fills = fill_cells(dec, spacing, phase=phase, link=link, grid_only=True)
        ref = plan_outside(dec, fills, clearance, extend_angle=extend, start=start, kicks=kicks)
    except ValueError as e:
        with pytest.raises(ValueError) as got:
            plan_coverage_outside_native(rings, spacing, clearance, angle=angle, phase=phase,
                                         link=link, extend_angle=extend, start=start, kicks=kicks)
        assert str(got.value) == str(e)
        return None
    _, nfills, got = plan_coverage_outside_native(rings, spacing, clearance, angle=angle,
                                                  phase=phase, link=link, extend_angle=extend,
                                                  start=start, kicks=kicks)
    assert len(nfills) == len(fills)
    assert got.order == ref.order
    assert got.parts == ref.parts
    assert len(got.pieces) == len(ref.pieces)
    for a, b in zip(got.pieces, ref.pieces):
        assert a.kind == b.kind
        _same_points(a.points, b.points)
    return dec, fills, got


@pytest.mark.parametrize("extend", [0.0, math.radians(30.0)], ids=["straight", "turned"])
@pytest.mark.parametrize("angle", [0.0, 0.5])
@pytest.mark.parametrize("name", sorted(outside.SHAPES))
def test_plan_outside_matches_python(name, angle, extend):
    """Same order, same parts, same pieces, leads and the way round
    included: the port replays the reference step for step."""
    rings, spacing, phase = outside.SHAPES[name]
    found = _outside_both(rings, spacing, phase, outside.CL, angle=angle, extend=extend)
    assert found is not None
    dec, fills, got = found
    outside._check(rings, dec, fills, got, outside.CL, outside.START, extend)


@pytest.mark.parametrize("name", ["comb", "holes3", "round-holes"])
def test_plan_outside_matches_python_one_way(name):
    rings, spacing, phase = outside.SHAPES[name]
    _outside_both(rings, spacing, phase, outside.CL, angle=0.5, link=ONE_WAY,
                  extend=math.radians(30.0))


@pytest.mark.parametrize("rings,spacing,phase,clearance,parts", [
    (outside.ISLAND, 0.5, 0.25, 0.4, 2),
    (outside.TWIN, 0.5, 0.25, outside.CL, 2),
    (outside.ISLAND, 0.4, 0.2, 0.4, 0),
], ids=["island-split", "twin-split", "island-odd"])
def test_plan_outside_splits_as_python_does(rings, spacing, phase, clearance, parts):
    dec, fills, got = _outside_both(rings, spacing, phase, clearance)
    assert len(got.parts) == parts


@pytest.mark.parametrize("clearance", [1.0, 3.0])
def test_plan_outside_matches_python_at_sharp_tips(clearance):
    _outside_both(outside.TEARDROPS, 2.5, 0.2, clearance)


@pytest.mark.parametrize("name", ["comb", "holes3", "round-holes"])
def test_plan_outside_kicks_match_python(name):
    rings, spacing, phase = outside.SHAPES[name]
    _outside_both(rings, spacing, phase, outside.CL, angle=0.5, kicks=5)


@pytest.mark.parametrize("kwargs,message", [
    (dict(clearance=0.0), "clearance must be greater than 0"),
    (dict(extend=0.5 * math.pi), "extend_angle"),
    (dict(kicks=-1), "kicks cannot be negative"),
    (dict(start=(2.0, 0.5)), "start must lie outside the region"),
    (dict(start=(2.0, 2.0)), "start must lie outside the region"),
    (dict(start=(-0.1, 2.0)), "start must lie outside the region"),
    (dict(link=ONE_WAY_SEAMS), "grid_only refuses"),
    (dict(clearance=1.2, phase=0.1, spacing=0.4), "none joins"),
    (dict(rings=outside.TWIN, clearance=1.2), "the cell at .* works"),
], ids=["clearance", "extend", "kicks", "start-inside", "start-in-hole", "start-near", "seams",
        "shut", "unreachable"])
def test_native_plan_outside_refuses_what_python_refuses(kwargs, message):
    args = dict(rings=[SQUARE, HOLE], spacing=0.5, phase=0.25, clearance=outside.CL)
    args.update(kwargs)
    assert _outside_both(**args) is None
    with pytest.raises(ValueError, match=message):
        plan_coverage_outside_native(args["rings"], args["spacing"], args["clearance"],
                                     phase=args["phase"], link=args.get("link", ZIGZAG),
                                     extend_angle=args.get("extend", 0.0),
                                     start=args.get("start", outside.START),
                                     kicks=args.get("kicks", 0))


def test_native_plan_outside_needs_a_start():
    with pytest.raises(ValueError, match="start must be a point"):
        plan_coverage_outside_native([SQUARE], 0.5, outside.CL, start=None)
