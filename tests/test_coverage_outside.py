"""Tests for coverage_path.plan_outside: every travel outside the region.

What the plan promises, checked from the definition rather than through
the router: every cell with a line filled once; every travel leaves its
walk along the walk's last line (turned by the extend angle at most) and
reaches its entry along the first, neither lead entering the region; the
rest of the travel keeps the clearance from every edge; holes are used only
as often as the best order needs.
"""

import itertools
import math
import os
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "src"))
sys.path.insert(0, _HERE)

from pica_core.coverage_path import (
    FILL,
    LEAD_STEP,
    ONE_WAY,
    ONE_WAY_SEAMS,
    TRAVEL,
    ZIGZAG,
    _OutsideRouter,
    _improve,
    _seed_outside,
    _split_fill,
    decompose,
    fill_cells,
    plan_outside,
)
from test_coverage_path import COMB, HOLE, SQUARE, U_SHAPE, _band, _holes_row

START = (-8.0, -8.0)
CL = 0.25


def _circle(cx, cy, r, n):
    return [(cx + r * math.cos(2 * math.pi * k / n), cy + r * math.sin(2 * math.pi * k / n))
            for k in range(n)]


def _round_holes():
    """A disc with three round holes: lines near a hole's top or bottom
    cross it on chords too short to get clear straight."""
    return [_circle(0.0, 0.0, 5.0, 64), _circle(-2.2, 0.3, 1.1, 31),
            _circle(1.0, 2.0, 0.9, 31), _circle(1.6, -1.8, 1.2, 31)]


SHAPES = {
    "square": ([SQUARE], 0.5, 0.25),
    "donut-odd": ([SQUARE, HOLE], 0.4, 0.1),
    "donut-even": ([SQUARE, HOLE], 0.5, 0.25),
    "comb": ([COMB], 0.3, 0.1),
    "u": ([U_SHAPE], 0.3, 0.05),
    "holes3": (_holes_row(3), 0.3, 0.05),
    "band": (_band(3), 0.3, 0.1),
    "round-holes": (_round_holes(), 0.4, 0.1),
}


def _setup(name, angle=0.0, link=ZIGZAG):
    rings, spacing, phase = SHAPES[name]
    dec = decompose(rings, angle=angle)
    fills = fill_cells(dec, spacing, phase=phase, link=link, grid_only=True)
    return rings, dec, fills


def _edges(rings):
    return [(r[i], r[(i + 1) % len(r)]) for r in rings for i in range(len(r))]


def _point_segment(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    L2 = dx * dx + dy * dy
    t = 0.0 if L2 == 0.0 else min(max(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2, 0.0), 1.0)
    return math.dist(p, (a[0] + t * dx, a[1] + t * dy))


def _cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def _segment_distance(a, b, c, d):
    """Exact distance between segments ab and cd."""
    d1, d2, d3, d4 = _cross(a, b, c), _cross(a, b, d), _cross(c, d, a), _cross(c, d, b)
    if d1 * d2 < 0.0 and d3 * d4 < 0.0:
        return 0.0
    return min(_point_segment(a, c, d), _point_segment(b, c, d),
               _point_segment(c, a, b), _point_segment(d, a, b))


def _strictly_inside(p, rings, tol=1e-9):
    if any(_point_segment(p, a, b) <= tol for a, b in _edges(rings)):
        return False
    inside = False
    for ring in rings:
        n = len(ring)
        for i in range(n):
            (x0, y0), (x1, y1) = ring[i], ring[(i + 1) % n]
            if (y0 > p[1]) != (y1 > p[1]):
                if p[0] < x0 + (p[1] - y0) * (x1 - x0) / (y1 - y0):
                    inside = not inside
    return inside


def _enters(a, b, rings, samples=400):
    return any(_strictly_inside((a[0] + (k + 0.5) / samples * (b[0] - a[0]),
                                 a[1] + (k + 0.5) / samples * (b[1] - a[1])), rings)
               for k in range(samples))


def _in_a_hole(p, rings):
    return any(_strictly_inside(p, [r]) for r in rings)


def _check(rings, dec, fills, plan, clearance, start, extend=0.0):
    """Everything plan_outside promises, from the definition."""
    todo = [c for c in range(len(dec.cells)) if fills[c].lines]
    filled = [pc.cell for pc in plan.pieces if pc.kind == FILL]
    assert [(pc.cell, pc.direction) for pc in plan.pieces if pc.kind == FILL] == plan.order
    # Every cell once, whole or in parts that share its lines out.
    whole = [c for c in filled if c not in plan.parts]
    assert len(whole) == len(set(whole))
    lines = {c: list(range(len(fills[c].lines))) for c in whole}
    for c in filled:
        if c in plan.parts:
            cell, first, count = plan.parts[c]
            lines.setdefault(cell, []).extend(range(first, first + count))
    assert sorted(lines) == todo
    for c, got in lines.items():
        assert sorted(got) == list(range(len(fills[c].lines)))
    for pc in plan.pieces:
        if pc.kind == FILL and pc.cell not in plan.parts:
            assert pc.points == list(fills[pc.cell].walks[pc.direction])
    assert plan.pieces[0].kind == TRAVEL and plan.pieces[0].points[0] == start
    for a, b in zip(plan.pieces, plan.pieces[1:]):
        assert a.points[-1] == b.points[0]
        assert not (a.kind == TRAVEL and b.kind == TRAVEL)
    edges = _edges(rings)
    holes = 0
    for k, pc in enumerate(plan.pieces):
        if pc.kind != TRAVEL:
            continue
        pts = pc.points
        nxt = plan.pieces[k + 1].points
        leads = [(pts[-1], pts[-2], nxt[1])]       # lead in: end, its outer end, the line's next point
        if k > 0:
            prv = plan.pieces[k - 1].points
            leads.append((pts[0], pts[1], prv[-2]))  # lead out
        for end, outer, inner in leads:
            assert not _enters(end, outer, rings), (end, outer)
            assert min(_point_segment(outer, a, b) for a, b in edges) >= clearance - 1e-9
            # Along the line on, turned short of turning back.
            u = (end[0] - inner[0], end[1] - inner[1])
            w = (outer[0] - end[0], outer[1] - end[1])
            cos = (u[0] * w[0] + u[1] * w[1]) / (math.hypot(*u) * math.hypot(*w))
            turn = math.acos(max(-1.0, min(1.0, cos)))
            assert turn < math.pi
            steps = turn / LEAD_STEP
            assert (turn == pytest.approx(abs(extend), abs=1e-9)
                    or steps == pytest.approx(round(steps), abs=1e-6)), turn
        body = pts[:-1] if k == 0 else pts[1:-1]
        for a, b in zip(body, body[1:]):
            assert min(_segment_distance(a, b, c, d) for c, d in edges) >= clearance - 1e-9, (a, b)
        if k > 0:
            holes += _in_a_hole(pts[1], rings)
    return holes


# --- arguments ---------------------------------------------------------------

@pytest.mark.parametrize("kwargs,message", [
    (dict(clearance=0.0), "clearance must be greater than 0"),
    (dict(clearance=-1.0), "clearance must be greater than 0"),
    (dict(extend_angle=0.5 * math.pi), "extend_angle"),
    (dict(extend_angle=-0.5 * math.pi), "extend_angle"),
    (dict(kicks=-1), "kicks cannot be negative"),
    (dict(start=None), "start must be a point"),
    (dict(start=(2.0, 0.5)), "start must lie outside the region"),   # inside
    (dict(start=(2.0, 2.0)), "start must lie outside the region"),   # in the hole
    (dict(start=(-0.1, 2.0)), "start must lie outside the region"),  # nearer than the clearance
])
def test_bad_arguments_are_refused(kwargs, message):
    rings, dec, fills = _setup("donut-even")
    args = dict(clearance=CL, start=START)
    args.update(kwargs)
    with pytest.raises(ValueError, match=message):
        plan_outside(dec, fills, **args)


def test_grid_only_lays_every_line_on_the_grid():
    """Without it a cell too thin for a grid line gets one through its
    middle, off the grid; with it that cell gets none."""
    # A hole 0.2 high between the grid lines at 1.25 and 1.75: the cells
    # beside it catch none.
    rings = [SQUARE, [(1.0, 1.3), (3.0, 1.3), (3.0, 1.5), (1.0, 1.5)]]
    spacing, phase = 0.5, 0.25
    dec = decompose(rings)
    loose = fill_cells(dec, spacing, phase=phase)
    strict = fill_cells(dec, spacing, phase=phase, grid_only=True)

    def off_grid(fills):
        out = 0
        for f in fills:
            for (a, _) in f.lines:
                k = (a[1] - phase) / spacing
                out += abs(k - round(k)) > 1e-9
        return out

    assert off_grid(loose) > 0
    assert off_grid(strict) == 0
    assert sum(1 for f in strict if not f.lines) > 0
    with pytest.raises(ValueError, match="grid_only"):
        fill_cells(dec, spacing, phase=phase, link=ONE_WAY_SEAMS, grid_only=True)


# --- the travel --------------------------------------------------------------

@pytest.mark.parametrize("name", sorted(SHAPES))
@pytest.mark.parametrize("extend", [0.0, math.radians(30.0)])
@pytest.mark.parametrize("angle", [0.0, 0.5])
def test_every_travel_stays_outside(name, extend, angle):
    rings, dec, fills = _setup(name, angle)
    plan = plan_outside(dec, fills, CL, extend_angle=extend, start=START)
    _check(rings, dec, fills, plan, CL, START, extend)


@pytest.mark.parametrize("name", ["comb", "holes3"])
def test_one_way_walks_travel_outside_too(name):
    rings, dec, fills = _setup(name, link=ONE_WAY)
    plan = plan_outside(dec, fills, CL, start=START)
    _check(rings, dec, fills, plan, CL, START)


def test_a_lead_runs_straight_on_along_its_line_until_clear():
    """A side square to the lines: the lead is the line run on by exactly
    the clearance."""
    rings, dec, fills = _setup("square")
    router = _OutsideRouter(dec, fills, [0], 0.3, 0.0, START, 1e-9)
    for walk in fills[0].walks:
        i = router._node[walk[-1]]
        q = router.nodes[i]
        assert router.lead_length[i] == pytest.approx(0.3)
        assert q[1] == walk[-1][1]
        assert (q[0] - walk[-1][0]) * (walk[-1][0] - walk[-2][0]) > 0.0


def test_the_way_round_a_corner_keeps_the_clearance_on_a_polygon():
    """From the left end of the lowest line to its right end: round both
    bottom corners. Each quarter turn is drawn as four sides about the
    corner's circle, 2 * m * Cl * tan(step / 2) from tangent point to
    tangent point."""
    rings, dec, fills = _setup("square")
    router = _OutsideRouter(dec, fills, [0], 0.3, 0.0, START, 1e-9)
    left, right = (0.0, 0.25), (4.0, 0.25)
    (holes, length), = router.costs(left, [right])
    quarter = 2 * 4 * 0.3 * math.tan(math.pi / 16)
    assert holes == 0.0
    assert length == pytest.approx(0.3 + 0.25 + quarter + 4.0 + quarter + 0.25 + 0.3)


def test_extend_angle_turns_a_lead_away_from_the_other_lines():
    rings, dec, fills = _setup("comb")
    turn = math.radians(30.0)
    router = _OutsideRouter(dec, fills, [c for c in range(len(fills)) if fills[c].lines],
                            CL, turn, START, 1e-9)
    turned = 0
    for f in fills:
        if len(f.lines) < 2:
            continue
        top = f.lines[-1][0][1]
        for walk in f.walks:
            end, inner = walk[-1], walk[-2]
            q = router.nodes[router._node[end]]
            u = (end[0] - inner[0], end[1] - inner[1])
            w = (q[0] - end[0], q[1] - end[1])
            a = math.atan2(abs(u[0] * w[1] - u[1] * w[0]), u[0] * w[0] + u[1] * w[1])
            if a == pytest.approx(turn):
                turned += 1
                # Away from the other lines: up from the top line, down from the bottom.
                assert (w[1] > 0.0) == (end[1] == top)
    assert turned > 0


def test_a_lead_that_cannot_go_straight_takes_the_shortest_turn_that_gets_clear():
    """In the odd donut, the band's top line runs 0.1 under the hole's top
    edge: straight across, it meets the far side within the clearance."""
    rings, dec, fills = _setup("donut-odd")
    todo = [c for c in range(len(fills)) if fills[c].lines]
    router = _OutsideRouter(dec, fills, todo, CL, 0.0, START, 1e-9)
    found = [w for c in todo for w in fills[c].walks
             if w[-1][0] == pytest.approx(1.0) and w[-1][1] == pytest.approx(2.9)]
    assert found
    end, inner = found[0][-1], found[0][-2]
    i = router._node[end]
    q, length = router.nodes[i], router.lead_length[i]
    ux, uy = end[0] - inner[0], end[1] - inner[1]
    ux, uy = ux / math.hypot(ux, uy), uy / math.hypot(ux, uy)
    far = router._clear_along(end, (ux, uy), CL)
    assert _enters(end, (end[0] + far * ux, end[1] + far * uy), rings)
    w = (q[0] - end[0], q[1] - end[1])
    a = math.atan2(abs(ux * w[1] - uy * w[0]), ux * w[0] + uy * w[1])
    assert 1 <= round(a / LEAD_STEP) < 36 and a == pytest.approx(round(a / LEAD_STEP) * LEAD_STEP)
    assert not _enters(end, q, rings)
    # No other turn by a multiple of the step, either way, that gets clear is shorter.
    for k in range(1, 36):
        for b in (k * LEAD_STEP, -k * LEAD_STEP):
            d = (math.cos(b) * ux - math.sin(b) * uy, math.sin(b) * ux + math.cos(b) * uy)
            t = router._clear_along(end, d, CL)
            if not _enters(end, (end[0] + t * d[0], end[1] + t * d[1]), rings):
                assert t >= length - 1e-12


# --- the order ---------------------------------------------------------------

def _cost(router, fills, cells, walks, start):
    total, pos = (0.0, 0.0), start
    for c, d in zip(cells, walks):
        step = router.costs(pos, [fills[c].walks[d][0]])[0]
        total = (total[0] + step[0], total[1] + step[1])
        pos = fills[c].walks[d][-1]
    return total


def _subset_dp(router, fills, todo, start):
    """The best (holes, length) over every order and walk from start."""
    index = {c: i for i, c in enumerate(todo)}
    n = len(todo)
    full = (1 << n) - 1
    best = {}
    first = router.costs(start, [fills[c].walks[d][0] for c in todo for d in range(4)])
    for i, c in enumerate(todo):
        for d in range(4):
            best[(1 << i, c, d)] = first[4 * i + d]
    for mask in sorted(range(1, full), key=lambda m: bin(m).count("1")):
        rest = [c for c in todo if not mask >> index[c] & 1]
        goals = [fills[c].walks[d][0] for c in rest for d in range(4)]
        for last in todo:
            for w in range(4):
                cur = best.get((mask, last, w))
                if cur is None:
                    continue
                steps = iter(router.costs(fills[last].walks[w][-1], goals))
                for c in rest:
                    for d in range(4):
                        step = next(steps)
                        total = (cur[0] + step[0], cur[1] + step[1])
                        key = (mask | 1 << index[c], c, d)
                        if key not in best or total < best[key]:
                            best[key] = total
    return min(v for (m, _, _), v in best.items() if m == full)


@pytest.mark.parametrize("name", ["donut-odd", "donut-even", "comb", "u", "holes3"])
def test_plan_reaches_the_subset_dp_optimum(name):
    rings, dec, fills = _setup(name)
    todo = [c for c in range(len(fills)) if fills[c].lines]
    router = _OutsideRouter(dec, fills, todo, CL, 0.0, START, 1e-9)
    plan = plan_outside(dec, fills, CL, start=START, kicks=20)
    got = _cost(router, fills, [c for c, _ in plan.order], [d for _, d in plan.order], START)
    want = _subset_dp(router, fills, todo, START)
    assert got[0] == want[0]
    assert got[1] == pytest.approx(want[1], abs=1e-9)


def test_a_hole_is_left_alone_when_an_order_can():
    rings, dec, fills = _setup("donut-even")
    plan = plan_outside(dec, fills, CL, start=START)
    assert _check(rings, dec, fills, plan, CL, START) == 0


def test_cells_between_holes_need_travel_inside_them():
    rings, dec, fills = _setup("holes3")
    plan = plan_outside(dec, fills, 0.2, start=START)
    assert _check(rings, dec, fills, plan, 0.2, START) > 0


def test_the_seed_strands_no_cell_between_two_holes():
    """Taking the nearest walk alone leaves the cells between holes for
    last, with the way into their holes gone."""
    rings, dec, fills = _setup("holes3")
    todo = [c for c in range(len(fills)) if fills[c].lines]
    router = _OutsideRouter(dec, fills, todo, 0.2, 0.0, START, 1e-9)
    cells = _seed_outside(router, fills, todo, START)
    _, best, _ = _improve(router, fills, cells, START, 1e-9, 0)
    assert best[0] < router.blocked


def test_a_hole_shut_by_the_clearance_refuses_odd_cells_beside_it():
    """Each band cell beside the hole has an odd count of lines, so one of
    its ends lies on the hole's side, which a clearance of 1.2 shuts: only
    the path's last end may lie there, and there are two."""
    rings, dec, fills = _setup("donut-odd")
    with pytest.raises(ValueError, match="no order found keeps every travel outside"):
        plan_outside(dec, fills, 1.2, start=START)


def test_a_hole_shut_by_the_clearance_is_left_alone_by_even_cells():
    rings, dec, fills = _setup("donut-even")
    plan = plan_outside(dec, fills, 1.2, start=START)
    assert _check(rings, dec, fills, plan, 1.2, START) == 0


ISLAND = [[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)],
          [(2.0, 2.0), (8.0, 2.0), (8.0, 8.0), (2.0, 8.0)],
          [(3.5, 3.5), (6.5, 3.5), (6.5, 6.5), (3.5, 6.5)]]


def test_an_island_in_a_hole_is_reached_across_an_odd_cell():
    """Fifteen lines beside the hole: walking that cell carries the path
    from the outer side to the hole's, where the island is."""
    dec = decompose(ISLAND)
    fills = fill_cells(dec, 0.4, phase=0.2, grid_only=True)
    plan = plan_outside(dec, fills, 0.4, start=START)
    assert _check(ISLAND, dec, fills, plan, 0.4, START) > 0
    assert plan.parts == {}


def test_an_island_in_a_hole_is_reached_by_splitting_an_even_cell():
    """Twelve lines beside the hole: no walk crosses to it, so a cell beside
    it is filled in two parts, one line and eleven, each crossing."""
    dec = decompose(ISLAND)
    fills = fill_cells(dec, 0.5, phase=0.25, grid_only=True)
    plan = plan_outside(dec, fills, 0.4, start=START)
    _check(ISLAND, dec, fills, plan, 0.4, START)
    assert sorted(count for _, _, count in plan.parts.values()) == [1, 11]


TWIN = [[(0.0, 0.0), (9.0, 0.0), (9.0, 4.0), (0.0, 4.0)],
        [(2.0, 1.0), (4.0, 1.0), (4.0, 3.0), (2.0, 3.0)],
        [(5.0, 1.0), (7.0, 1.0), (7.0, 3.0), (5.0, 3.0)]]


def test_a_cell_between_two_holes_reached_by_no_cell_is_reached_by_a_split():
    """Every cell beside the two holes has four lines, so none crosses to
    them and the cell between them has no way in, until one is split."""
    dec = decompose(TWIN)
    fills = fill_cells(dec, 0.5, phase=0.25, grid_only=True)
    assert all(len(f.lines) % 2 == 0 for f in fills)
    plan = plan_outside(dec, fills, CL, start=START)
    _check(TWIN, dec, fills, plan, CL, START)
    assert len(plan.parts) == 2


@pytest.mark.parametrize("link", [ZIGZAG, ONE_WAY])
@pytest.mark.parametrize("k", [1, 2, 3])
def test_split_fill_cuts_the_walks_between_two_lines(link, k):
    dec = decompose([SQUARE])
    fill = fill_cells(dec, 0.5, phase=0.25, link=link, grid_only=True)[0]
    a, b = _split_fill(fill, k)
    assert a.lines == fill.lines[:k] and b.lines == fill.lines[k:]
    for part in (a, b):
        assert part.walks[0][0] == part.lines[0][0]      # forward: left end of the lowest line
        assert part.walks[2][0] == part.lines[0][1]      # mirrored: its right end
        for walk in part.walks:
            for left, right in part.lines:
                assert left in walk and right in walk


def _teardrop(tip, centre, r, n=24):
    """The convex hull of a circle and a point below it, counter-clockwise
    from the point."""
    dx, dy = centre[0] - tip[0], centre[1] - tip[1]
    base, half = math.atan2(-dy, -dx), math.acos(r / math.hypot(dx, dy))
    a0, a1 = base + half, base - half + 2.0 * math.pi
    return [tip] + [(centre[0] + r * math.cos(a0 + (a1 - a0) * k / n),
                     centre[1] + r * math.sin(a0 + (a1 - a0) * k / n)) for k in range(n + 1)]


# Two holes 6.2 wide, leaning apart, their tips below; the cell between them
# starts and ends where they are narrowest.
TEARDROPS = [[(5.0, 5.0), (77.0, 5.0), (77.0, 55.0), (5.0, 55.0)],
             _teardrop((30.0, 15.0), (19.0, 41.0), 3.1),
             _teardrop((52.0, 15.0), (63.0, 41.0), 3.1)[::-1]]


def test_a_line_at_a_holes_sharp_tip_leaves_up_the_hole():
    """The lines beside a tip end where the hole is too narrow to cross;
    the only way out is up the hole, turned past a right angle from the
    line. With turns held under a right angle, as they once were, the cell
    between the holes had no way in at any of these clearances."""
    dec = decompose(TEARDROPS)
    fills = fill_cells(dec, 2.5, phase=0.2, grid_only=True)
    for clearance in (0.5, 1.0, 2.0):
        plan = plan_outside(dec, fills, clearance, start=START)
        _check(TEARDROPS, dec, fills, plan, clearance, START)
    with pytest.raises(ValueError, match=r"the cell at \(41\.00, 30\.20\) has no way in") as e:
        plan_outside(dec, fills, 3.0, start=START)
    _plans_at_the_hint(TEARDROPS, dec, fills, str(e.value))


def _plans_at_the_hint(rings, dec, fills, message):
    """The clearance an error offers does plan."""
    import re
    limit = float(re.search(r"a clearance of ([\d.]+) works", message).group(1))
    plan = plan_outside(dec, fills, limit, start=START)
    _check(rings, dec, fills, plan, limit, START)
    return limit


def test_a_cell_no_way_into_keeps_the_clearance_is_named_with_one_that_does():
    """At 1.2 the twin holes, 2 wide, have no room, and the cell between
    them is reached only through them: the error says where it is and what
    clearance plans, and it does."""
    dec = decompose(TWIN)
    fills = fill_cells(dec, 0.5, phase=0.25, grid_only=True)
    with pytest.raises(ValueError, match=r"the cell at \(4\.50, 2\.25\) has no way in") as e:
        plan_outside(dec, fills, 1.2, start=START)
    assert 0.0 < _plans_at_the_hint(TWIN, dec, fills, str(e.value)) < 1.0


def test_a_travel_no_order_avoids_is_named():
    rings, dec, fills = _setup("donut-odd")
    with pytest.raises(ValueError, match=r"none joins \(-?[\d.]+, -?[\d.]+\) to \(-?[\d.]+, -?[\d.]+\)") as e:
        plan_outside(dec, fills, 1.2, start=START)
    _plans_at_the_hint(rings, dec, fills, str(e.value))


def test_separate_pieces_are_joined_outside():
    rings = [SQUARE, [(6.0, 0.0), (9.0, 0.0), (9.0, 3.0), (6.0, 3.0)]]
    dec = decompose(rings)
    fills = fill_cells(dec, 0.5, phase=0.25, grid_only=True)
    plan = plan_outside(dec, fills, CL, start=START)
    _check(rings, dec, fills, plan, CL, START)
    assert len(plan.order) == 2


# --- the pruned clearance test against every edge ----------------------------

LONG = [[(0.0, 0.0), (60.0, 0.0), (60.0, 1.5), (0.0, 40.0)],
        [(20.0, 0.5), (50.0, 0.5), (20.0, 15.0)]]


def _near_misses(router, count, rng):
    """Segments that pass an edge at about the clearance, at a random point
    of it, in a random direction and of any length up to most of the shape:
    where an edge wrongly skipped would change the answer."""
    out = []
    for _ in range(count):
        (a, b) = rng.choice(router._edges)
        t = rng.random()
        L = math.dist(a, b)
        nx, ny = -(b[1] - a[1]) / L, (b[0] - a[0]) / L
        off = router._clear * rng.uniform(0.9, 1.1) * rng.choice((-1.0, 1.0))
        px, py = a[0] + t * (b[0] - a[0]) + off * nx, a[1] + t * (b[1] - a[1]) + off * ny
        phi = rng.uniform(0.0, 2.0 * math.pi)
        r0, r1 = rng.uniform(0.0, 30.0), rng.uniform(0.0, 30.0)
        out.append(((px - r0 * math.cos(phi), py - r0 * math.sin(phi)),
                    (px + r1 * math.cos(phi), py + r1 * math.sin(phi))))
    return out


@pytest.mark.parametrize("rings,spacing,clearance", [
    (_round_holes(), 0.4, CL),
    (LONG, 0.5, 0.3),
    (LONG, 0.5, 2.0),
], ids=["round-holes", "long-edges", "long-edges-wide"])
def test_segment_free_matches_every_edge(rings, spacing, clearance):
    """_segment_free tests only the edges bucketed near samples of the
    segment; its answer must be the one every edge gives.

    Development check, not committed as a test: with only each sample's own
    grid cell searched, not its neighbours, all three cases failed (13, 24
    and 127 of about 3000 segments wrong); restored, all pass. That is what makes
    them a guard."""
    from pica_core.coverage_path import _segments_apart
    import random
    dec = decompose(rings)
    fills = fill_cells(dec, spacing, phase=0.1, grid_only=True)
    todo = [c for c in range(len(fills)) if fills[c].lines]
    router = _OutsideRouter(dec, fills, todo, clearance, 0.0, (-30.0, -30.0), 1e-9)
    pairs = _near_misses(router, 3000, random.Random(7))
    pairs += [(router.nodes[i], router.nodes[j]) for i in range(0, len(router.nodes), 7)
              for j in range(i + 1, len(router.nodes), 11)]
    found = [router._segment_free(a, b) for a, b in pairs]
    want = [all(_segments_apart(a, b, c, d, router._clear) for c, d in router._edges)
            for a, b in pairs]
    assert True in want and False in want
    assert found == want
