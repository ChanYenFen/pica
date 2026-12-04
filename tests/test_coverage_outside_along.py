"""coverage_path.plan_outside on cells cut along given fill lines.

decompose_along has no sweep direction (angle None) and its lines may bend:
each lead finds its own way out from the line it ends. Everything
plan_outside promises is checked as test_coverage_outside checks it.
"""

import os
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "src"))

from pica_core.coverage_along import decompose_along, fill_along
from pica_core.coverage_path import FILL, plan_outside

from test_coverage_along import HOLE, SHAPES, SMALL_HOLE, SQUARE, _across, _wavy
from test_coverage_outside import _check

CL = 0.2
START = (-1.0, -1.0)


@pytest.mark.parametrize("extend", [0.0, 0.3, -0.3])
@pytest.mark.parametrize("name", sorted(SHAPES))
def test_every_travel_stays_outside(name, extend):
    rings, lines, _ = SHAPES[name]
    dec = decompose_along(rings, lines)
    fills = fill_along(dec)
    plan = plan_outside(dec, fills, CL, extend_angle=extend, start=START)
    _check(rings, dec, fills, plan, CL, START, extend)


def test_a_lead_leaves_a_bent_line_the_way_its_end_points():
    """The wavy lines end slanted: each lead runs straight on from the
    line's last segment, with no sweep direction to go by."""
    rings, lines, _ = SHAPES["wavy"]
    dec = decompose_along(rings, lines)
    fills = fill_along(dec)
    plan = plan_outside(dec, fills, CL, start=START)
    _check(rings, dec, fills, plan, CL, START)
    pieces = plan.pieces
    for k in range(1, len(pieces) - 1):
        if pieces[k].kind == FILL:
            continue
        end, outer = pieces[k].points[0], pieces[k].points[1]
        inner = pieces[k - 1].points[-2]
        u = (end[0] - inner[0], end[1] - inner[1])
        w = (outer[0] - end[0], outer[1] - end[1])
        assert u[0] * w[1] - u[1] * w[0] == pytest.approx(0.0, abs=1e-9)
        assert u[0] * w[0] + u[1] * w[1] > 0.0


def test_cells_with_no_rows_are_left_out():
    rings = [SQUARE, HOLE]
    dec = decompose_along(rings, _across([2.0]))
    fills = fill_along(dec)
    plan = plan_outside(dec, fills, CL, start=START)
    _check(rings, dec, fills, plan, CL, START)
    assert sorted(c for c, _ in plan.order) == [c for c, cell in enumerate(dec.cells) if cell.rows]


def test_a_hole_no_line_reaches_is_still_kept_clear_of():
    """The hole lies inside its cell, but its edges still bound the
    region: a travel that went in it would keep the clearance from them."""
    rings = [SQUARE, SMALL_HOLE]
    dec = decompose_along(rings, _across([1.0, 2.0, 3.0]))
    fills = fill_along(dec)
    plan = plan_outside(dec, fills, CL, start=START)
    _check(rings, dec, fills, plan, CL, START)


def test_more_wavy_lines_plan_from_a_given_start():
    rings = [SQUARE]
    dec = decompose_along(rings, _wavy(3, n=200))
    fills = fill_along(dec)
    start = (5.0, 5.0)
    plan = plan_outside(dec, fills, CL, start=start, kicks=2)
    _check(rings, dec, fills, plan, CL, start)
