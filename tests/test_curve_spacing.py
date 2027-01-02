"""curve_spacing: A sampled evenly by arc length, the nearest point of B to
each sample, the straight-line distance, and which samples are over
max_spacing.

Every case runs twice, through the `spacing` fixture: on the pure-Python
module, pica_core/curve_spacing.py, and on its C++ port through
geometry_utils.curve_spacing_native. The first block is the specification's
own cases, in its order; below RULES is the rest of what the function
promises; below NATIVE, that the port agrees with the reference to the bit.
"""

import math
import os
import random
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "src"))

import pica_core.curve_spacing as curve_spacing_module
from pica_core.curve_spacing import MAX_SAMPLES, closest_point_on_segment, curve_spacing
from pica_core.geometry_utils import curve_spacing_native


@pytest.fixture(params=["python", "native"])
def spacing(request):
    return {"python": curve_spacing, "native": curve_spacing_native}[request.param]


def _flat(*points):
    return [float(v) for p in points for v in p]


def _pts(flat):
    return [tuple(flat[i:i + 3]) for i in range(0, len(flat), 3)]


def _close(p, q, tol):
    return math.dist(p, q) <= tol


A_LINE = _flat((0, 0, 0), (100, 0, 0))
B_SLANT = _flat((-20, 4, 0), (120, 11, 0))  # y = 5 + 0.05 x


def _slant_distance(x):
    """From (x, 0, 0) to the line of B_SLANT."""
    return (5.0 + 0.05 * x) / math.sqrt(1.0 + 0.05 ** 2)


# --- the specification's cases -------------------------------------------------

@pytest.mark.parametrize("offset", [(0.0, 5.0, 0.0), (0.0, 0.0, 5.0), (0.0, 3.0, 4.0)])
def test_parallel_lines_are_their_offset_apart(spacing, offset):
    b = _flat(offset, (100.0 + offset[0], offset[1], offset[2]))
    r = spacing(A_LINE, b, step=7.0, max_spacing=10.0)
    assert r.distances and all(abs(d - 5.0) < 1e-12 for d in r.distances)
    for p, q in zip(_pts(r.samples), _pts(r.closest)):
        assert _close(q, (p[0] + offset[0], p[1] + offset[1], p[2] + offset[2]), 1e-12)


def test_distance_to_a_slanted_line_follows_the_formula(spacing):
    r = spacing(A_LINE, B_SLANT, step=1.0, max_spacing=20.0)
    samples = _pts(r.samples)
    assert len(samples) == 101
    for (x, _, _), d in zip(samples, r.distances):
        assert d == pytest.approx(_slant_distance(x), rel=1e-12)
    assert all(d0 < d1 for d0, d1 in zip(r.distances, r.distances[1:]))


def test_a_long_two_vertex_b_is_measured_in_its_middle(spacing):
    """Measured to B's vertices alone, every distance would be about 1e6."""
    b = _flat((-1e6, 3, 0), (1e6, 3, 0))
    r = spacing(_flat((0, 0, 0), (10, 0, 0)), b, step=0.5, max_spacing=5.0)
    assert all(abs(d - 3.0) < 1e-6 for d in r.distances)


@pytest.mark.parametrize("b", [
    _flat((20, 0, 0), (30, 5, 0)),  # nearest at B's first vertex
    _flat((30, 5, 0), (20, 0, 0)),  # and at its last
])
def test_the_nearest_point_can_be_an_end_of_b(spacing, b):
    r = spacing(_flat((0, 0, 0), (10, 0, 0)), b, step=1.0, max_spacing=50.0)
    assert all(q == (20.0, 0.0, 0.0) for q in _pts(r.closest))
    for (x, _, _), d in zip(_pts(r.samples), r.distances):
        assert d == pytest.approx(20.0 - x, abs=1e-12)


def test_the_nearest_point_can_be_an_inner_vertex_of_b(spacing):
    b = _flat((-10, 10, 0), (5, 3, 0), (20, 10, 0))  # a V pointing at (5, 0, 0)
    r = spacing(_flat((0, 0, 0), (10, 0, 0)), b, step=5.0, max_spacing=50.0)
    assert _pts(r.samples)[1] == (5.0, 0.0, 0.0)
    assert _pts(r.closest)[1] == (5.0, 3.0, 0.0)
    assert r.distances[1] == 3.0


def _rotate(p, axis, angle, shift):
    """Rodrigues' rotation of p about axis (unit) through the origin, then shift."""
    kx, ky, kz = axis
    c, s = math.cos(angle), math.sin(angle)
    x, y, z = p
    dot = kx * x + ky * y + kz * z
    cx, cy, cz = ky * z - kz * y, kz * x - kx * z, kx * y - ky * x
    return (x * c + cx * s + kx * dot * (1 - c) + shift[0],
            y * c + cy * s + ky * dot * (1 - c) + shift[1],
            z * c + cz * s + kz * dot * (1 - c) + shift[2])


def test_rotating_and_moving_both_lines_keeps_the_distances(spacing):
    n = math.sqrt(1 + 4 + 9)
    axis, angle, shift = (1 / n, 2 / n, 3 / n), 0.7, (12.5, -40.0, 7.0)

    def move(flat):
        return _flat(*[_rotate(p, axis, angle, shift) for p in _pts(flat)])

    base = spacing(A_LINE, B_SLANT, step=1.0, max_spacing=8.0)
    moved = spacing(move(A_LINE), move(B_SLANT), step=1.0, max_spacing=8.0)
    assert len(moved.distances) == len(base.distances)
    for d0, d1 in zip(base.distances, moved.distances):
        assert d1 == pytest.approx(d0, abs=1e-9)
    for q0, q1 in zip(_pts(base.closest), _pts(moved.closest)):
        assert _close(q1, _rotate(q0, axis, angle, shift), 1e-9)
    assert moved.over == base.over


_GOOD = dict(a=A_LINE, b=B_SLANT, step=1.0, max_spacing=10.0)


@pytest.mark.parametrize("bad, message", [
    (dict(a=[]), "A needs at least 2 points"),
    (dict(a=[0.0, 0.0, 0.0]), "A needs at least 2 points"),
    (dict(b=[0.0, 0.0, 0.0]), "B needs at least 2 points"),
    (dict(a=A_LINE[:-1]), "A has 5 values, not a multiple of 3"),
    (dict(b=B_SLANT + [1.0]), "B has 7 values, not a multiple of 3"),
    (dict(a=None), "A must be a flat sequence of numbers"),
    (dict(b=[0, 0, "x", 1, 1, 1]), "B must be a flat sequence of numbers"),
    (dict(a=[0, 0, 0, math.nan, 0, 0]), "A has a coordinate that is not a finite number"),
    (dict(b=[0, 0, 0, math.inf, 0, 0]), "B has a coordinate that is not a finite number"),
    (dict(a=[1, 2, 3, 1, 2, 3]), "A has no length: all its points coincide"),
    (dict(step=0.0), "step must be a finite number greater than 0"),
    (dict(step=-1.0), "step must be a finite number greater than 0"),
    (dict(step=math.nan), "step must be a finite number greater than 0"),
    (dict(step=math.inf), "step must be a finite number greater than 0"),
    (dict(step=None), "step must be a number"),
    (dict(max_spacing=0.0), "max_spacing must be a finite number greater than 0"),
    (dict(max_spacing=-2.0), "max_spacing must be a finite number greater than 0"),
    (dict(max_spacing=math.nan), "max_spacing must be a finite number greater than 0"),
    (dict(step=100.0 / MAX_SAMPLES), "would take more than %d samples" % MAX_SAMPLES),
    (dict(step=5e-324), "would take more than %d samples" % MAX_SAMPLES),  # 100 / step is inf
])
def test_bad_input_is_refused_with_its_reason(spacing, bad, message):
    args = dict(_GOOD, **bad)
    with pytest.raises(ValueError) as e:
        spacing(**args)
    assert message in str(e.value)


def test_the_sample_limit_counts_both_ends(monkeypatch):
    """Python only: lowered, so the test need not build a million samples."""
    monkeypatch.setattr(curve_spacing_module, "MAX_SAMPLES", 11)
    assert len(curve_spacing(A_LINE, B_SLANT, step=10.0, max_spacing=50.0).distances) == 11
    with pytest.raises(ValueError, match="would take more than 11 samples"):
        curve_spacing(A_LINE, B_SLANT, step=9.99, max_spacing=50.0)  # 11 intervals, 12 samples


# --- RULES ---------------------------------------------------------------------

@pytest.mark.parametrize("p, expected", [
    ((5, 3, 0), (5, 0, 0)),     # inside the segment
    ((-2, 1, 0), (0, 0, 0)),    # before its start
    ((14, -1, 2), (10, 0, 0)),  # past its end
])
def test_closest_point_on_segment(p, expected):
    assert _close(closest_point_on_segment(p, (0, 0, 0), (10, 0, 0)), expected, 1e-12)


def test_a_segment_of_zero_length_is_its_point():
    assert closest_point_on_segment((5, 5, 5), (1, 2, 3), (1, 2, 3)) == (1, 2, 3)


def test_samples_begin_and_end_on_the_ends_of_a(spacing):
    a = _flat((0.3, -1, 2), (10, 4, 2), (12, 4, 9))
    r = spacing(a, B_SLANT, step=0.9, max_spacing=50.0)
    samples = _pts(r.samples)
    assert samples[0] == (0.3, -1.0, 2.0)
    assert samples[-1] == (12.0, 4.0, 9.0)


def test_the_interval_is_the_length_over_the_interval_count(spacing):
    r = spacing(A_LINE, B_SLANT, step=7.0, max_spacing=50.0)  # 100 / 7 -> 15 intervals
    xs = [p[0] for p in _pts(r.samples)]
    assert len(xs) == 16
    for k, x in enumerate(xs):
        assert x == pytest.approx(k * 100.0 / 15, abs=1e-12)


def test_a_step_longer_than_a_gives_its_two_ends(spacing):
    r = spacing(A_LINE, B_SLANT, step=250.0, max_spacing=50.0)
    assert _pts(r.samples) == [(0.0, 0.0, 0.0), (100.0, 0.0, 0.0)]


def test_samples_follow_arc_length_round_a_corner(spacing):
    a = _flat((0, 0, 0), (60, 0, 0), (60, 40, 0))  # length 100
    r = spacing(a, B_SLANT, step=10.0, max_spacing=50.0)
    expected = [(10.0 * k, 0.0, 0.0) for k in range(7)] + [(60.0, 10.0 * k, 0.0) for k in range(1, 5)]
    samples = _pts(r.samples)
    assert len(samples) == len(expected)
    for p, q in zip(samples, expected):
        assert _close(p, q, 1e-12)


def test_a_ratio_a_hair_over_a_whole_number_adds_no_interval(spacing):
    assert 2.1 / 0.7 > 3.0  # 3.0000000000000004: a plain ceil makes it 4
    r = spacing(_flat((0, 0, 0), (2.1, 0, 0)), B_SLANT, step=0.7, max_spacing=50.0)
    assert len(r.distances) == 4


def test_segments_of_zero_length_in_a_change_nothing(spacing):
    plain = spacing(_flat((0, 0, 0), (5, 0, 0), (10, 0, 0)), B_SLANT, 1.0, 50.0)
    doubled = spacing(
        _flat((0, 0, 0), (0, 0, 0), (5, 0, 0), (5, 0, 0), (10, 0, 0), (10, 0, 0)),
        B_SLANT, 1.0, 50.0)
    assert doubled.samples == plain.samples
    assert doubled.distances == plain.distances


def test_segments_of_zero_length_in_b_change_nothing(spacing):
    b = _flat((0, 5, 0), (0, 5, 0), (50, 5, 0), (50, 5, 0), (100, 5, 0))
    r = spacing(A_LINE, b, step=7.0, max_spacing=10.0)
    assert all(abs(d - 5.0) < 1e-12 for d in r.distances)


def test_b_all_one_point_is_measured_to_that_point(spacing):
    r = spacing(A_LINE, _flat((30, 40, 0), (30, 40, 0)), step=10.0, max_spacing=100.0)
    assert all(q == (30.0, 40.0, 0.0) for q in _pts(r.closest))
    assert r.distances[3] == pytest.approx(40.0)  # the sample at x = 30


def test_a_to_b_is_not_b_to_a(spacing):
    short = _flat((0, 0, 0), (10, 0, 0))
    long = _flat((-100, 5, 0), (100, 5, 0))
    there = spacing(short, long, step=1.0, max_spacing=10.0)
    back = spacing(long, short, step=1.0, max_spacing=10.0)
    assert there.max_distance == pytest.approx(5.0)
    assert back.max_distance > 100.0


def test_over_is_strictly_greater_than_max_spacing(spacing):
    b = _flat((0, 5, 0), (100, 5, 0))
    assert not any(spacing(A_LINE, b, step=10.0, max_spacing=5.0).over)
    assert all(spacing(A_LINE, b, step=10.0, max_spacing=4.999).over)


def test_over_marks_where_the_slant_passes_max_spacing(spacing):
    r = spacing(A_LINE, B_SLANT, step=1.0, max_spacing=8.0)
    crossing = (8.0 * math.sqrt(1.0 + 0.05 ** 2) - 5.0) / 0.05  # about 60.2
    assert r.over == [p[0] > crossing for p in _pts(r.samples)]


def test_the_summary_is_of_the_distances(spacing):
    r = spacing(A_LINE, B_SLANT, step=1.0, max_spacing=8.0)
    assert r.min_distance == min(r.distances)
    assert r.max_distance == max(r.distances)
    assert r.mean_distance == pytest.approx(sum(r.distances) / len(r.distances))
    assert r.min_distance == pytest.approx(_slant_distance(0.0), rel=1e-12)
    assert r.max_distance == pytest.approx(_slant_distance(100.0), rel=1e-12)


def test_outputs_line_up_one_per_sample(spacing):
    a = _flat((0, 0, 0), (30, 10, 5), (70, -5, 20))
    r = spacing(a, B_SLANT, step=3.3, max_spacing=20.0)
    n = len(r.distances)
    assert len(r.samples) == 3 * n and len(r.closest) == 3 * n and len(r.over) == n
    assert all(isinstance(o, bool) for o in r.over)
    for p, q, d in zip(_pts(r.samples), _pts(r.closest), r.distances):
        assert math.dist(p, q) == pytest.approx(d, abs=1e-12)


# --- NATIVE --------------------------------------------------------------------

def _random_polyline(rng, count, scale):
    """A 3D polyline that wanders, with some vertices repeated."""
    points, p = [], [rng.uniform(-scale, scale) for _ in range(3)]
    for _ in range(count):
        if not points or rng.random() > 0.1:
            p = [v + rng.uniform(-scale, scale) * 0.2 for v in p]
        points.append(tuple(p))
    return _flat(*points)


def _outcome(f, *args):
    """The result, or the message of the ValueError that refused the input."""
    try:
        return f(*args)
    except ValueError as e:
        return str(e)


@pytest.mark.parametrize("seed", range(12))
def test_the_port_matches_the_reference_to_the_bit(seed):
    rng = random.Random(seed)
    scale = 10.0 ** rng.uniform(-2, 3)
    a = _random_polyline(rng, rng.randint(2, 40), scale)
    b = _random_polyline(rng, rng.randint(2, 60), scale)
    step = scale * rng.uniform(0.01, 0.5)
    limit = scale * rng.uniform(0.1, 2.0)
    assert (_outcome(curve_spacing_native, a, b, step, limit)
            == _outcome(curve_spacing, a, b, step, limit))


def test_the_port_takes_exactly_max_samples():
    """The limit in the C++ is the Python's: MAX_SAMPLES passes, one more is refused."""
    b = _flat((0, 5, 0), (100, 5, 0))
    r = curve_spacing_native(A_LINE, b, step=100.0 / (MAX_SAMPLES - 1), max_spacing=10.0)
    assert len(r.distances) == MAX_SAMPLES
    with pytest.raises(ValueError, match="would take more than"):
        curve_spacing_native(A_LINE, b, step=100.0 / MAX_SAMPLES, max_spacing=10.0)
