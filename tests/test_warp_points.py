"""warp_points: the thin-plate spline through paired control points, applied
to any points.

The geometry is generated here: control points and points to warp scattered
through an ellipsoid about the size of a shoe last (260 x 90 x 80), away
from the origin. Tolerances are fractions of that size.

Every case runs twice, through the `warp` fixture: on the pure-Python module,
pica_core/warp_points.py, and on its C++ port through
geometry_utils.warp_points_native. The first block is the specification's own
cases, in its order; below RULES is the rest of what the function promises;
below NATIVE, that the port agrees with the reference to the bit.
"""

import math
import os
import random
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "src"))

from pica_core.geometry_utils import warp_points_native
from pica_core.warp_points import warp_points


@pytest.fixture(params=["python", "native"])
def warp(request):
    return {"python": warp_points, "native": warp_points_native}[request.param]


SIZE = 260.0
TOL = 1e-9 * SIZE


def _flat(points):
    return [float(v) for p in points for v in p]


def _pts(flat):
    return [tuple(flat[i:i + 3]) for i in range(0, len(flat), 3)]


def _ellipsoid(n, seed, centre=(150.0, 50.0, 40.0), axes=(130.0, 45.0, 40.0)):
    """n points inside an ellipsoid, 0.6 to 1 of the way out from its centre."""
    rng = random.Random(seed)
    points = []
    while len(points) < n:
        v = [rng.uniform(-1.0, 1.0) for _ in range(3)]
        r = math.sqrt(sum(x * x for x in v))
        if not 0.1 < r <= 1.0:
            continue
        out = rng.uniform(0.6, 1.0) / r
        points.append(tuple(centre[k] + axes[k] * v[k] * out for k in range(3)))
    return points


SOURCE = _ellipsoid(20, seed=1)
POINTS = _ellipsoid(200, seed=2)


def _displaced(points, seed, amount=10.0):
    """Each point moved by up to amount along each axis: no affine map does this."""
    rng = random.Random(seed)
    return [tuple(p[k] + rng.uniform(-amount, amount) for k in range(3)) for p in points]


def _assert_close(got, expected, tol=TOL):
    got, expected = _pts(got), list(expected)
    assert len(got) == len(expected)
    worst = max(math.dist(p, q) for p, q in zip(got, expected))
    assert worst <= tol, "off by %g" % worst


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


# --- the specification's cases -------------------------------------------------

@pytest.mark.parametrize("dim", [3, 2])
def test_control_points_that_stay_put_move_nothing(warp, dim):
    out = warp(_flat(SOURCE), _flat(SOURCE), _flat(POINTS), dim=dim)
    _assert_close(out, POINTS)


def test_an_uneven_scale_is_that_scale(warp):
    def scale(p):
        return (1.2 * p[0], 1.1 * p[1], 1.05 * p[2])

    out = warp(_flat(SOURCE), _flat(map(scale, SOURCE)), _flat(POINTS))
    _assert_close(out, map(scale, POINTS), tol=1.2 * TOL)


def test_an_uneven_scale_in_2d_is_that_scale_and_keeps_z(warp):
    def scale(p):
        return (1.2 * p[0], 1.1 * p[1], p[2])

    out = warp(_flat(SOURCE), _flat(map(scale, SOURCE)), _flat(POINTS), dim=2)
    _assert_close(out, map(scale, POINTS), tol=1.2 * TOL)
    assert [p[2] for p in _pts(out)] == [p[2] for p in POINTS]


def test_a_rotation_and_a_move_are_that_rotation_and_move(warp):
    n = math.sqrt(1 + 4 + 9)
    axis, angle, shift = (1 / n, 2 / n, 3 / n), 0.7, (12.5, -40.0, 7.0)

    def move(p):
        return _rotate(p, axis, angle, shift)

    out = warp(_flat(SOURCE), _flat(map(move, SOURCE)), _flat(POINTS))
    _assert_close(out, map(move, POINTS))


def test_a_rotation_and_a_move_in_2d_keep_z(warp):
    c, s = math.cos(0.7), math.sin(0.7)

    def move(p):
        """Turned in the plane, z untouched: _rotate about z would round it."""
        return (c * p[0] - s * p[1] + 12.5, s * p[0] + c * p[1] - 40.0, p[2])

    out = warp(_flat(SOURCE), _flat(map(move, SOURCE)), _flat(POINTS), dim=2)
    _assert_close(out, map(move, POINTS))
    assert [p[2] for p in _pts(out)] == [p[2] for p in POINTS]


@pytest.mark.parametrize("dim", [3, 2])
def test_control_points_land_on_their_targets(warp, dim):
    target = _displaced(SOURCE, seed=3)
    out = warp(_flat(SOURCE), _flat(target), _flat(SOURCE), dim=dim)
    _assert_close(out, target)


@pytest.mark.parametrize("dim, kernel", [(3, "linear"), (2, "thin_plate_spline")])
def test_the_warp_is_scipys(warp, dim, kernel):
    interpolate = pytest.importorskip("scipy.interpolate")
    np = pytest.importorskip("numpy")
    target = _displaced(SOURCE, seed=4)
    # In 2D the third column is how far each target moves across the plane.
    fitted = [t[:dim] if dim == 3 else (t[0], t[1], t[2] - p[2]) for p, t in zip(SOURCE, target)]
    rbf = interpolate.RBFInterpolator(np.array([p[:dim] for p in SOURCE]), np.array(fitted),
                                      kernel=kernel, degree=1)
    theirs = [tuple(q) if dim == 3 else (q[0], q[1], p[2] + q[2])
              for p, q in zip(POINTS, rbf(np.array([p[:dim] for p in POINTS])))]
    ours = _pts(warp(_flat(SOURCE), _flat(target), _flat(POINTS), dim=dim))
    worst = max(math.dist(p, q) for p, q in zip(ours, theirs))
    assert worst <= 1e-8 * SIZE, "off by %g" % worst


def _coplanar(noise=0.0, seed=5):
    """Points on a tilted plane, lifted off it by up to noise."""
    rng = random.Random(seed)
    out = []
    for p in SOURCE:
        z = 40.0 + 0.2 * p[0] - 0.1 * p[1] + rng.uniform(-noise, noise)
        out.append((p[0], p[1], z))
    return out


def _collinear(count=6):
    return [(10.0 + 20.0 * i, 5.0 + 7.0 * i, 3.0 - 2.0 * i) for i in range(count)]


_S = _flat(SOURCE)
_T = _flat(_displaced(SOURCE, seed=6))
_P = _flat(POINTS)


@pytest.mark.parametrize("args, message", [
    (dict(target=_T[:-3]), "source and target must have the same number of points, not 20 and 19"),
    (dict(source=_S[:9], target=_T[:9]), "a 3D warp needs at least 4 control points, not 3"),
    (dict(source=_S[:6], target=_T[:6], dim=2), "a 2D warp needs at least 3 control points, not 2"),
    (dict(source=_S[:3] + _S[:3] + _S[6:], target=_T), "source points 0 and 1 coincide"),
    (dict(source=_S[:57] + _flat([(SOURCE[0][0] + 1e-10 * SIZE, SOURCE[0][1], SOURCE[0][2])]),
          target=_T), "source points 0 and 19 coincide"),
    (dict(source=_flat(_coplanar())), "the source points all lie on one plane"),
    (dict(source=_flat(_coplanar(noise=1e-12 * SIZE))), "the source points all lie on one plane"),
    (dict(source=_flat(_collinear()), target=_T[:18]), "the source points all lie on one line"),
    (dict(source=_flat(_collinear()), target=_T[:18], dim=2), "the source points all lie on one line"),
    (dict(source=[1.0] * 60), "source points 0 and 1 coincide"),
    (dict(source=_S[:-1]), "source has 59 values, not a multiple of 3"),
    (dict(points=_P + [1.0]), "points has 601 values, not a multiple of 3"),
    (dict(target=None), "target must be a flat sequence of numbers"),
    (dict(source=[math.nan] + _S[1:]), "source has a coordinate that is not a finite number"),
    (dict(target=_T[:-1] + [math.inf]), "target has a coordinate that is not a finite number"),
    (dict(points=[0.0, math.nan, 0.0]), "points has a coordinate that is not a finite number"),
    (dict(dim=4), "dim must be 2 or 3"),
    (dict(dim="3"), "dim must be 2 or 3"),
    (dict(dim=2, plane=[0.0] * 8), "plane must be 9 numbers: its origin, x axis and y axis, not 8"),
    (dict(dim=2, plane="xy"), "plane must be 9 numbers"),
    (dict(dim=2, plane=[0, 0, 0, 0, 0, 0, 0, 1, 0]), "the plane's x axis has no length"),
    (dict(dim=2, plane=[0, 0, 0, 1, 1, 0, 2, 2, 0]), "the plane's axes are parallel"),
    (dict(dim=2, plane=[0, 0, math.nan, 1, 0, 0, 0, 1, 0]), "plane has a number that is not finite"),
])
def test_bad_input_is_refused_with_its_reason(warp, args, message):
    call = dict(source=_S, target=_T, points=_P, dim=3, plane=None)
    call.update(args)
    with pytest.raises(ValueError) as e:
        warp(call["source"], call["target"], call["points"], dim=call["dim"], plane=call["plane"])
    assert message in str(e.value)


# --- RULES ---------------------------------------------------------------------

def test_no_points_warp_to_none(warp):
    assert warp(_S, _T, []) == []


def test_points_keep_their_order(warp):
    forward = _pts(warp(_S, _T, _P))
    backward = _pts(warp(_S, _T, _flat(reversed(POINTS))))
    assert backward == list(reversed(forward))


def test_a_flat_source_is_fine_in_2d(warp):
    """What a 3D warp refuses as coplanar, a 2D warp never looks at."""
    out = warp(_flat(_coplanar()), _T, _P, dim=2)
    assert len(out) == len(_P)


def test_2d_moves_across_the_plane_by_the_difference_of_heights(warp):
    """Lifting a control point and its target together changes nothing."""
    lift = [100.0 * i for i in range(len(SOURCE))]
    lifted_s = _flat((x, y, z + h) for (x, y, z), h in zip(SOURCE, lift))
    lifted_t = _flat((x, y, z + h) for (x, y, z), h in zip(_pts(_T), lift))
    _assert_close(warp(lifted_s, lifted_t, _P, dim=2), _pts(warp(_S, _T, _P, dim=2)), tol=10 * TOL)


def test_targets_as_high_as_their_sources_give_the_warp_in_the_plane(warp):
    """Every point keeps its z exactly, as the warp in the plane alone would."""
    target = [(t[0], t[1], p[2]) for p, t in zip(SOURCE, _displaced(SOURCE, seed=7))]
    out = _pts(warp(_S, _flat(target), _P, dim=2))
    assert [p[2] for p in out] == [p[2] for p in POINTS]


def _grid_on_xy():
    """The case the 2D warp is for: 8 control points on the XY plane, and a
    polyline through the plane among them."""
    source = [(x, y, 0.0) for x in (0.0, 100.0, 200.0, 300.0) for y in (0.0, 80.0)]
    line = [(10.0 + 2.8 * k, 40.0 + 10.0 * math.sin(k / 10.0), 0.0) for k in range(101)]
    return source, line


def _bump(p):
    """Where the plane goes: curled up at both ends, drawn in a little."""
    x, y, _ = p
    return (0.95 * x + 5.0, y + 0.02 * x, 0.002 * (x - 150.0) ** 2)


def test_control_points_on_a_plane_take_it_into_a_surface(warp):
    source, line = _grid_on_xy()
    target = [_bump(p) for p in source]
    _assert_close(warp(_flat(source), _flat(target), _flat(source), dim=2), target)
    curled = _pts(warp(_flat(source), _flat(target), _flat(line), dim=2))
    heights = [p[2] for p in curled]
    assert heights[0] > 30.0 and heights[-1] > 30.0 and min(heights) < 10.0  # up at both ends
    gaps = [math.dist(p, q) for p, q in zip(curled, curled[1:])]
    assert max(gaps) < 2.0 * min(gaps)  # no jumps: the line stays in one piece


def test_a_tilted_plane_moves_with_the_model(warp):
    """Everything, the plane included, turned and moved together: the result turns and moves too."""
    source, line = _grid_on_xy()
    target = [_bump(p) for p in source]
    n = math.sqrt(1 + 4 + 9)
    axis, angle, shift = (1 / n, 2 / n, 3 / n), 0.7, (12.5, -40.0, 7.0)

    def move(p):
        return _rotate(p, axis, angle, shift)

    def turn(v):
        return _rotate(v, axis, angle, (0.0, 0.0, 0.0))

    plane = _flat([move((0.0, 0.0, 0.0)), turn((1.0, 0.0, 0.0)), turn((0.0, 1.0, 0.0))])
    flat_result = _pts(warp(_flat(source), _flat(target), _flat(line), dim=2))
    tilted = warp(_flat(map(move, source)), _flat(map(move, target)), _flat(map(move, line)),
                  dim=2, plane=plane)
    _assert_close(tilted, map(move, flat_result), tol=10 * TOL)


def test_the_plane_axes_need_not_be_square(warp):
    """A y axis leaning towards x is straightened, as Rhino's Plane does."""
    source, line = _grid_on_xy()
    target = [_bump(p) for p in source]
    square = warp(_flat(source), _flat(target), _flat(line), dim=2)
    leaning = warp(_flat(source), _flat(target), _flat(line), dim=2,
                   plane=[0, 0, 0, 2, 0, 0, 0.5, 3, 0])
    _assert_close(leaning, _pts(square), tol=10 * TOL)


def test_dim_3_does_not_read_the_plane(warp):
    assert warp(_S, _T, _P, plane=[0, 0, 0, 0, 0, 1, 1, 0, 0]) == warp(_S, _T, _P)


def test_a_flat_source_a_little_thicker_than_the_tolerance_is_accepted(warp):
    source = _coplanar(noise=1e-6 * SIZE)
    target = [(p[0] + 3.0, p[1] - 2.0, p[2] + 1.0) for p in source]
    out = warp(_flat(source), _flat(target), _flat(source))
    _assert_close(out, target, tol=1e-6 * SIZE)


def test_near_but_distinct_control_points_are_accepted(warp):
    source = SOURCE[:-1] + [(SOURCE[0][0] + 1e-6 * SIZE, SOURCE[0][1], SOURCE[0][2])]
    target = [(p[0] + 3.0, p[1] - 2.0, p[2] + 1.0) for p in source]
    out = warp(_flat(source), _flat(target), _flat(source))
    _assert_close(out, target, tol=1e-6 * SIZE)


@pytest.mark.parametrize("dim", [3, 2])
def test_moving_everything_moves_the_result(warp, dim):
    shift = (1000.0, -2500.0, 300.0)

    def move(points):
        return _flat((p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]) for p in points)

    moved = warp(move(SOURCE), move(_pts(_T)), move(POINTS), dim=dim)
    _assert_close(moved, _pts(move(_pts(warp(_S, _T, _P, dim=dim)))), tol=10 * TOL)


@pytest.mark.parametrize("dim", [3, 2])
def test_other_units_scale_the_result(warp, dim):
    """The same model in metres, not millimetres: the same warp, a thousandth the size."""
    def metres(flat):
        return [v / 1000.0 for v in flat]

    out = warp(metres(_S), metres(_T), metres(_P), dim=dim)
    _assert_close(out, _pts(metres(warp(_S, _T, _P, dim=dim))), tol=TOL / 1000.0)


# --- NATIVE --------------------------------------------------------------------

def _outcome(f, *args, **kw):
    """The result, or the message of the ValueError that refused the input."""
    try:
        return f(*args, **kw)
    except ValueError as e:
        return str(e)


@pytest.mark.parametrize("seed", range(16))
def test_the_port_matches_the_reference_to_the_bit(seed):
    rng = random.Random(seed)
    dim = 3 if seed % 2 else 2
    scale = 10.0 ** rng.uniform(-2, 3)
    count = rng.randint(dim + 1, 30)
    source = [tuple(rng.uniform(-scale, scale) for _ in range(3)) for _ in range(count)]
    target = [tuple(v + rng.uniform(-0.2, 0.2) * scale for v in p) for p in source]
    points = [tuple(rng.uniform(-scale, scale) for _ in range(3)) for _ in range(50)]
    plane = None
    if dim == 2 and seed % 4 == 0:
        plane = [rng.uniform(-scale, scale) for _ in range(3)] + [rng.uniform(-1, 1) for _ in range(6)]
    args = (_flat(source), _flat(target), _flat(points))
    assert (_outcome(warp_points_native, *args, dim=dim, plane=plane)
            == _outcome(warp_points, *args, dim=dim, plane=plane))


@pytest.mark.parametrize("dim", [3, 2])
def test_the_port_refuses_what_the_reference_refuses(dim):
    """Near the tolerance the two must fall on the same side: same arithmetic."""
    flat_source = _coplanar(noise=0.0) if dim == 3 else [(p[0], 0.3 * p[0] + 1.0, p[2]) for p in SOURCE]
    args = (_flat(flat_source), _T, _P)
    assert (_outcome(warp_points_native, *args, dim=dim)
            == _outcome(warp_points, *args, dim=dim))
