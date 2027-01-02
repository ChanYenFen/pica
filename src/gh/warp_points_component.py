"""
Warp Points Component for Pica
GH entry point: moves points by the thin-plate spline through paired control points (warp_points, pure Python).

Inputs:  source (list) -- control points where they are; target (list) -- where each goes,
         same count and order; points (list) -- the points to warp;
         dim -- 3 warps all of space (default); 2 warps over a plane: the targets may leave it,
                which warps the plane into a surface, and each point keeps its height above it;
         plane -- for dim 2, the plane (default World XY). Give it when the control points lie
                on another plane.
Outputs: warped -- the points moved, same count and order; null where an input point was null.

Only points: to warp a curve or a mesh, warp its points or vertices and rebuild it, and
project onto a surface afterwards with Grasshopper's own components.
"""

import math
import os
import sys

import Rhino.Geometry as rg

try:
    import pica_core
except ImportError:
    _SRC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if _SRC not in sys.path:
        sys.path.insert(0, _SRC)

from pica_core import _reload

_reload.unload_modules("pica_core.warp_points")

from pica_core.warp_points import warp_points


_INPUTS = ("source", "target", "points")


def _optional(name, default):
    """Unconnected optional GH input (missing or None) reads as default."""
    value = globals().get(name)
    return default if value is None else value


def _warn(message):
    """Print, and show it on the component: the out panel is easy to miss."""
    print("[pica_core] " + message)
    try:
        import Grasshopper
        ghenv.Component.AddRuntimeMessage(  # type: ignore # noqa: F821
            Grasshopper.Kernel.GH_RuntimeMessageLevel.Warning, message)
    except Exception:
        pass


def _as_list(value):
    """A list input as a list; one point on an item input as a list of one."""
    if value is None:
        return []
    if hasattr(value, "X") or hasattr(value, "Value"):
        return [value]
    return list(value)


def _xyz(p):
    """(x, y, z) of a Point3d, a Point3f (mesh vertices) or a GH_Point; None for null."""
    if p is None:
        return None
    if not hasattr(p, "X") and hasattr(p, "Value"):
        p = p.Value
    return (float(p.X), float(p.Y), float(p.Z))


def _plane_numbers(plane):
    """A Rhino Plane as warp_points takes it: origin, x axis, y axis. None stays None."""
    if plane is None:
        return None
    return [float(v) for q in (plane.Origin, plane.XAxis, plane.YAxis) for v in (q.X, q.Y, q.Z)]


def _nulls(points):
    return [i for i, p in enumerate(points) if p is None]


if __name__ == "__main__":
    warped = []
    missing = [n for n in _INPUTS if n not in globals()]
    src = [_xyz(p) for p in _as_list(_optional("source", None))]
    tgt = [_xyz(p) for p in _as_list(_optional("target", None))]
    pts = [_xyz(p) for p in _as_list(_optional("points", None))]
    d = int(_optional("dim", 3))

    bad = [(name, _nulls(lst)) for name, lst in (("source", src), ("target", tgt)) if _nulls(lst)]
    if missing:
        _warn("This component has no input named %s. Name the inputs source, target, points "
              "and dim, and the output warped." % " or ".join(missing))
    elif not src or not tgt:
        _warn("source and target are both needed -- nothing was computed.")
    elif bad:
        _warn("Null control point(s) in %s -- nothing was computed: a control point has no "
              "partner to skip with it." % "; ".join("%s at %s" % (n, i) for n, i in bad))
    elif not pts:
        _warn("No points to warp.")
    else:
        # A null point to warp keeps its slot, so the output stays lined up with the input.
        keep = [p for p in pts if p is not None]
        try:
            flat = warp_points([v for p in src for v in p], [v for p in tgt for v in p],
                               [v for p in keep for v in p], dim=d,
                               plane=_plane_numbers(_optional("plane", None)))
        except ValueError as e:
            _warn(str(e))
        else:
            moved = iter([rg.Point3d(flat[i], flat[i + 1], flat[i + 2])
                          for i in range(0, len(flat), 3)])
            warped = [None if p is None else next(moved) for p in pts]
            shifts = [math.dist(p, (q.X, q.Y, q.Z)) for p, q in zip(pts, warped) if p is not None]
            print("[pica_core] %d control points, %d points warped in %dD; largest move %.4g"
                  % (len(src), len(keep), d, max(shifts) if shifts else 0.0))
            if _nulls(pts):
                print("[pica_core] null point(s) at %s left null" % _nulls(pts))
