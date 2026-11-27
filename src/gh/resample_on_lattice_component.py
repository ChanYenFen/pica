"""
Resample On Lattice Component for Pica
GH entry point: Plan Coverage's coverage onto a staggered lattice (resample_on_lattice, pure Python).
"""

import os
import sys

import Rhino.Geometry as rg

try:
    import pica_core
    import rhino_utils
except ImportError:
    _SRC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if _SRC not in sys.path:
        sys.path.insert(0, _SRC)

from pica_core import _reload

_reload.unload_modules("pica_core.resample_on_lattice")

from pica_core.resample_on_lattice import resample_on_lattice


def _optional(name, default):
    """Unconnected optional GH input (missing or None) reads as default."""
    value = globals().get(name)
    return default if value is None else value


if __name__ == "__main__":
    # Inputs: coverage (Plan Coverage's), step, free_step, min_step, stagger.
    rows_per_repeat = float(_optional("stagger", 4.0))
    free = float(_optional("free_step", 0.0))
    shortest = float(_optional("min_step", 0.0))

    points, polyline = [], None
    cov = globals().get("coverage")
    # Duck-typed: the shells reload their modules, so the class differs between runs.
    if cov is None:
        print("[pica_core] nothing reached the coverage input -- nothing was computed.")
    elif not all(hasattr(cov, a) for a in ("runs", "spacing", "angle", "phase", "plane")):
        print("[pica_core] coverage takes Plan Coverage's coverage output -- nothing was computed.")
    else:
        src_plane = cov.plane if cov.plane is not None else rg.Plane.WorldXY
        try:
            pts = resample_on_lattice(
                cov.runs, cov.spacing, float(step), angle=cov.angle, phase=cov.phase,  # type: ignore
                stagger=rows_per_repeat, free_step=None if free == 0.0 else free,
                min_step=None if shortest == 0.0 else max(shortest, 0.0))
        except (ValueError, NameError, TypeError) as e:
            print("[pica_core] %s" % e)
            pts = []
        points = [src_plane.PointAt(x, y, 0.0) for x, y in pts]
        if len(points) > 1:
            polyline = rg.PolylineCurve(points)
            lengths = [points[i].DistanceTo(points[i + 1]) for i in range(len(points) - 1)]
            print("[pica_core] %d points, steps %.3g to %.3g long"
                  % (len(points), min(lengths), max(lengths)))
