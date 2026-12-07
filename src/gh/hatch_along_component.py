"""
Hatch Along Component for Pica
GH entry point: cells, lines and per-cell paths over one closed region, cut along given fill
lines (geometry_utils.hatch_along_native: coverage_along.decompose_along and fill_along in C++).
"""

import os
import sys

import Rhino.Geometry as rg
from Grasshopper import DataTree
from Grasshopper.Kernel.Data import GH_Path

try:
    import pica_core
    import rhino_utils
except ImportError:
    _SRC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if _SRC not in sys.path:
        sys.path.insert(0, _SRC)

from pica_core import _reload

_reload.unload_modules("pica_core.coverage_path")
_reload.unload_modules("pica_core.coverage_along")
_reload.unload_modules("pica_core.misc")
_reload.unload_modules("pica_core.geometry_utils")
_reload.unload_modules("rhino_utils.plane_rings")

from pica_core.geometry_utils import hatch_along_native
from rhino_utils.plane_rings import resolve_chord_tolerance, to_polylines, to_rings


def _optional(name, default):
    """Unconnected optional GH input (missing or None) reads as default."""
    value = globals().get(name)
    return default if value is None else value


if __name__ == "__main__":
    src_plane = _optional("plane", rg.Plane.WorldXY)
    walk = int(_optional("direction", 0))
    stretch = float(_optional("reach", 0.0))
    chord_tol = resolve_chord_tolerance(_optional("chord_tolerance", 0.0))

    raw = list(curves) if curves else []  # type: ignore
    raw_lines = list(fill_curves) if fill_curves else []  # type: ignore
    rings, rejected = to_rings(raw, src_plane, chord_tol)
    polylines, bad_lines = to_polylines(raw_lines, src_plane, chord_tol)

    cells, paths = [], []
    # Built manually: th.list_to_tree() returns None past ~5000 items.
    lines = DataTree[object]()

    def at(p):
        return src_plane.PointAt(p[0], p[1], 0.0)

    if not raw:
        print("[pica_core] no curves reached the curves input -- nothing was computed.")
    elif not raw_lines:
        print("[pica_core] no curves reached the fill_curves input -- nothing was computed.")
    elif rejected:
        # One region is one input; a bad ring refuses the whole thing.
        print("[pica_core] %d of %d input curves are missing, open, or could not "
              "be flattened (indices %s) -- nothing was computed."
              % (len(rejected), len(raw), rejected[:20]))
    elif bad_lines:
        # Their order is their meaning: a missing one would renumber the rest.
        print("[pica_core] %d of %d fill curves are missing or could not be flattened "
              "(indices %s) -- nothing was computed."
              % (len(bad_lines), len(raw_lines), bad_lines[:20]))
    elif rings:
        try:
            if walk not in (0, 1, 2, 3):
                raise ValueError("direction must be 0, 1, 2 or 3")
            dec, fills = hatch_along_native(rings, polylines, reach=stretch)
        except (ValueError, NameError, TypeError) as e:
            print("[pica_core] %s" % e)
            dec = None

        if dec is not None:
            for cell in dec.cells:
                world = [at(p) for p in cell.outline]
                world.append(world[0])
                cells.append(rg.PolylineCurve(world))
            for f in fills:
                branch = GH_Path(f.cell)
                lines.EnsurePath(branch)
                for line in f.lines:
                    lines.Add(rg.PolylineCurve([at(p) for p in line]), branch)
                world = [at(p) for p in f.walks[walk]]
                paths.append(rg.PolylineCurve(world) if len(world) > 1 else None)
            print("[pica_core] %d cells, %d lines" % (len(dec.cells), sum(len(f.lines) for f in fills)))
