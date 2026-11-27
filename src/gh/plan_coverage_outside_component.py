"""
Plan Coverage Outside Component for Pica
GH entry point: one path over a closed region, every travel outside it, clear by a clearance
(geometry_utils.plan_coverage_outside_native).
"""

import math
import os
import time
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

_reload.unload_modules("pica_core.coverage_path")
_reload.unload_modules("pica_core.misc")
_reload.unload_modules("pica_core.geometry_utils")
_reload.unload_modules("rhino_utils.plane_rings")

from pica_core.coverage_path import FILL, KICKS, ZIGZAG, Coverage
from pica_core.geometry_utils import plan_coverage_outside_native
from rhino_utils.plane_rings import resolve_chord_tolerance, to_rings


def _optional(name, default):
    """Unconnected optional GH input (missing or None) reads as default."""
    value = globals().get(name)
    return default if value is None else value


def _polyline(points, src_plane):
    world = [src_plane.PointAt(x, y, 0.0) for x, y in points]
    return rg.PolylineCurve(world) if len(world) > 1 else None


if __name__ == "__main__":
    src_plane = _optional("plane", rg.Plane.WorldXY)
    sweep = math.radians(float(_optional("angle", 0.0)))
    grid_phase = float(_optional("phase", 0.0))
    link_mode = int(_optional("link", ZIGZAG))
    turn = math.radians(float(_optional("extend_angle", 0.0)))
    restarts = int(_optional("kicks", KICKS))
    chord_tol = resolve_chord_tolerance(_optional("chord_tolerance", 0.0))

    t0 = time.perf_counter()
    raw = list(curves) if curves else []  # type: ignore
    rings, rejected = to_rings(raw, src_plane, chord_tol)

    # Outputs: path, fills, travels (one per fill, None where none leads in),
    # coverage (for Resample On Lattice).
    path, fills, travels, coverage = None, [], [], None

    if not raw:
        print("[pica_core] no curves reached the curves input -- nothing was computed.")
    elif rejected:
        # One region is one input; a bad ring refuses the whole thing.
        print("[pica_core] %d of %d input curves are missing, open, or could not "
              "be flattened (indices %s) -- nothing was computed."
              % (len(rejected), len(raw), rejected[:20]))
    elif rings:
        try:
            # Unconnected, the start is the plane's origin.
            origin = (0.0, 0.0)
            point = globals().get("start")
            if point is not None:
                ok, lp = src_plane.RemapToPlaneSpace(point)
                origin = (lp.X, lp.Y) if ok else (point.X, point.Y)
            _, _, result = plan_coverage_outside_native(
                rings, float(spacing), float(clearance), angle=sweep,  # type: ignore
                phase=grid_phase, link=link_mode, extend_angle=turn, start=origin, kicks=restarts)
        except (ValueError, NameError, TypeError) as e:
            print("[pica_core] %s" % e)
            result = None

        if result is not None:
            path = _polyline(result.path, src_plane)
            into = None
            for piece in result.pieces:
                if piece.kind == FILL:
                    fills.append(_polyline(piece.points, src_plane))
                    travels.append(into)
                    into = None
                else:
                    into = _polyline(piece.points, src_plane)
            coverage = Coverage(result, float(spacing), sweep, grid_phase, src_plane)  # type: ignore
            print("[pica_core] %d fills in order, %d pieces, travel %.4g, %.2f s"
                  % (len(result.order), len(result.pieces), result.travel_length,
                     time.perf_counter() - t0))
            split = len(set(cell for cell, _, _ in result.parts.values()))
            if split:
                print("[pica_core] %d cell(s) filled in parts, so that the path can reach "
                      "every cell" % split)
