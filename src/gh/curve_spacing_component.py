"""
Curve Spacing Component for Pica
GH entry point: how far each point along polyline A is from polyline B (curve_spacing, pure Python).

Inputs:  curve_a (item) -- the polyline sampled; curve_b (item) -- the polyline measured to;
         step -- longest interval between samples along A, > 0, no default;
         max_spacing -- largest spacing allowed, > 0, no default.
Outputs: samples, closest (points on B), distances, over (bool per sample),
         min_distance, max_distance, mean_distance.

A and B must already be polylines: turn a curve into one with Grasshopper's own
components first. The distance is a straight line from A to B, one way only.
"""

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

_reload.unload_modules("pica_core.curve_spacing")

from pica_core.curve_spacing import curve_spacing


def _optional(name, default):
    """Unconnected optional GH input (missing or None) reads as default."""
    value = globals().get(name)
    return default if value is None else value


def _vertices(curve, name):
    """A polyline's vertices as flat [x, y, z, ...] and its length, or None with a message."""
    if curve is None:
        print("[pica_core] %s is not connected -- nothing was computed." % name)
        return None
    if isinstance(curve, rg.Polyline):
        pl = curve
    else:
        ok, pl = curve.TryGetPolyline() if hasattr(curve, "TryGetPolyline") else (False, None)
        if not ok or pl is None:
            print("[pica_core] %s is not a polyline -- nothing was computed. Turn it into one "
                  "first with Grasshopper's own components (for example Divide Curve, then "
                  "PolyLine)." % name)
            return None
    flat = [v for i in range(pl.Count) for v in (pl[i].X, pl[i].Y, pl[i].Z)]
    return flat, pl.Length


def _to_points(flat):
    return [rg.Point3d(flat[i], flat[i + 1], flat[i + 2]) for i in range(0, len(flat), 3)]


if __name__ == "__main__":
    samples, closest, distances, over = [], [], [], []
    min_distance = max_distance = mean_distance = None

    got_a = _vertices(_optional("curve_a", None), "A")
    got_b = _vertices(_optional("curve_b", None), "B")
    st = _optional("step", None)
    mx = _optional("max_spacing", None)
    missing = [n for n, v in (("step", st), ("max_spacing", mx)) if v is None]

    if missing:
        print("[pica_core] %s not connected -- it has no default, nothing was computed."
              % " and ".join(missing))
    elif got_a is not None and got_b is not None:
        try:
            result = curve_spacing(got_a[0], got_b[0], float(st), float(mx))
        except ValueError as e:
            print("[pica_core] %s" % e)
        else:
            samples = _to_points(result.samples)
            closest = _to_points(result.closest)
            distances = result.distances
            over = result.over
            min_distance = result.min_distance
            max_distance = result.max_distance
            mean_distance = result.mean_distance
            print("[pica_core] %d samples along A, %.4g apart; distance to B %.4g to %.4g, "
                  "mean %.4g; %d over %g"
                  % (len(samples), got_a[1] / (len(samples) - 1), min_distance,
                     max_distance, mean_distance, sum(over), float(mx)))
