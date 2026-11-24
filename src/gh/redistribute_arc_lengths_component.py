"""
Redistribute Arc Lengths Component for Pica
GH entry point: arc-length density redistribution (geometry_utils.redistribute_arc_lengths_native).
"""

import os
import sys

import ghpythonlib.treehelpers as th

try:
    import pica_core
except ImportError:
    _SRC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if _SRC not in sys.path:
        sys.path.insert(0, _SRC)

from pica_core import _reload

_reload.unload_modules("pica_core.misc")
_reload.unload_modules("pica_core.geometry_utils")

from pica_core.geometry_utils import redistribute_arc_lengths_native


if __name__ == "__main__":
    nested_arc_lengths = th.tree_to_list(arc_lengths_tree)  # type: ignore

    try:
        nested_corners = th.tree_to_list(corner_indices_tree)
    except Exception:
        nested_corners = None

    out_nested_arc_lengths = []

    for i, arc_lengths in enumerate(nested_arc_lengths):
        corners = nested_corners[i] if nested_corners is not None else None
        new_arc_lengths = redistribute_arc_lengths_native(arc_lengths, low, high, mode, flat_pct,
                                                   corner_indices=corners)
        out_nested_arc_lengths.append(new_arc_lengths)

    out_arc_lengths_tree = th.list_to_tree(out_nested_arc_lengths)
