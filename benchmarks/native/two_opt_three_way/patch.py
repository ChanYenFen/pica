"""Copy the two sort_curves sources into <build_dir> with measurement probes
inserted, and nothing else changed. Every insertion must match exactly once,
or this stops.

    python patch.py <build_dir>

  v_archive.cpp  native/archive/sort_curves_v2_with_windowed_2opt.cpp
                 (two_opt_mode 1 = exhaustive, 2 = windowed)
  v_pruned.cpp   native/sort_curves.cpp (the current, pruned search)
"""
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NATIVE = os.path.join(HERE, "..", "..", "..", "src", "pica_core", "native")
out = sys.argv[1]
os.makedirs(out, exist_ok=True)


def sub(src, old, new):
    assert src.count(old) == 1, (old, src.count(old))
    return src.replace(old, new)


s = open(os.path.join(NATIVE, "sort_curves.cpp")).read()
s = sub(s, '#include "nanoflann.hpp"\n', '#include "probes.h"\n#include "nanoflann.hpp"\n')
s = sub(s, "    // --- 2-opt ---\n", "    PROBE_GREEDY_DONE();\n    // --- 2-opt ---\n")
s = sub(s, "        auto try_move = [&](int i, int j) -> bool {\n",
           "        auto try_move = [&](int i, int j) -> bool {\n            PROBE_PAIR();\n")
s = sub(s, "            improved = false;\n            ++passes;\n",
           "            improved = false;\n            ++passes;\n            PROBE_PASS();\n")
s = sub(s, "    // --- Travel segments ---\n", "    PROBE_TWOOPT_DONE();\n    // --- Travel segments ---\n")
open(os.path.join(out, "v_pruned.cpp"), "w").write(s)

s = open(os.path.join(NATIVE, "archive", "sort_curves_v2_with_windowed_2opt.cpp")).read()
s = sub(s, '#include "nanoflann.hpp"\n', '#include "probes.h"\n#include "nanoflann.hpp"\n')
s = sub(s, "    // --- Step 4: 2-opt post-processing ---\n",
           "    PROBE_GREEDY_DONE();\n    // --- Step 4: 2-opt post-processing ---\n")
s = sub(s, "                improved = false;\n                ++passes;\n",
           "                improved = false;\n                ++passes;\n                PROBE_PASS();\n")
s = sub(s, "            improved = false;\n            ++passes;\n",
           "            improved = false;\n            ++passes;\n            PROBE_PASS();\n")
s = sub(s, "                    for (int j = i + 2; j < n; ++j) {\n",
           "                    for (int j = i + 2; j < n; ++j) {\n                        PROBE_PAIR();\n")
s = sub(s, "                        continue;  // adjacent/self -- not a valid 2-opt pair\n                    }\n",
           "                        continue;  // adjacent/self -- not a valid 2-opt pair\n                    }\n                    PROBE_PAIR();\n")
s = sub(s, "    // --- Step 5: travel-segment", "    PROBE_TWOOPT_DONE();\n    // --- Step 5: travel-segment")
open(os.path.join(out, "v_archive.cpp"), "w").write(s)

for h in ("nanoflann.hpp", "nearest_unused.hpp"):
    shutil.copy(os.path.join(NATIVE, h), out)
shutil.copy(os.path.join(HERE, "probes.h"), out)
