"""Write the seeded segment sets with the repo's own generator
(benchmarks/python/cases.make_segments), so seed s here is seed s there.

    python gen.py <out_dir>
"""
import os
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "python"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "src"))
from cases import make_segments  # noqa: E402

SIZES = [1000, 2000, 5000, 12000, 25000, 50000]
SEEDS = [1, 2, 3]

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
for n in SIZES:
    for seed in SEEDS:
        with open(os.path.join(out, "seg_n%d_s%d.bin" % (n, seed)), "wb") as f:
            for s in make_segments(n, seed=seed):
                f.write(struct.pack("<6d", s.x0, s.y0, 0.0, s.x1, s.y1, 0.0))
