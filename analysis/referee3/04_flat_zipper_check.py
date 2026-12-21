"""
04  Does Phase 18's flat zipper (k = 4) actually build flat space before it breaks?   (third review)

In flat cubic space every vertex touches at most 8 blocks and every edge at most 4. If the zipper
followed flat space, no vertex would ever exceed 8 corners and no edge would exceed 4 blocks before
the run stops. Grow with the same rule and seeds as Phase 18 B2 (k = 4), and record, at the last
consistent state, the largest number of block corners on one vertex and the number of overfull
edges. Labels: numerical.
"""
import os, sys
import numpy as np
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "topology")); sys.path.insert(0, os.path.join(HERE, "..", "align"))
from b2lib import grow_zip
from atools import Tee

out = Tee(os.path.join(HERE, "04_flat_zipper_check_output.txt"))
rows = []
for s in range(20):
    X, status, over = grow_zip(lambda r: 4, 2000, np.random.default_rng(s))
    cnt = Counter()
    for cu in X.cubes:
        for v in cu:
            cnt[X.find(v)] += 1
    emax = max(len(v) for v in X.edge_map.values())
    rows.append((len(X.cubes), max(cnt.values()), emax, over, status[:40]))
for r in rows:
    out(f"   blocks {r[0]:4d}  most corners on one vertex {r[1]:3d} (flat: <= 8)  most blocks on one edge {r[2]:2d} "
        f"(flat: <= 4)  overfull edges {r[3]:3d}  stop: {r[4]}")
bad = sum(1 for r in rows if r[1] > 8 or r[2] > 4)
out(f"Runs that left flat geometry before stopping: {bad} of 20")
