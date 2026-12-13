"""
03  Growth with one flip per birth  (Phase 15, part C)

The toy universe of Phases 10-14 (ftools.universe). A setting "gives 3" when a universe ends with
exactly 3 directions larger than 30 blocks. Each line: the share of 16 universes ending with
2, 3, 4, ... large directions.

Gates (see ftools):
  none        no ceiling (Phase 13 alone)
  budget B=2  counting route: a birth must feed every ripple shape on the wide directions and one
              flip of a two-state pole feeds at most 2 (B read off the pole, part A1)
  hand        symmetry route: the pole is a screw-like thread along direction 0; a birth is allowed
              only while left and right stay different states (part B1)
  hand+tens   the same thread, but with energy per length, so births along it are forbidden

C1  [numerical] standard runs, D = 5, 9, 12, start from one block (Ali) or 2-6 blocks.
C2  [numerical] slow growth (h = 0.001, 0.0005), which Phases 11-14 needed ~9 small directions for.
C3  [numerical] the ruler that defines "wide" (Phase 14's open question): 1, 2, 3, 5, 10 blocks.
C4  [numerical] together with Phase 10's wound poles (W pairs per direction).
"""
import os, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ftools import Tee, universe, count_large

GATES = {"none": (0, 0.0, 0), "budget B=2": (6, 2.0, 0), "hand": (8, 0.0, 0), "hand+tens": (8, 0.0, 1)}


def run(job):
    name, D, W, h, L0, par2, T = job
    g, B, tens = GATES[name]
    res = []
    for s in range(16):
        L, t, t3 = universe(D, W, h, g, B, par2, 0, tens, 1.0, L0, 200, T, 97 * s + 11 + 7 * D, 30)
        res.append(count_large(L))
    return job, res


def fmt(res):
    res = np.array(res)
    keys = sorted(set(res.tolist()))
    return "  ".join(f"{k}:{np.mean(res == k):.2f}" for k in keys)


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "03_growth_output.txt"))
    jobs = []
    for name in GATES:
        for D in (5, 9, 12):
            for L0 in (1, 0):
                for h in (0.003, 0.008, 0.02):
                    jobs.append((name, D, 0, h, L0, 1.0, 60000))
    for name in GATES:
        for h in (0.001, 0.0005):
            for L0 in (1, 0):
                jobs.append((name, 9, 0, h, L0, 1.0, 120000))
    for name in ("budget B=2", "hand"):
        for par2 in (1.0, 2.0, 3.0, 5.0, 10.0):
            for L0 in (1, 0):
                jobs.append((name, 9, 0, 0.008, L0, par2, 60000))
    for name in ("none", "budget B=2", "hand"):
        for W in (1, 2):
            for L0 in (1, 0):
                for h in (0.003, 0.008):
                    jobs.append((name, 9, W, h, L0, 1.0, 60000))
    with Pool(4) as p:
        R = dict(p.map(run, jobs))

    out("C1. Standard runs, no wound poles: share of 16 universes by number of large directions  [numerical]")
    for name in GATES:
        for D in (5, 9, 12):
            for L0 in (1, 0):
                agg = sum((R[(name, D, 0, h, L0, 1.0, 60000)] for h in (0.003, 0.008, 0.02)), [])
                start = "one block " if L0 == 1 else "2-6 blocks"
                out(f"    {name:11s} D = {D:2d}, start {start}: {fmt(agg)}   (48 universes, h = 0.003/0.008/0.02)")
    out("\nC2. Slow growth, D = 9  [numerical]")
    for name in GATES:
        for h in (0.001, 0.0005):
            for L0 in (1, 0):
                start = "one block " if L0 == 1 else "2-6 blocks"
                out(f"    {name:11s} h = {h:<6} start {start}: {fmt(R[(name, 9, 0, h, L0, 1.0, 120000)])}")
    out("\nC3. Ruler for 'wide', D = 9, h = 0.008  [numerical]")
    for name in ("budget B=2", "hand"):
        for par2 in (1.0, 2.0, 3.0, 5.0, 10.0):
            for L0 in (1, 0):
                start = "one block " if L0 == 1 else "2-6 blocks"
                out(f"    {name:11s} ruler {par2:>4} blocks, start {start}: {fmt(R[(name, 9, 0, 0.008, L0, par2, 60000)])}")
    out("\nC4. With Phase 10's wound poles, D = 9  [numerical]")
    for name in ("none", "budget B=2", "hand"):
        for W in (1, 2):
            for L0 in (1, 0):
                agg = sum((R[(name, 9, W, h, L0, 1.0, 60000)] for h in (0.003, 0.008)), [])
                start = "one block " if L0 == 1 else "2-6 blocks"
                out(f"    {name:11s} W = {W}, start {start}: {fmt(agg)}   (32 universes)")
