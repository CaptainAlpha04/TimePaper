"""
05  Let the ceiling rules run wild  (Phase 14, part G)

Every ceiling arm in ctools (1 shared budget, 2 ripple-shape budget, 3 Casimir-like cost,
4 collapse feedback, 6 ripple budget with a ruler) with random constants, random number of
small directions D = 5..10, random birth rate h, and poles W = 0 (none), 1, 2, 6.
A setting "gives 3" if at least 12 of its 16 universes end with exactly 3 large directions.

G1  Which arms give 3, and with or without poles  [numerical]
G2  Do the arms that give 3 rescue Ali's single-block start (L0 = 1) and slow growth
    (h = 0.0005, 0.001)  [numerical]
"""
import os, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ctools import Tee, universe, count_large

NAMES = {0: "none (Phase 13)", 1: "shared budget", 2: "ripple-shape budget", 3: "Casimir-like cost",
         4: "collapse feedback", 6: "ripple budget + ruler"}


def draw(rng):
    cm = int(rng.choice([0, 1, 2, 3, 4, 6]))
    par = {0: 0.0, 1: 0.0, 2: rng.uniform(0, 30), 3: 10 ** rng.uniform(-1, 2),
           4: 1 - 10 ** rng.uniform(-3, 0), 6: rng.uniform(0, 30)}[cm]
    par2 = rng.uniform(4, 40)
    D = int(rng.integers(5, 11))
    W = int(rng.choice([0, 1, 2, 6]))
    h = 10 ** rng.uniform(np.log10(0.002), np.log10(0.02))
    return (cm, par, par2, D, W, h, 3)


def run(job):
    cm, par, par2, D, W, h, L0 = job
    b = [count_large(universe(D, W, h, 1, cm, par, par2, 1.0, L0, 200, 60000, 7919 * s + 13, 30)[0]) for s in range(16)]
    return job, b


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "05_wild_scan_output.txt"))
    rng = np.random.default_rng(14)
    jobs = [draw(rng) for _ in range(480)]
    with Pool(4) as p:
        R = p.map(run, jobs)
    out("G1. Random ceiling rules: share of settings that give 3 (>= 12 of 16 universes end with exactly 3)")
    out("    arm                    | no poles (W=0)   | weak poles (W=1) | Phase 10 poles (W=2) | many poles (W=6)")
    for cm in (0, 1, 2, 3, 4, 6):
        row = []
        for W in (0, 1, 2, 6):
            sel = [np.mean(np.array(b) == 3) >= 0.75 for (j, b) in R if j[0] == cm and j[4] == W]
            row.append(f"{np.sum(sel):3d} / {len(sel):3d}")
        out(f"    {NAMES[cm]:22s} | " + " | ".join(f"{x:16s}" for x in row))
    out("\n    Settings without poles that gave 3:")
    hits = [(j, b) for (j, b) in R if j[4] == 0 and np.mean(np.array(b) == 3) >= 0.75]
    for j, b in hits:
        cm, par, par2, D, W, h, L0 = j
        out(f"      {NAMES[cm]:22s} par {par:6.2f} ruler {par2:5.1f} D {D:2d} h {h:.4f}: {np.mean(np.array(b) == 3):.2f}")
    if not hits:
        out("      none")
    # robustness of the ruler arm: fix its window, vary D, h, ruler
    out("\n    Ripple budget + ruler without poles, budget 3 (inside the window 2 <= B < 5), ruler and D varied:")
    jobs2 = [(6, 3.0, r, D, 0, h, 3) for r in (5.0, 10.0, 20.0) for D in (5, 9) for h in (0.003, 0.008, 0.02)]
    with Pool(4) as p:
        R2 = dict(p.map(run, jobs2))
    for r in (5.0, 10.0, 20.0):
        out(f"      ruler {r:4.0f}: " + "  ".join(f"D{D} h{h}: {np.mean(np.array(R2[(6, 3.0, r, D, 0, h, 3)]) == 3):.2f}"
                                          for D in (5, 9) for h in (0.003, 0.008, 0.02)))

    out("\nG2. Single-block start (L0 = 1) and slow growth, each arm at a setting that gives 3 at the")
    out("    standard start, D = 9  [numerical; share of 16 universes ending with exactly 3 large]")
    arms = [(0, 0.0, 10.0, 2), (1, 0.0, 10.0, 2), (3, 1.0, 10.0, 2), (4, 0.85, 10.0, 2), (6, 3.0, 10.0, 0), (6, 3.0, 10.0, 2)]
    jobs3 = []
    for cm, par, par2, W in arms:
        for L0, h in ((3, 0.008), (1, 0.008), (2, 0.008), (3, 0.001), (3, 0.0005)):
            jobs3.append((cm, par, par2, 9, W, h, L0))
    with Pool(4) as p:
        R3 = dict(p.map(run, jobs3))
    out("    arm                    poles | standard | L0 = 1 | L0 = 2 | h = 0.001 | h = 0.0005")
    for cm, par, par2, W in arms:
        v = [np.mean(np.array(R3[(cm, par, par2, 9, W, h, L0)]) == 3) for L0, h in ((3, 0.008), (1, 0.008), (2, 0.008), (3, 0.001), (3, 0.0005))]
        out(f"    {NAMES[cm]:22s} W={W}  |   {v[0]:4.2f}   |  {v[1]:4.2f}  |  {v[2]:4.2f}  |   {v[3]:4.2f}    |   {v[4]:4.2f}")
    out("    detail (large-direction counts of the 16 universes) for the Phase 10 poles, L0 = 1 and h = 0.0005:")
    out(f"      L0 = 1:     {sorted(R3[(0, 0.0, 10.0, 9, 2, 0.008, 1)])}")
    out(f"      h = 0.0005: {sorted(R3[(0, 0.0, 10.0, 9, 2, 0.0005, 3)])}")
