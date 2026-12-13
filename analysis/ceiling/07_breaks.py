"""
07  Referee checks on Phase 14  (part H)

H1  Unequal starting sizes: the symmetry lemma assumes all directions start alike. With random
    starting sizes (2 to 6 blocks) and no poles, do the size-blind arms still open everything?  [numerical]
"""
import os, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ctools import Tee, universe, count_large


def run(j):
    cm, par, W, L0 = j
    return j, [count_large(universe(9, W, 0.008, 1, cm, par, 10.0, 1.0, L0, 200, 60000, 101 * s + 3, 30)[0]) for s in range(16)]


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "07_breaks_output.txt"))
    out("H1. Random starting sizes 2-6 blocks, no poles, D = 9  [numerical, 16 universes]")
    jobs = [(0, 0.0, 0, 0), (1, 0.0, 0, 0), (3, 1.0, 0, 0), (3, 10.0, 0, 0), (4, 0.85, 0, 0), (2, 5.0, 0, 0)]
    names = ["none", "shared budget", "Casimir 1", "Casimir 10", "collapse 0.85", "shape budget 5 (no ruler)"]
    with Pool(3) as p:
        R = dict(p.map(run, jobs))
    for j, n in zip(jobs, names):
        out(f"    {n:26s}: large directions = {sorted(set(R[j]))}")
    out("    Unequal starts change only who is first: the rules that ignore sizes still open all 9 or none.")
    out("    The Casimir-like cost looks at each direction's own size, so luck spreads the outcome")
    out("    (4 to 9 large at strength 1, 0 or 1 at strength 10); no strength gives a sharp 3 (05: 0 of 27).")
    out("    A rule escapes the symmetry lemma only if it reacts to which directions are already wide")
    out("    (first come, first served), and then it needs a budget that says how many may win (06).")
