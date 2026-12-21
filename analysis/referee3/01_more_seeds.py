"""
01  Are the 85% / 90% calls in Phase 18 A2 real?   (third review)

Phase 18 A2 called ball 85% (fail), half-turn 90% (pass) and Poincare 90% (pass) from 20 runs each,
against a 90% bar. 18 of 20 against 17 of 20 is one run. Here: 20 fresh seeds per shape (seeds
5000+, never used before), same settings, then the pooled 40-run share with a 95% Wilson interval.
Labels: numerical.
"""
import os, sys, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.join(HERE, "..", "topology")
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(HERE, "..", "align"))
import importlib
A2 = importlib.import_module("02_pole_on_shapes")
from atools import Tee

OLD = {"ball": 17, "T3": 20, "halfturn": 18, "poincare": 18}


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def job(j):
    (name, mode, seed), o = A2.run(j)
    return name, A2.passed(o)


if __name__ == "__main__":
    t0 = time.time()
    J = [(s, "slow", 5000 + k) for s in OLD for k in range(20)]
    with Pool(4) as p:
        R = p.map(job, J, chunksize=1)
    out = Tee(os.path.join(HERE, "01_more_seeds_output.txt"))
    out("Shape      first 20   new 20   pooled 40   95% interval   verdict against the 90% bar")
    for s in OLD:
        k = sum(ok for n, ok in R if n == s)
        tot = k + OLD[s]
        lo, hi = wilson(tot, 40)
        v = "clearly above" if lo >= 0.9 else ("clearly below" if hi < 0.9 else "cannot tell")
        out(f"{s:10s} {OLD[s]:5d}/20 {k:6d}/20 {tot:7d}/40    {lo:.2f} to {hi:.2f}   {v}")
    out(f"(time {time.time()-t0:.0f}s)")
