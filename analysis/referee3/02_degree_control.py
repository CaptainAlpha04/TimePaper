"""
02  Is "closed shapes help" just "more neighbours"?   (third review)

Phase 18 A3: closed shapes beat the open ball by 9 to 16 points at J = 0.01 to 0.1. The ball's
regions have 4.8 neighbours on average, the torus 6.0. Control: the torus grid with links removed
at random until it also has 4.8 neighbours (kept connected), and the ball with extra random links
added until it has 6.0. Same universes (seeds) as Phase 18. Labels: numerical.
"""
import os, sys, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.join(HERE, "..", "topology")
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(HERE, "..", "align"))
import importlib
A3 = importlib.import_module("03_births_on_shapes")
from atools import Tee, count_large

P18 = {  # Phase 18 one-block shares (D = 5, 9, 12), from 03_births_on_shapes_output.txt
    ("ball", 0.01): (2, 8, 8), ("T3", 0.01): (15, 29, 29),
    ("ball", 0.1): (67, 65, 67), ("T3", 0.1): (81, 92, 85)}


def adj(shape):
    A = (A3.nbmat(shape) > 0).astype(float)
    return A


def connected(A):
    n = len(A); seen = {0}; st = [0]
    while st:
        x = st.pop()
        for y in np.nonzero(A[x])[0]:
            if y not in seen:
                seen.add(int(y)); st.append(int(y))
    return len(seen) == n


def thin(A, target, rng):
    A = A.copy()
    while A.sum(1).mean() > target:
        i, j = rng.choice(np.argwhere(np.triu(A) > 0))
        A[i, j] = A[j, i] = 0
        if not connected(A):
            A[i, j] = A[j, i] = 1
    return A


def thicken(A, target, rng):
    A = A.copy(); n = len(A)
    while A.sum(1).mean() < target:
        i, j = rng.choice(n, 2, replace=False)
        A[i, j] = A[j, i] = 1
    return A


def install(name, A):
    A3.NB[name] = A / A.sum(1, keepdims=True)


def run(job):
    name, A, D, J = job
    install(name, A)
    res = []
    for hi, h in enumerate(A3.HS):
        for s in range(16):
            res.append(count_large(A3.universe(name, D, h, J, "one", 100000 * hi + 1000 * D + s)))
    return job[0], D, J, float(np.mean(np.array(res) == 3))


if __name__ == "__main__":
    t0 = time.time()
    rng = np.random.default_rng(3)
    graphs = {"T3 thinned to 4.8": thin(adj("T3"), 4.8, rng),
              "ball thickened to 6.0": thicken(adj("ball"), 6.0, rng)}
    J = [(n, A, D, Jv) for n, A in graphs.items() for D in A3.DS for Jv in (0.01, 0.1)]
    with Pool(4) as p:
        R = p.map(run, J, chunksize=1)
    out = Tee(os.path.join(HERE, "02_degree_control_output.txt"))
    out("Share with exactly 3 large directions, one-block start, D = 5 / 9 / 12 (48 universes each).")
    for Jv in (0.01, 0.1):
        out(f"J = {Jv:g}")
        out(f"   ball (Phase 18, 4.8 neighbours):       " + " / ".join(f"{x}%" for x in P18[('ball', Jv)]))
        out(f"   T3 (Phase 18, 6.0 neighbours):         " + " / ".join(f"{x}%" for x in P18[('T3', Jv)]))
        for n, A in graphs.items():
            row = [r[3] for r in R if r[0] == n and r[2] == Jv]
            out(f"   {n:22s} ({A.sum(1).mean():.1f}): " + " / ".join(f"{100*x:.0f}%" for x in row))
    out(f"(time {time.time()-t0:.0f}s)")
