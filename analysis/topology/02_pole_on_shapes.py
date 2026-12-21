"""
02  Can one pole live on each shape, and does local alignment find it?   (Phase 18, Part A2)

The pole is a proper frame (thread plus twist plane, fixed handedness) in the shape's own 3
directions. Start: an independent random pole in every block (many separate poles). Dynamics:
each block turns its pole toward the average of its neighbours' poles (carried over by the shape's
own transport), with noise that is lowered slowly to zero (anneal), then more sweeps with no noise.

Shapes (about 6,000 blocks each): ball (open grid, edges), T3, half-turn space, K x S1
(non-orientable), S3 (6,000 random points, 12 nearest neighbours), Poincare space S3 / I*
(6,000 orbit points). Plus S3 on the 600-cell (120 vertices, perfectly regular) as a grid check.

Reference = best exact pattern on the same grid:
  ball, T3 : uniform pole, energy 0
  halfturn : pole turning by a half turn about z over one trip along z (a screw), exact minimum
  KxS1     : uniform pole with the forced wall on the mirror gluing (mismatch 4 per link, exact
             lower bound, since a proper frame can never match its mirror image)
  S3, poincare : left Hopf frame (constant in local axes); on S3 the right Hopf frame has the same
             energy by symmetry.
Bar (pre-registered): zero defect links (mismatch above 1) and energy at most 1.05 x reference,
in at least 90% of runs.
Labels: every number here is numerical (toy lattice); the reference patterns are exact.
"""
import os, sys, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ttools import (cubic, round_graph, binary_icosahedral, relax, energy, edge_mismatch,
                    right_hopf_local, coherence)

sys.path.insert(0, os.path.join(HERE, "..", "align"))
from atools import Tee

NFLAT = 18
NROUND = 6000
RUNS = 20


def rz(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


def build(name, seed=12345):
    rng = np.random.default_rng(seed)
    if name in ("ball", "T3", "halfturn", "KxS1"):
        g = cubic(NFLAT, name)
    elif name == "S3":
        g = round_graph(NROUND, 12, rng)
    elif name == "poincare":
        g = round_graph(NROUND, 12, rng, quotient=True)
    elif name == "S3_600cell":
        g = round_graph(120, 12, rng, pts=binary_icosahedral())
    N = g["idx"].shape[0]
    I = np.tile(np.eye(3), (N, 1, 1))
    if name == "halfturn":
        z = np.indices((NFLAT,) * 3)[2].reshape(-1)
        ref = np.stack([rz(np.pi * (zz + 0.5) / NFLAT - np.pi / 2) for zz in z])
        # check it satisfies the gluing best: compare with the opposite twist, keep the lower
        alt = np.stack([rz(-np.pi * (zz + 0.5) / NFLAT + np.pi / 2) for zz in z])
        ref = ref if energy(g, ref) <= energy(g, alt) else alt
    else:
        ref = I
    g["Eref"] = energy(g, ref)
    return g


GRAPHS = {}


def get(name):
    if name not in GRAPHS:
        GRAPHS[name] = build(name)
    return GRAPHS[name]


def run(job):
    name, mode, seed = job
    g = get(name)
    rng = np.random.default_rng(seed)
    if mode == "slow":
        G = relax(g, rng, sweeps_anneal=1500, sweeps_cold=300, sigma0=0.5)
    else:  # fast quench
        G = relax(g, rng, sweeps_anneal=150, sweeps_cold=300, sigma0=1.0)
    m = edge_mismatch(g, G)
    N = len(G)
    out = dict(E=energy(g, G), Eref=g["Eref"], N=N, defects=int(np.nansum(m > 1)))
    if g["kind"] == "round":
        out["L"] = coherence(G)
        if not g["quotient"]:
            A, _ = right_hopf_local(g["X"])
            out["R"] = coherence(np.einsum("nji,njk->nik", A, G))
    else:
        out["coh"] = coherence(G)
    if name == "KxS1":
        out["forced_wall_links"] = int(2 * NFLAT ** 2)
    return job, out


def passed(o):
    if o["Eref"] < 1e-9:
        return o["defects"] == 0 and o["E"] / o["N"] < 1e-3
    return o["defects"] == 0 and o["E"] <= 1.05 * o["Eref"]


if __name__ == "__main__":
    t0 = time.time()
    shapes = ["ball", "T3", "halfturn", "KxS1", "S3", "poincare", "S3_600cell"]
    J = [(s, "slow", k) for s in shapes for k in range(RUNS)]
    J += [(s, "fast", 1000 + k) for s in shapes for k in range(10)]
    with Pool(4) as pool:
        R = dict(pool.imap_unordered(run, J, chunksize=2))
    out = Tee(os.path.join(HERE, "02_pole_on_shapes_output.txt"))
    out("Pole as a frame field in the shape's own directions, random independent start.")
    out("E/ref: final misalignment over the best exact pattern on the same grid (flat shapes with")
    out("reference 0 show E per block). defects: links misaligned by more than about 41 degrees.")
    out("Bar: no defects and E <= 1.05 ref in >= 90% of runs.\n")
    for mode, nruns in (("slow", RUNS), ("fast", 10)):
        out(f"--- {mode} {'anneal (1500 sweeps)' if mode == 'slow' else 'quench (150 sweeps)'} ---")
        for s in shapes:
            os_ = [R[(s, mode, (0 if mode == 'slow' else 1000) + k)] for k in range(nruns)]
            p = np.mean([passed(o) for o in os_])
            if os_[0]["Eref"] < 1e-9:
                e = np.array([o["E"] / o["N"] for o in os_]); etxt = f"E/block median {np.median(e):.2e}"
            else:
                e = np.array([o["E"] / o["Eref"] for o in os_]); etxt = f"E/ref median {np.median(e):.3f} (min {e.min():.3f}, max {e.max():.3f})"
            d = np.array([o["defects"] for o in os_])
            line = f"{s:11s} blocks {os_[0]['N']:5d}  pass {p:4.0%}  {etxt}  defect links median {int(np.median(d))} (max {d.max()})"
            if "L" in os_[0]:
                Ls = np.array([o["L"] for o in os_])
                line += f"  left-Hopf coherence median {np.median(Ls):.3f}"
                if "R" in os_[0]:
                    Rs = np.array([o["R"] for o in os_])
                    line += f", right {np.median(Rs):.3f}; runs ending left / right (coherence > 0.95): {np.sum(Ls > 0.95)} / {np.sum(Rs > 0.95)}"
            if s == "KxS1":
                line += f"  (forced wall: {os_[0]['forced_wall_links']} links)"
            out(line)
        out()
    out(f"(total time {time.time()-t0:.0f}s on 4 CPUs)")
