"""
03  Side branches and robustness   (Phase 17)

A  [numerical] Assumption 4 (small directions cannot be mirrored): branch B (each small circle
   may be reflected) against branch A, for the fixed pole (on axes and at a random direction) and
   the stretched pole, D = 9, one-block start, eps = 1e-2.
B  [numerical] A generic handed body (no symmetry of its own) instead of the screw, stretched
   pole and fixed pole, D = 9, every eps.
C  [numerical] Alternate branch "births follow the pole" with the gate off: D = 5, 9, 12, 20;
   h = 0.001 to 0.02; rulers 1, 3, 10; one-block and 2 to 6 block starts.
D  [numerical] Same branch with other pole shapes: the number of large directions it gives is the
   number of directions the shape fills (thread end 1, flat spiral 2, screw 3, twisted sheet 4).
E  [numerical] Births follow a pole that is not carried by the medium (never turns).
F  [numerical] Several poles with independent random directions, all carried by the same medium,
   births following their average (does more than one pole spoil the selection?).
Every line: 48 universes (16 per growth rate) unless stated.
"""
import os, sys, itertools, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "shapes"))
from atools import Body, screw, generic_handed_body, universe, count_large, Tee
import stools

BODIES = {
    "screw": Body(screw()),
    "generic handed body": Body(generic_handed_body()),
    "thread end": Body(stools.thread_end()),
    "flat spiral": Body(stools.planar_spiral()),
    "twisted sheet": Body(stools.twisted_sheet()),
}
HS = (0.003, 0.008, 0.02)


def run(job):
    tag, bname, rule, par, frame0, gate, branch, eps, D, ruler, start, hs, npoles = job
    res = []
    for hi, h in enumerate(hs):
        for s in range(48 // len(hs)):
            seed = 100000 * hi + 1000 * D + s
            L, stopped = universe(D, h, rule, par, eps, ruler, start, seed, BODIES[bname],
                                  branch=branch, gate=gate, frame0=frame0, npoles=npoles)
            res.append(count_large(L))
    return job, res


def jobs():
    J = []
    for branch in ("A", "B"):
        for rule, par, fr in (("fixed", 0.0, "axis"), ("fixed", 0.0, "haar"), ("stretch", 1.0, "haar")):
            for ruler in (1, 10):
                J.append(("A", "screw", rule, par, fr, True, branch, 1e-2, 9, ruler, "one", HS, 1))
    for rule in ("stretch", "fixed"):
        for eps in (1e-3, 1e-2, 1e-1):
            for ruler in (1, 10):
                J.append(("B", "generic handed body", rule, 1.0, "haar", True, "A", eps, 9, ruler, "one", HS, 1))
    for D in (5, 9, 12, 20):
        for ruler in (1, 3, 10):
            for start in ("one", "wide"):
                J.append(("C", "screw", "follow", 1.0, "haar", False, "A", 0.0, D, ruler, start, HS, 1))
        J.append(("C", "screw", "follow", 1.0, "haar", False, "A", 0.0, D, 1, "one", (0.001, 0.0005), 1))
    for bname in ("thread end", "flat spiral", "screw", "twisted sheet"):
        for D in (5, 9, 12):
            J.append(("D", bname, "follow", 1.0, "haar", False, "A", 0.0, D, 1, "one", HS, 1))
    for D in (5, 9, 12):
        J.append(("E", "screw", "followfixed", 1.0, "haar", False, "A", 0.0, D, 1, "one", HS, 1))
    for npoles in (2, 4, 16):
        for D in (5, 9, 12):
            J.append(("F", "screw", "follow", 1.0, "haar", False, "A", 0.0, D, 1, "one", HS, npoles))
    return J


def summarize(res):
    k = np.array(res)
    return "  ".join(f"{v}:{np.mean(k == v):.2f}" for v in sorted(set(k.tolist())))


if __name__ == "__main__":
    t0 = time.time()
    J = jobs()
    with Pool(4) as pool:
        R = dict(pool.imap_unordered(run, J))
    out = Tee(os.path.join(HERE, "03_branches_output.txt"))
    out("Share of universes ending with k directions above 30 blocks (k:share).")
    heads = {"A": "A. Branch A (rigid small directions) vs branch B (reflectable small circles)",
             "B": "B. Generic handed body instead of the screw (branch A)",
             "C": "C. Births follow the pole, pole carried by the medium, gate off",
             "D": "D. Births follow the pole, other pole shapes (gate off, ruler 1, one-block start)",
             "E": "E. Births follow a pole that never turns (gate off)",
             "F": "F. Several independent poles carried by the medium, births follow their average"}
    last = None
    for j in J:
        tag, bname, rule, par, fr, gate, branch, eps, D, ruler, start, hs, npoles = j
        if tag != last:
            out(); out(heads[tag]); last = tag
        desc = f"{bname:20s} {rule:11s}"
        if tag == "A":
            desc += f" ({'on axes' if fr == 'axis' else 'random dir'}) branch {branch}"
        if tag == "B":
            desc += f" eps {eps:g}"
        if tag == "F":
            desc += f" {npoles} poles"
        h = "h " + "/".join(f"{x:g}" for x in hs)
        out(f"   {desc}  ruler {ruler:2d}  start {start:4s}  D {D:2d}  {h}:  {summarize(R[j])}")
    out(f"\n(total time {time.time()-t0:.0f}s on 4 CPUs)")
