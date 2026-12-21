"""
03  Births along the pole with many local poles on each shape   (Phase 18, Part A3)

Phase 17 found that births along the pole give 3 large directions only when the whole universe
shares one pole (16 independent poles: 2 to 44%). Here each of 125 regions has its own pole, and
neighbouring regions' poles pull toward each other at rate J. The shape decides who neighbours
whom: open 5^3 grid with edges (ball), periodic 5^3 grid (T3), 125 well-spread points on S3, and
125 well-spread points on the Poincare space S3 / I* (6 nearest neighbours).

Rules (Phase 17's 'follow' rule, with regions):
* Lengths L_i (i = 1..D) are shared by the whole space (homogeneous growth, an assumption).
* Births in region r along direction i come at rate h L_i (Q_r Q_r^T)_ii / 125: births follow
  that region's pole, and the total rate equals Phase 17's (h L_i times the average weight). Directions stop at 200 blocks.
* Every birth along i stretches every region's pole material along i by (L_i + 1) / L_i, and each
  pole takes its material's orientation (Phase 17: carried by the medium).
* Between births, each pole turns toward the average of its neighbours at rate J (material frame
  rotated with it). J = 0 is Phase 17's independent poles.
* The pole lives in all D directions and its directions are the same in every region (internal
  transport trivial: an assumption).
Bars (pre-registered): 'keeps 3D' = exactly 3 large (> 30 blocks) in >= 90% in every one-block line
(D = 5, 9, 12) at that J; 'fixes wide starts' = >= 90% in every wide-start line; 'shape helps' =
passes where the ball fails, or beats the ball by >= 10 points on average at the same J.
Labels: numerical (toy model).
"""
import os, sys, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "align"))
from ttools import region_neighbours
from atools import haar_frame, Tee, count_large

SHAPES = ("ball", "T3", "S3", "poincare")
JS = (0.0, 1e-3, 1e-2, 1e-1, 1.0)
DS = (5, 9, 12)
HS = (0.003, 0.008, 0.02)
NREG = 125
NB = {}


def nbmat(shape):
    if shape not in NB:
        nb = region_neighbours(shape, NREG)
        A = np.zeros((NREG, NREG))
        for i, s in enumerate(nb):
            for j in s:
                A[i, j] = 1.0
        NB[shape] = A / A.sum(1, keepdims=True)
    return NB[shape]


def polar_batch(B):
    U, s, Vt = np.linalg.svd(B, full_matrices=False)
    return U @ Vt


def universe(shape, D, h, J, start, seed, T=20000.0, Lcap=200, k=3):
    rng = np.random.default_rng(seed)
    W = nbmat(shape)
    L = np.ones(D, dtype=np.int64) if start == "one" else rng.integers(2, 7, D)
    B = np.stack([haar_frame(D, rng, k) for _ in range(NREG)])        # material frames
    Q = polar_batch(B)
    t = 0.0

    def align(dt):
        nonlocal B, Q
        left = dt
        while left > 0:
            d = min(left, 0.5 / J)
            M = (W @ Q.reshape(NREG, -1)).reshape(Q.shape)
            diff = M - Q
            if np.abs(diff).max() < 1e-7:                              # poles already agree
                return
            Qn = polar_batch(Q + J * d * diff)
            P = Q.transpose(0, 2, 1) @ B                               # B = Q P
            B = Qn @ P
            Q = Qn
            left -= d

    while t < T:
        live = L < Lcap
        if not live.any():
            break
        wgt = (Q * Q).sum(2)                                          # (regions, D)
        rates = h * L * live * wgt / NREG                             # per region and direction
        R = rates.sum()
        if R <= 0:
            break
        dt = rng.exponential(1.0 / R)
        if J > 0:
            align(min(dt, T - t))
        t += dt
        if t >= T:
            break
        wgt = (Q * Q).sum(2)
        rates = h * L * live * wgt / NREG
        flat = rates.ravel() / rates.sum()
        c = rng.choice(flat.size, p=flat)
        i = c % D
        B[:, i, :] *= (L[i] + 1) / L[i]
        B /= np.abs(B).max(axis=(1, 2), keepdims=True)
        Q = polar_batch(B)
        L[i] += 1
    return L


def run(job):
    shape, D, J, start = job
    res = []
    for hi, h in enumerate(HS):
        for s in range(16):
            seed = 100000 * hi + 1000 * D + s
            res.append(count_large(universe(shape, D, h, J, start, seed)))
    return job, res


if __name__ == "__main__":
    t0 = time.time()
    for s in SHAPES:
        nbmat(s)
    J_ = [(s, D, J, st) for J in JS for st in ("one", "wide") for D in DS for s in SHAPES]
    with Pool(4) as pool:
        R = dict(pool.imap_unordered(run, J_))
    out = Tee(os.path.join(HERE, "03_births_on_shapes_output.txt"))
    out("Share of 48 universes ending with exactly 3 large directions (> 30 blocks); in brackets the")
    out("most common count. 125 regions, each with its own pole, neighbours align at rate J.")
    deg = {s: float((nbmat(s) > 0).sum(1).mean()) for s in SHAPES}
    out("Mean neighbours per region: " + ", ".join(f"{s} {deg[s]:.1f}" for s in SHAPES))
    summary = {}
    for J in JS:
        for st in ("one", "wide"):
            out(f"\nJ = {J:g}, start {st}")
            for s in SHAPES:
                cells = []
                for D in DS:
                    k = np.array(R[(s, D, J, st)])
                    p3 = np.mean(k == 3)
                    mode = np.bincount(k).argmax()
                    cells.append(f"D={D:2d}: {p3:4.0%} ({mode})")
                    summary[(s, D, J, st)] = p3
                ok = all(summary[(s, D, J, st)] >= 0.9 for D in DS)
                out(f"   {s:9s} " + "   ".join(cells) + ("   PASS" if ok else ""))
    out("\nShape vs ball (mean share of exactly 3 over the 6 lines at each J):")
    for J in JS:
        b = np.mean([summary[("ball", D, J, st)] for D in DS for st in ("one", "wide")])
        row = [f"ball {b:4.0%}"]
        for s in SHAPES[1:]:
            v = np.mean([summary[(s, D, J, st)] for D in DS for st in ("one", "wide")])
            row.append(f"{s} {v:4.0%} ({100*(v-b):+.0f})")
        out(f"   J = {J:g}: " + ", ".join(row))
    out(f"\n(total time {time.time()-t0:.0f}s on 4 CPUs)")
