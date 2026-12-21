"""
05  Why the 3-sphere fails: two twist senses compete   (Phase 18, Part A2 follow-up)

On S3 a defect-free pole exists in two families: the left Hopf frame and the right Hopf frame
(exact: both are invariant frames of the group S3, same energy by symmetry). The Poincare space
keeps only the left family (I* acts on the left, so right-invariant frames do not survive the
gluing; exact). 02 found that S3 freezes into a mixture while Poincare orders. Test of that reason:
seed a small fraction of blocks with the left (or right) Hopf pole before the anneal. If the
mixture is what blocks S3, a small seed of one twist sense should let it order.
The seeded blocks are held fixed for the whole run (a pinned seed, like a small region whose twist
sense is already settled), since a hot anneal would otherwise wipe a seed out at once.
Also: Poincare started from the right Hopf pattern, to check that it is not allowed there.
Labels: numerical; the existence statements are exact.
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "align"))
from ttools import round_graph, relax, energy, edge_mismatch, right_hopf_local, coherence, random_so3
from atools import Tee

out = Tee(os.path.join(HERE, "05_s3_twist_sense_output.txt"))
rng = np.random.default_rng(99)
N = 3000
g = round_graph(N, 12, rng)
El = energy(g, np.tile(np.eye(3), (N, 1, 1)))
A, _ = right_hopf_local(g["X"])
out(f"S3, {N} blocks, 12 neighbours; left and right Hopf poles: E = {El:.1f} and {energy(g, A):.1f}")
for frac in (0.0, 0.01, 0.05):
    for sense in ("left", "right"):
        if frac == 0 and sense == "right":
            continue
        res = []
        for s in range(6):
            r = np.random.default_rng(s)
            G0 = random_so3(N, r)
            pick = r.random(N) < frac
            G0[pick] = np.eye(3) if sense == "left" else A[pick]
            G = relax(g, r, G0=G0, sweeps_anneal=1500, sweeps_cold=300, sigma0=0.5, pinned=pick)
            L = coherence(G); R = coherence(np.einsum("nji,njk->nik", A, G))
            d = int(np.nansum(edge_mismatch(g, G) > 1))
            res.append((energy(g, G) / El, L, R, d))
        res = np.array(res)
        ok = np.mean((res[:, 3] == 0) & (res[:, 0] <= 1.05))
        out(f"  seed {frac:4.0%} {sense:5s}: pass {ok:4.0%}  E/ref median {np.median(res[:,0]):.3f}  "
            f"left coherence median {np.median(res[:,1]):.3f}  right {np.median(res[:,2]):.3f}  "
            f"defect links median {int(np.median(res[:,3]))}")
gp = round_graph(N, 12, rng, quotient=True)
Elp = energy(gp, np.tile(np.eye(3), (N, 1, 1)))
Ap, _ = right_hopf_local(gp["X"])
out(f"Poincare, {N} blocks: left Hopf E = {Elp:.2f}; right Hopf pattern E = {energy(gp, Ap):.1f} "
    f"(the right family does not close up across the gluing, so it is not a pole field there)")
Gr = relax(gp, np.random.default_rng(1), G0=Ap.copy(), sweeps_anneal=0, sweeps_cold=600)
out(f"  started on the right pattern and relaxed: E/left = {energy(gp, Gr)/Elp:.3f}, "
    f"left coherence {coherence(Gr):.3f}, defect links {int(np.nansum(edge_mismatch(gp, Gr) > 1))}")
