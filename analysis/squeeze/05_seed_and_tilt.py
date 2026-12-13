"""
05  Ali's one-block seed, and what the 3D outcome does to Phase 10's prediction.

A. One-block seed. Every direction starts 1 block wide. Opposite poles placed in it sit on the
   same point and cancel at once (exact), so nothing holds any direction back. Run with both
   sides switched on.
B. Poles made at births (branch S2). A birth in direction j makes a +/- pair wound around a
   random other direction i with chance q exp(-L_i / ls), one block apart along j (a wide
   direction costs more to wrap). This breaks Phase 10's "born empty" (a pair carries energy),
   so it is a test branch, not a candidate. q = 0.1, 0.5, 1; ls = 1, 3, 10; start 1 block.
C. A seed carrying a net winding (one pole, no partner) can never cancel: winding is conserved.
   That direction stays small forever, so the count is set by the seed, not by growth (exact).
D. Prediction. Phase 10: births make the ripples, n_t = (2/p)(n_s - 1) with p the number of
   directions that blocks are born along. If the squeeze leaves 3 large directions and the
   compact ones get no births, p = 3 for births in space, p = 4 for births in spacetime.
E. Scales at the block sizes Phase 10 needs (x = 800 .. 5,000 Planck lengths):
   Hubble length during birth-driven inflation in blocks, against the width of the compact
   directions; the lightest Kaluza-Klein mass against H; and the size of a block in the
   fundamental Planck length of the full (3 + k)-direction theory (ADD relation,
   M_P^2 = M_*^(2+k) V_k; Arkani-Hamed, Dimopoulos and Dvali 1998).
(The growth rate that Phase 10's ripple amplitude implies is checked in 06_rate_from_ripples.py.)

Labels as marked.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqtools import universe, count_large, Tee


def run(job):
    D, W, h, gate, L0, q, ls, n = job
    res = []
    for s in range(n):
        L, t, left, t3, t4 = universe(D, W, h, gate, 1, 0.5, 0.05, L0, 200, 60000, 7000 + 13 * s + D, q, ls)
        res.append((count_large(L), left))
    return job, res


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "05_seed_and_tilt_output.txt"))
    jobs = [(D, W, h, 2, 1, 0.0, 3.0, 12) for D in (6, 9) for W in (2, 6) for h in (2e-3, 8e-3, 0.03)]
    jobs += [(D, 0, h, g, 1, q, ls, 12) for D in (6, 9) for h in (2e-3, 8e-3, 0.03) for q in (0.1, 0.5, 1.0)
             for ls in (1.0, 3.0, 10.0) for g in (0, 2)]
    with Pool(4) as p:
        res = dict(p.map(run, jobs, chunksize=1))

    out("A. One-block seed with poles (both sides on, 12 universes)  [numerical; cancellation exact]")
    for D in (6, 9):
        for W in (2, 6):
            for h in (2e-3, 8e-3, 0.03):
                b = [x[0] for x in res[(D, W, h, 2, 1, 0.0, 3.0, 12)]]
                out(f"   D={D} W={W} h={h:6.4f}: large directions {sorted(b)}")

    out("\nB. Poles made at births (breaks born-empty), start 1 block, 12 universes: share with exactly 3  [numerical]")
    out("   D  h       q    | poles only: ls=1   3    10 | both sides: ls=1   3    10")
    for D in (6, 9):
        for h in (2e-3, 8e-3, 0.03):
            for q in (0.1, 0.5, 1.0):
                a = [np.mean(np.array([x[0] for x in res[(D, 0, h, 0, 1, q, ls, 12)]]) == 3) for ls in (1.0, 3.0, 10.0)]
                b = [np.mean(np.array([x[0] for x in res[(D, 0, h, 2, 1, q, ls, 12)]]) == 3) for ls in (1.0, 3.0, 10.0)]
                out(f"   {D}  {h:6.4f}  {q:3.1f}  |          " + " ".join(f"{x:4.2f}" for x in a)
                    + " |          " + " ".join(f"{x:4.2f}" for x in b))
    out("   typical outcomes (both sides):")
    for D in (6, 9):
        for ls in (1.0, 3.0, 10.0):
            b = [x[0] for x in res[(D, 0, 8e-3, 2, 1, 1.0, ls, 12)]]
            out(f"   D={D} h=0.008 q=1 ls={ls:4.1f}: {sorted(b)}")

    out("\nC. Net winding in the seed: conserved, never cancels; that direction never grows  [exact]")

    out("\nD. Tensor tilt with the 3D outcome  [exact given Phase 10's model]")
    eps3 = 0.0351 / 3; eps4 = 0.0351 / 4
    for p, lab in ((3, "births in space (3 large directions)"), (4, "births in spacetime")):
        out(f"   p = {p} ({lab}): n_t = (2/p)(n_s - 1) = {2 / p * (-0.0351):+.4f}")
    out("   Before Phase 11, p = 4 could mean '4 large directions, births in space' or '3, in spacetime'.")
    out("   With exactly 3 large directions, p = 3 or 4 is now only the space vs spacetime choice.")
    out("   Compact directions get no births (still wound), so they do not change p.")

    out("\nE. Scales at Phase 10's block sizes  [estimate]")
    for c_lab, Hl in (("c = 1/(4 pi)", 2.98e-3), ("c = 1/716", 1.15e-2)):
        out(f"   {c_lab}: H l = {Hl:.2e} -> Hubble length = {1 / Hl:5.0f} blocks; compact directions 2-6 blocks "
            f"-> ratio {1 / Hl / 6:4.0f} to {1 / Hl / 2:4.0f}; lightest KK mass / H = 2 pi / (L_c H l) = "
            f"{2 * np.pi / (6 * Hl):4.0f} to {2 * np.pi / (2 * Hl):5.0f}")
    out("   So inflation and the ripples see exactly 3 large directions; the compact ones are frozen.")
    out("   Block size in fundamental Planck lengths, k compact directions each L_c = 3 blocks wide:")
    out("   x (4D Planck lengths) | k = 3 (D = 6) | k = 5 (D = 8) | k = 6 (D = 9) | k = 7 (D = 10)")
    for x in (800, 3000, 5000):
        row = []
        for k in (3, 5, 6, 7):
            xs = x / (3 * x) ** (k / (k + 2))
            row.append(xs)
        out(f"   {x:5d}                 | " + " | ".join(f"{v:13.1f}" for v in row))
    out("   (fundamental length l_* = (L_c x)^(k/(k+2)) l_P; block = x / that, in units of l_*)")

