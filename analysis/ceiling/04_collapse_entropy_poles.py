"""
04  Three more candidates for a ceiling already in the model  (Phase 14, parts D, E, F)

D  Collapse (Phase 9a): in 4 or more large directions, orbits and clusters collapse, so clocks
   inside horizons stop. Could that act back on births and stop a 4th direction?
E  Entropy and the arrow: does the arrow (Phase 5, 9c) prefer 3 directions?
F  The poles from the tensor itself: are Ali's poles the tensor's own defects, and if not, can
   their blocking rule at least be derived?
"""
import os, sys, math
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ctools import Tee, universe, count_large, hist, modes


def run(job):
    D, W, h, cm, par, L0, T = job
    res = [universe(D, W, h, 1, cm, par, 10.0, 1.0, L0, 200, T, 1000 * s + 7, 30) for s in range(16)]
    return job, [count_large(r[0]) for r in res], [r[2] for r in res]


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "04_collapse_entropy_poles_output.txt"))

    out("D. Collapse as a ceiling (Phase 9a)")
    out("D1. Toy race with collapse feedback: once 4 directions are large, births slow by a share par")
    out("    [numerical; D = 9, h = 0.008, 16 universes, T = 60000]")
    jobs = [(9, W, 0.008, 4, par, 3, 60000) for W in (0, 2) for par in (0.0, 0.85, 0.99, 0.999)]
    with Pool(3) as p:
        R = {j: (a, b) for j, a, b in p.map(run, jobs)}
    out("    poles | share stopped | large directions (0..5, 6+)                 | time to 3 large")
    for W in (0, 2):
        for par in (0.0, 0.85, 0.99, 0.999):
            a, b = R[(9, W, 0.008, 4, par, 3, 60000)]
            tb = [x for x in b if x >= 0]
            out(f"    W={W}   | {par:13.3f} | " + " ".join(f"{x:4.2f}" for x in hist(a)) +
                f" | {np.mean(tb) if tb else float('nan'):8.0f}")
    out("    Collapse slows growth; it never stops it. Without poles every direction still ends large")
    out("    unless the share stopped is tuned to within 1e-3 of all clocks (then nothing grows fast).")
    out("D2. Timing  [estimate]: the 3-versus-4 race happens while directions are tiny (Phase 11/12:")
    out("    during the inflation-era growth, block counts ~ 1e2-1e3). Bound orbits and clusters, which")
    out("    Phase 9a's collapse needs, only exist ~ 1e5 years after the hot start. No bound matter, no")
    out("    collapse, no feedback, at the time the race is decided.")
    out("D3. Size  [estimate]: a 4th direction held at the size of the first bound structures would be")
    out("    far above the ~50 micrometre limit from inverse-square tests (Eot-Wash torsion balances);")
    out("    so even a working collapse feedback would leave a 4th direction that experiments exclude.")

    out("\nE. Entropy and the arrow")
    out("E1. Ripple shapes per block, (m - 2)(m + 1)/2, strictly increase with m  [Lean: modes_strict_mono]")
    out("E2. States of E ripple quanta shared among M = N * shapes(m) oscillators: C(E + M - 1, E),")
    out("    strictly increasing in M  [exact]:")
    N, E = 1000, 5000
    for m in range(3, 8):
        M = int(N * modes(m))
        S = math.lgamma(E + M) - math.lgamma(E + 1) - math.lgamma(M)
        out(f"      m = {m}: oscillators {M:6d}, log(states) = {S:9.1f}")
    out("    At fixed energy and block count, more open directions give more entropy. An arrow that runs")
    out("    toward higher entropy prefers MORE open directions, not 3: the opposite of a ceiling.")
    out("E3. Phase 9c: the arrow comes from the near-zero-entropy one-block start and irreversible")
    out("    growth; it is the same in any number of directions [Lean, Phase 9c]. Nothing to select 3.")

    out("\nF. The poles from the tensor itself")
    out("F1. Without poles (W = 0) every unwound direction is treated alike by every rule that counts")
    out("    directions, so all grow or none do  [Lean: perm_const; numerical below]")
    jobs = [(D, 0, 0.008, 0, 0.0, 3, 60000) for D in (4, 5, 6, 9)]
    with Pool(3) as p:
        R2 = {j: a for j, a, b in p.map(run, jobs)}
    for D in (4, 5, 6, 9):
        out(f"      D = {D}: large directions per universe = {sorted(set(R2[(D, 0, 0.008, 0, 0.0, 3, 60000)]))}")
    out("F2. The tensor's own line-like defects (a swirl rotates one plane and leaves the other D - 2")
    out("    directions alone) are (D - 2)-dimensional  [exact]. Two p-dimensional objects keep meeting")
    out("    in d large directions iff 2(p + 1) >= d + 1  [Lean: meet_iff; Brandenberger-Vafa 1989,")
    out("    Alexander-Brandenberger-Easson 2000]. With p = D - 2 they meet for every d <= D  [Lean:")
    out("    tensor_defects_meet], so the tensor's own defects always annihilate and never hold any")
    out("    direction small. They become 1D threads only when D = 3  [Lean: defect_thread_iff].")
    out("F3. Threads (p = 1) meet iff d <= 3  [Lean: threads_cap]: Ali's poles give 3 exactly because")
    out("    they are threads. That one property is the input the model cannot derive from the tensor.")
    out("F4. The blocking rule IS derivable  [Lean: winding_blocks]: if a pole wound on a direction")
    out("    carries energy w per block of length (E = w L + e0), a born-empty birth along it")
    out("    (Phase 10: energy conserved, the new block empty) changes E by w, so it is allowed iff w = 0.")
    out("    With momentum as well as winding (E = w L + p / L), births are allowed only at the")
    out("    self-dual size w L (L + 1) = p  [Lean: selfdual]: the direction is held, not just blocked")
    out("    (published analogue: Patil-Brandenberger 2004, Watson 2004).")
