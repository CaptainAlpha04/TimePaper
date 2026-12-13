"""
03b  Two follow-ups raised by 03.

G. Stalled universes. With wider starts (4 or 6 blocks) and many directions, no direction was
   large after 120,000 ticks. Is that a real failure or only too short a run? Rerun them for
   up to 2,000,000 ticks (expansion allowed to 10^9 blocks with batched births).

H. Phase 10 said a 4th direction opens in many universes when they run longer and regrow
   larger. Phase 10 stopped growth at a 2,000-block cap. With the cap, the space stops
   expanding, so leftover poles in a finite space must meet in the end. Here: poles only, the
   same settings, with the 2,000 cap (Phase 10's way) and with expansion continuing to 10^9
   blocks, 240,000 ticks, 16 universes.

Labels: numerical.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqtools import universe, count_large, Tee


def run(job):
    D, W, h, gate, L0, Lcap, T, Lbatch, n, tag = job
    res = []
    for s in range(n):
        L, t, left, t3, t4 = universe(D, W, h, gate, 1, 0.5, 0.05, L0, Lcap, T, 5000 + 97 * s + D * 7 + L0, 0.0, 3.0, Lbatch)
        res.append((count_large(L), t3))
    return job, res


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "03b_followups_output.txt"))
    jobs = []
    for D, L0 in ((9, 4), (7, 4), (6, 6), (9, 6)):
        for h in (2e-3, 8e-3, 0.03):
            jobs.append((D, 2, h, 2, L0, 10**9, 2_000_000, 2000, 8, "G"))
    for D in (6,):
        for W in (2, 6):
            for h in (2e-3,):
                for Lcap, Lb in ((2000, 10**12), (10**9, 2000)):
                    jobs.append((D, W, h, 0, 3, Lcap, 240000, Lb, 16, "H"))
    with Pool(4) as p:
        res = dict(p.map(run, jobs, chunksize=1))
    out("G. Long runs for the starts that stalled (both sides, extent ruler, W = 2, 8 universes)  [numerical]")
    for D, L0 in ((9, 4), (7, 4), (6, 6), (9, 6)):
        for h in (2e-3, 8e-3, 0.03):
            r = res[(D, 2, h, 2, L0, 10**9, 2_000_000, 2000, 8, "G")]
            b = [x[0] for x in r]; t3 = [x[1] for x in r if x[1] >= 0]
            out(f"   D={D} start {L0} h={h:6.4f}: large directions {sorted(b)}; median ticks to 3 large "
                f"{int(np.median(t3)) if t3 else -1}")
    out("\nH. Poles only: does a 4th direction open late because of the cap?  (D = 6, h = 0.002, 240,000 ticks, 16 universes)  [numerical]")
    for W in (2, 6):
        a = [x[0] for x in res[(6, W, 2e-3, 0, 3, 2000, 240000, 10**12, 16, "H")]]
        b = [x[0] for x in res[(6, W, 2e-3, 0, 3, 10**9, 240000, 2000, 16, "H")]]
        out(f"   W={W}: growth stops at 2,000 blocks: {np.bincount(a, minlength=7)[:7].tolist()}   "
            f"growth continues: {np.bincount(b, minlength=7)[:7].tolist()}   (universes with 0..6 large)")
