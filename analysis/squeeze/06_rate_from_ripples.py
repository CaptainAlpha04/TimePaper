"""
06  Is the growth rate free? Phase 10's ripple amplitude fixes it.

In block units a pole hops one block per tick (light speed: one block per block-time), and a
block spawns with chance h per tick, so the expansion rate is H = h per tick, i.e. h = H l.
Phase 10 needs H l = 0.003 (c = 1/(4 pi)) to 0.012 (c = 1/716) to match the measured ripple
size. If the pole race runs at the same birth rate as the inflation that follows (assumption),
h is no longer free. Share of universes ending with exactly 3 large directions at
h = 0.003, 0.006, 0.012, for D = 5..10, poles only vs both sides (W = 2 and 6, start 3 blocks,
c = 0.5, extent ruler), 24 universes each, 240,000 ticks, expansion continuing (batched births).

Labels: numerical; h = H l during the race is an assumption; H l from Phase 10 is an estimate.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqtools import universe, count_large, Tee

HS = (0.003, 0.006, 0.012)


def run(job):
    D, W, h, gate = job
    b = [count_large(universe(D, W, h, gate, 1, 0.5, 0.05, 3, 10**9, 240000, 4242 + 17 * s + D, 0.0, 3.0, 2000)[0])
         for s in range(24)]
    return job, b


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "06_rate_from_ripples_output.txt"))
    jobs = [(D, W, h, g) for D in range(5, 11) for W in (2, 6) for h in HS for g in (0, 2)]
    jobs.sort(key=lambda j: -j[0])
    with Pool(4) as p:
        res = dict(p.map(run, jobs, chunksize=1))
    out("Share of universes with exactly 3 large directions at the birth rate Phase 10's ripples imply  [numerical]")
    out("   D | W | poles only: h=0.003 0.006 0.012 | both sides: h=0.003 0.006 0.012 | outcomes 0..10 for both, h = 0.006")
    for D in range(5, 11):
        for W in (2, 6):
            a = [np.mean(np.array(res[(D, W, h, 0)]) == 3) for h in HS]
            b = [np.mean(np.array(res[(D, W, h, 2)]) == 3) for h in HS]
            out(f"  {D:2d} | {W} |             " + "  ".join(f"{x:4.2f}" for x in a) + " |             "
                + "  ".join(f"{x:4.2f}" for x in b) + f" | {np.bincount(res[(D, W, 0.006, 2)], minlength=11).tolist()}")
