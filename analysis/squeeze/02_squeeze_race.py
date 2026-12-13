"""
02  The two-sided squeeze in Phase 10's pole race: poles alone, ripples alone, both.

Same universe as analysis/birth/02_pole_competition.py (Phase 10): D directions, all 3 blocks
wide, W pairs of opposite poles wound around each direction, exponential births at rate h per
block per tick, a direction with any pole still wound around it gets no births. New here: the
lower side, Ali's "time's tensor needs room to ripple", measured from the grid (sqtools.py).

Arms (24 universes per setting; D = 6, 9; W = 2, 6; h = 0.0005, 0.002, 0.008, 0.03):
  poles only                       Phase 10 baseline
  ripples only (no poles)          gate 2, extent ruler
  both: location gate              births anywhere only if the whole space has d > 2 at scale c Lmax
  both: transverse, extent ruler   births in i only if >= 2 other directions are >= c L_i wide
  both: transverse, spectral       same test read from a random walk (smooth, real-valued room)
  both: transverse, ball ruler     same test read from lattice ball growth
  both: soft (spectral)            births slowed by (tensor components)/2 instead of stopped
  both: leaky (extent)             a closed gate still lets 5% of births through
c = 0.5 (a wave along i is half as long as direction i). Run to 60,000 ticks, cap 200 blocks;
a direction is large if it passes 30 blocks (Phase 10's thresholds). "Stalled" = no direction
large at the end.

Labels: numerical (all). The tensor count n_T (n_T + 1)/2 - 1 is exact; reading it off the
grid's own widths is the point of the test; c, the rulers and the thresholds are model choices.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqtools import universe, count_large, Tee

ARMS = [
    ("poles only", 0, 1, False),
    ("ripples only", 2, 1, True),
    ("both: location gate", 1, 1, False),
    ("both: transverse, extent", 2, 1, False),
    ("both: transverse, spectral", 2, 3, False),
    ("both: transverse, ball", 2, 2, False),
    ("both: soft, spectral", 3, 3, False),
    ("both: leaky, extent", 4, 1, False),
]
N = 24


def run(job):
    D, W, h, a = job
    name, gate, meas, nopoles = ARMS[a]
    out = []
    for s in range(N):
        L, t, left, t3, t4 = universe(D, 0 if nopoles else W, h, gate, meas, 0.5, 0.05, 3, 200, 60000,
                                      hash((D, W, h, s)) % (2**31), 0.0, 3.0)
        out.append((count_large(L), t3))
    return job, out


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_squeeze_race_output.txt"))
    jobs = [(D, W, h, a) for D in (6, 9) for W in (2, 6) for h in (0.0005, 0.002, 0.008, 0.03) for a in range(len(ARMS))]
    with Pool(4) as p:
        res = dict(p.map(run, jobs, chunksize=1))
    out("A. Number of large directions (> 30 blocks) at the end, 24 universes per row  [numerical]")
    out("   Same seeds in every arm, so arms differ only by the rule.")
    summary = {a: [] for a in range(len(ARMS))}
    for D in (6, 9):
        for W in (2, 6):
            out(f"\n   D = {D}, W = {W}")
            out("   growth h  arm                            | share with 0,1,2,3,4,5,6+ large | share 3 | stalled")
            for h in (0.0005, 0.002, 0.008, 0.03):
                for a, (name, *_r) in enumerate(ARMS):
                    b = np.array([x[0] for x in res[(D, W, h, a)]])
                    hist = [np.mean(b == k) for k in range(6)] + [np.mean(b >= 6)]
                    summary[a].append(np.mean(b == 3))
                    out(f"   {h:7.4f}  {name:30s} | " + " ".join(f"{x:4.2f}" for x in hist)
                        + f" | {np.mean(b == 3):4.2f}    | {np.mean(b == 0):4.2f}")
    out("\nB. Over all 16 settings: share of universes ending with exactly 3 large directions  [numerical]")
    out("   arm                            | mean share 3 | settings where 3 is the usual answer | settings with share 3 >= 0.9")
    for a, (name, *_r) in enumerate(ARMS):
        s = np.array(summary[a])
        out(f"   {name:30s} | {s.mean():5.2f}        | {int(np.sum(s > 0.5)):2d} of 16                            | {int(np.sum(s >= 0.9)):2d} of 16")
    out("\nC. Where the transverse-extent rule misses 3: ticks until 3 directions passed 30 blocks  [numerical]")
    for D in (6, 9):
        for W in (2, 6):
            for h in (0.0005, 0.002, 0.008, 0.03):
                r = res[(D, W, h, 3)]
                b = np.array([x[0] for x in r]); t3 = np.array([x[1] for x in r])
                ok = t3[t3 >= 0]
                out(f"   D={D} W={W} h={h:6.4f}: share 3 = {np.mean(b == 3):4.2f}; median ticks to 3 large = "
                    f"{int(np.median(ok)) if len(ok) else -1:6d}; outcomes {np.bincount(b, minlength=7)[:7].tolist()}")
