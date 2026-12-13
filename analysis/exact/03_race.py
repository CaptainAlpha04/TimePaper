"""
03  The race again, with the full-constraint "ripple rule" and the exactness question
    (Phase 13, part C).

Same universes and seeds as Phase 11/12 (analysis/derive/02_race.py): D = 6, 9 directions, all 3
blocks wide; W = 2, 6 pole pairs per direction; growth h = 0.0005, 0.002, 0.008, 0.03;
24 universes per setting, 60,000 ticks, cap 200 blocks, "large" = more than 30 blocks.

Arms:
  poles only                 Phase 10
  Phase 12 noise rule        energy constraint only, partner bookkeeping (gate 6)
  ripple rule (exact)        all constraints, births stretch in any orientation (gate 7)
  ripple, reach 2 / 3        one birth reaches 2 or 3 blocks
  ripple, soft               births slowed by the share of waves with ripple room (the
                             "approximate is good enough" reading, ruled out by part A)
  ripple + leak 1e-6         a closed gate lets 1e-6 of births through (part A allows ~1e-12)
  ripple + leak 1e-3, 1e-2, 5e-2   how much inexactness the result tolerates
  axis-only full constraint  all constraints, births only along grid axes (gate 8)

Labels: numerical (toy model); the gates are exact consequences of their inputs.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from etools import universe, count_large, Tee, hist

ARMS = [  # name, gate, xi, soft, eps
    ("poles only", 0, 1.0, 0, 0.0),
    ("Phase 12 noise rule", 6, 1.0, 0, 0.0),
    ("ripple rule (exact)", 7, 1.0, 0, 0.0),
    ("ripple, reach 2", 7, 2.0, 0, 0.0),
    ("ripple, reach 3", 7, 3.0, 0, 0.0),
    ("ripple, soft", 7, 1.0, 1, 0.0),
    ("ripple + leak 1e-6", 7, 1.0, 0, 1e-6),
    ("ripple + leak 1e-3", 7, 1.0, 0, 1e-3),
    ("ripple + leak 1e-2", 7, 1.0, 0, 1e-2),
    ("ripple + leak 5e-2", 7, 1.0, 0, 5e-2),
    ("axis-only full constraint", 8, 1.0, 0, 0.0),
]
N = 24
HS = (0.0005, 0.002, 0.008, 0.03)


def run(job):
    D, W, h, a = job
    name, gate, xi, soft, eps = ARMS[a]
    res = []
    for s in range(N):
        L, t, left, t3, uf = universe(D, W, h, gate, 0.5, xi, 1, soft, 0.0, eps, 3, 200, 60000,
                                      hash((D, W, h, s)) % (2**31), 0.0, 3.0)
        res.append((count_large(L), t3, uf))
    return job, res


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "03_race_output.txt"))
    jobs = [(D, W, h, a) for D in (6, 9) for W in (2, 6) for h in HS for a in range(len(ARMS))]
    with Pool(4) as p:
        res = dict(p.map(run, jobs, chunksize=1))
    out("A. Number of large directions at the end, 24 universes per row  [numerical]")
    summary = {a: [] for a in range(len(ARMS))}
    ones_twos = {a: 0 for a in range(len(ARMS))}
    for D in (6, 9):
        for W in (2, 6):
            out(f"\n   D = {D}, W = {W}")
            out("   growth h  arm                          | share with 0,1,2,3,4,5,6+ large | share 3")
            for h in HS:
                for a, (name, *_r) in enumerate(ARMS):
                    b = [x[0] for x in res[(D, W, h, a)]]
                    hs = hist(b)
                    summary[a].append(hs[3])
                    ones_twos[a] += sum(1 for x in b if x in (1, 2))
                    out(f"   {h:7.4f}  {name:28s} | " + " ".join(f"{x:4.2f}" for x in hs) + f" | {hs[3]:4.2f}")
    out("\nB. Over all 16 settings  [numerical]")
    out("   arm                          | mean share 3 | settings where 3 usual | >= 0.9 | universes ending with 1 or 2 (of 384)")
    for a, (name, *_r) in enumerate(ARMS):
        s = np.array(summary[a])
        out(f"   {name:28s} | {s.mean():5.2f}        | {int(np.sum(s > 0.5)):2d} of 16              | {int(np.sum(s >= 0.9)):2d}     | {ones_twos[a]}")
    out("\nC. Ripple rule: unwound directions when the first birth happened  [numerical]")
    allu = [x[2] for D in (6, 9) for W in (2, 6) for h in HS for x in res[(D, W, h, 2)]]
    vals, cnt = np.unique(allu, return_counts=True)
    out("   " + ", ".join(f"{v}: {c}" for v, c in zip(vals, cnt)) + f"  (of {len(allu)} universes; -1 = never grew)")
