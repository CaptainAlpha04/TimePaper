"""
02  The derived noise rule in Phase 11's race, against the Phase 11 postulate.

Same universes and seeds as analysis/squeeze/02_squeeze_race.py: D = 6, 9 directions, all 3
blocks wide; W = 2, 6 pole pairs per direction; growth h = 0.0005, 0.002, 0.008, 0.03;
24 universes per setting, 60,000 ticks, cap 200 blocks, "large" = more than 30 blocks.

Arms:
  poles only                 Phase 10
  Phase 11 postulate         >= 2 other directions at least 0.5 L_i wide
  route 2 ruler              the same with c = 1/(2 pi): a direction's size modulus is light
                             enough to shake only if it is wider than wavelength / (2 pi)
  noise rule (derived)       route 1, reach xi = 1 block: grows only while >= 3 unwound
  noise, soft                births slowed by the share of noise that CAN be cancelled
  noise, tolerance 1%        births pass if under 1% of the noise is uncancellable
  noise, reach 2 / reach 3   one birth reaches 2 or 3 blocks (coherent across narrower dirs)
  noise + leak 1e-3          a closed gate lets 1 in 1,000 births through

Labels: numerical. The rule is exact given its inputs (docs/phase12-growth-law.md, route 1);
xi, softness, tolerance and leak are the referee alternatives.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dtools import universe, count_large, Tee, hist

ARMS = [  # name, gate, c, xi, soft, tol, eps
    ("poles only", 0, 0.5, 1.0, 0, 0.0, 0.0),
    ("Phase 11 postulate (c=0.5)", 2, 0.5, 1.0, 0, 0.0, 0.0),
    ("route 2 ruler (c=1/2pi)", 2, 1 / (2 * np.pi), 1.0, 0, 0.0, 0.0),
    ("noise rule (derived)", 6, 0.5, 1.0, 0, 0.0, 0.0),
    ("noise, soft", 6, 0.5, 1.0, 1, 0.0, 0.0),
    ("noise, tolerance 1%", 6, 0.5, 1.0, 0, 0.01, 0.0),
    ("noise, reach 2", 6, 0.5, 2.0, 0, 0.0, 0.0),
    ("noise, reach 3", 6, 0.5, 3.0, 0, 0.0, 0.0),
    ("noise + leak 1e-3", 6, 0.5, 1.0, 0, 0.0, 1e-3),
]
N = 24
HS = (0.0005, 0.002, 0.008, 0.03)


def run(job):
    D, W, h, a = job
    name, gate, c, xi, soft, tol, eps = ARMS[a]
    out = []
    for s in range(N):
        L, t, left, t3, uf = universe(D, W, h, gate, c, xi, 1, soft, tol, eps, 3, 200, 60000,
                                      hash((D, W, h, s)) % (2**31), 0.0, 3.0)
        out.append((count_large(L), t3, uf))
    return job, out


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_race_output.txt"))
    jobs = [(D, W, h, a) for D in (6, 9) for W in (2, 6) for h in HS for a in range(len(ARMS))]
    with Pool(4) as p:
        res = dict(p.map(run, jobs, chunksize=1))
    out("A. Number of large directions at the end, 24 universes per row  [numerical]")
    summary = {a: [] for a in range(len(ARMS))}
    for D in (6, 9):
        for W in (2, 6):
            out(f"\n   D = {D}, W = {W}")
            out("   growth h  arm                          | share with 0,1,2,3,4,5,6+ large | share 3")
            for h in HS:
                for a, (name, *_r) in enumerate(ARMS):
                    b = [x[0] for x in res[(D, W, h, a)]]
                    hs = hist(b)
                    summary[a].append(hs[3])
                    out(f"   {h:7.4f}  {name:28s} | " + " ".join(f"{x:4.2f}" for x in hs) + f" | {hs[3]:4.2f}")
    out("\nB. Over all 16 settings: share of universes with exactly 3 large directions  [numerical]")
    out("   arm                          | mean share 3 | settings where 3 is usual | settings >= 0.9")
    for a, (name, *_r) in enumerate(ARMS):
        s = np.array(summary[a])
        out(f"   {name:28s} | {s.mean():5.2f}        | {int(np.sum(s > 0.5)):2d} of 16                  | {int(np.sum(s >= 0.9)):2d} of 16")
    out("\nC. Noise rule: how many directions were unwound when the first birth happened  [numerical]")
    a = 3
    allu = [x[2] for D in (6, 9) for W in (2, 6) for h in HS for x in res[(D, W, h, a)]]
    vals, cnt = np.unique(allu, return_counts=True)
    out("   " + ", ".join(f"{v}: {c}" for v, c in zip(vals, cnt)) + f"  (of {len(allu)} universes)")
