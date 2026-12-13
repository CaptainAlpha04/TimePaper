"""
04  Let the rules run wild: 400 random rules from the whole family, 8 universes each.

Every rule draws: starting directions D = 4..10, pole pairs per direction W = 1..8, growth rate
h log-uniform in [1e-4, 0.1], start width 2..5 blocks, wavelength factor c in [0.2, 1.0], and
one of five arms:
  poles only (gate 0)                       20 %
  both, hard gate, extent ruler             25 %
  both, hard gate, spectral ruler           20 %
  both, soft gate, spectral ruler           20 %
  both, leaky gate (eps log-uniform 1e-4 .. 0.1), extent ruler   15 %
120,000 ticks, cap 200 blocks, large = above 30 blocks.

Then: which rules end at 3 in most universes, and what decides it? The suspect is the race
between growth and unwinding: the time two poles need to meet in the compact space grows
like the number of compact positions, about L0^(D-1); the time to grow is about 1/h. We bin
the rules by log10(h * L0^(D-1) / W).

Labels: numerical (all).
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqtools import universe, count_large, Tee

ARMS = ["poles only", "hard, extent", "hard, spectral", "soft, spectral", "leaky, extent"]
ARM_P = [0.20, 0.25, 0.20, 0.20, 0.15]
GATES = {0: (0, 1), 1: (2, 1), 2: (2, 3), 3: (3, 3), 4: (4, 1)}


def draw(i):
    r = np.random.default_rng(90000 + i)
    a = int(r.choice(5, p=ARM_P))
    return dict(i=i, arm=a, D=int(r.integers(4, 11)), W=int(r.integers(1, 9)),
                h=float(10 ** r.uniform(-4, -1)), L0=int(r.integers(2, 6)), c=float(r.uniform(0.2, 1.0)),
                eps=float(10 ** r.uniform(-4, -1)))


def run(rule):
    g, m = GATES[rule["arm"]]
    res = []
    for s in range(8):
        L, t, left, t3, t4 = universe(rule["D"], rule["W"], rule["h"], g, m, rule["c"], rule["eps"], rule["L0"],
                                      200, 120000, 31 * rule["i"] + s, 0.0, 3.0)
        res.append(count_large(L))
    return rule, res


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "04_wild_rules_output.txt"))
    rules = [draw(i) for i in range(400)]
    rules.sort(key=lambda r: -r["D"])
    with Pool(4) as p:
        res = p.map(run, rules, chunksize=1)
    out("A. Outcome by arm (400 random rules, 8 universes each)  [numerical]")
    out("   arm             | rules | universes ending at 0,1,2,3,4,5,6+ (share) | rules where 3 is usual | rules with 8/8 at 3")
    for a, nm in enumerate(ARMS):
        rr = [(r, b) for r, b in res if r["arm"] == a]
        allb = np.concatenate([np.array(b) for _, b in rr])
        hist = [np.mean(allb == k) for k in range(6)] + [np.mean(allb >= 6)]
        usual = sum(1 for _, b in rr if np.mean(np.array(b) == 3) > 0.5)
        full = sum(1 for _, b in rr if np.all(np.array(b) == 3))
        out(f"   {nm:15s} | {len(rr):5d} | " + " ".join(f"{x:4.2f}" for x in hist) + f" | {usual:3d} of {len(rr):3d}           | {full:3d}")

    out("\nB. Hard and soft gates (arms 1-3): share of universes at 3 against the growth/unwinding race  [numerical]")
    out("   x = log10(h * L0^(D-1) / W)   (large x: growth is fast compared with unwinding)")
    xs, s3, below, above = [], [], [], []
    for r, b in res:
        if r["arm"] in (1, 2, 3):
            x = np.log10(r["h"] * r["L0"] ** (r["D"] - 1) / r["W"])
            b = np.array(b)
            xs.append(x); s3.append(np.mean(b == 3)); below.append(np.mean(b < 3)); above.append(np.mean(b > 3))
    xs = np.array(xs); s3 = np.array(s3); below = np.array(below); above = np.array(above)
    edges = [-9, -2, -1, 0, 1, 2, 3, 9]
    out("   x range      | rules | share at 3 | below 3 (incl. stalled) | above 3")
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (xs >= lo) & (xs < hi)
        if m.sum():
            out(f"   [{lo:3d}, {hi:3d})   | {m.sum():5d} | {s3[m].mean():10.2f} | {below[m].mean():23.2f} | {above[m].mean():7.2f}")
    out("\nC. Leaky gate: share at 3 by leak size  [numerical]")
    for lo, hi in ((-4, -3), (-3, -2), (-2, -1)):
        rr = [b for r, b in res if r["arm"] == 4 and lo <= np.log10(r["eps"]) < hi]
        if rr:
            allb = np.concatenate([np.array(b) for b in rr])
            out(f"   eps in [1e{lo}, 1e{hi}): rules {len(rr)}, share at 3 = {np.mean(allb == 3):.2f}, share below 3 = {np.mean(allb < 3):.2f}")
    out("\nD. Poles only, same race variable  [numerical]")
    for lo, hi in zip(edges[:-1], edges[1:]):
        rr = [b for r, b in res if r["arm"] == 0 and lo <= np.log10(r["h"] * r["L0"] ** (r["D"] - 1) / r["W"]) < hi]
        if rr:
            allb = np.concatenate([np.array(b) for b in rr])
            out(f"   [{lo:3d}, {hi:3d}): rules {len(rr):3d}, share at 3 = {np.mean(allb == 3):.2f}, below 3 = {np.mean(allb < 3):.2f}, above 3 = {np.mean(allb > 3):.2f}")
