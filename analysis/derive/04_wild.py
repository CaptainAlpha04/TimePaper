"""
04  Let it run wild: 300 random universes, each run three times on the same seed, once with
    poles only (Phase 10), once with the Phase 11 postulate, once with the derived noise rule.

Random per universe: D = 4..12 directions, W = 1..8 pole pairs per direction, growth h log-uniform
1e-4..0.05, start width random (L0 = 0 means random 2..6; else 2, 3 or 4 blocks), birth reach
xi = 1 or 2, leak eps = 0, 1e-4 or 1e-3. 60,000 ticks, cap 200, large = more than 30 blocks.
The noise rule always uses the hard reading (exact constraint) with q = 1.

Labels: numerical (toy model).
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dtools import universe, count_large, Tee

NU = 300


def draw(k):
    rng = np.random.default_rng(1000 + k)
    return dict(D=int(rng.integers(4, 13)), W=int(rng.integers(1, 9)),
                h=float(10 ** rng.uniform(-4, np.log10(0.05))),
                L0=int(rng.choice([0, 2, 3, 4])), xi=float(rng.choice([1.0, 2.0])),
                eps=float(rng.choice([0.0, 1e-4, 1e-3])), seed=int(rng.integers(0, 2**31 - 1)))


def run(k):
    p = draw(k)
    res = []
    for g in (0, 2, 6):
        L, t, left, t3, uf = universe(p["D"], p["W"], p["h"], g, 0.5, p["xi"], 1, 0, 0.0,
                                      p["eps"] if g else 0.0, p["L0"], 200, 60000, p["seed"],
                                      0.0, 3.0)
        res.append(count_large(L))
    return k, p, res


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "04_wild_output.txt"))
    with Pool(4) as pool:
        R = sorted(pool.imap_unordered(run, range(NU), chunksize=2))
    names = ["poles only", "Phase 11 postulate", "noise rule (derived)"]
    arr = np.array([r for _, _, r in R])
    hs = np.array([p["h"] for _, p, _ in R])
    Ds = np.array([p["D"] for _, p, _ in R])
    out(f"A. {NU} random universes: final number of large directions  [numerical]")
    for a, n in enumerate(names):
        b = arr[:, a]
        out(f"   {n:22s} share 3 = {np.mean(b == 3):.2f}   counts 0..6+ = "
            + " ".join(str(int((b == k).sum())) for k in range(6)) + f" {int((b >= 6).sum())}")
    for lab, m in (("Phase 10 growth window (h 0.003-0.012)", (hs >= 0.003) & (hs <= 0.012)),
                   ("slow growth (h < 0.001)", hs < 0.001),
                   ("fast growth (h > 0.012)", hs > 0.012),
                   ("few directions (D <= 6)", Ds <= 6),
                   ("many directions (D >= 9)", Ds >= 9)):
        out(f"\n   {lab}: {int(m.sum())} universes")
        for a, n in enumerate(names):
            b = arr[m, a]
            out(f"     {n:22s} share 3 = {np.mean(b == 3):.2f}   counts 0..6+ = "
                + " ".join(str(int((b == k).sum())) for k in range(6)) + f" {int((b >= 6).sum())}")
    both = (arr[:, 1] == 3) & (arr[:, 2] == 3)
    out(f"\nB. Same seed, both rules give 3: {int(both.sum())}; only Phase 11: "
        f"{int(((arr[:, 1] == 3) & (arr[:, 2] != 3)).sum())}; only noise rule: "
        f"{int(((arr[:, 1] != 3) & (arr[:, 2] == 3)).sum())}")
    nr = arr[:, 2]
    out(f"   noise rule ends with fewer than 3: {int((nr < 3).sum())} (the rule forbids growth below 3 unwound; "
        "fewer means nothing grew or growth stopped when poles came back)")
