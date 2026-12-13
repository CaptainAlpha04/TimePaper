"""
04  Breaking the ripple rule (Phase 13, part D): Phase 10's growth window, Ali's single-block
    start, slow growth, leaks and long runs. Same seeds and settings as Phase 12's 03_breaks.py.

A. Phase 10 window: D = 5..10, W = 2, 6, h = 0.003, 0.006, 0.012, 16 universes each.
   Arms: Phase 12 noise rule (gate 6), ripple rule exact (gate 7, reach 1), ripple reach 3,
   ripple soft (approximate cancellation allowed), axis-only full constraint (gate 8).
B. Single-block and random starts, D = 9, h = 0.008, with and without pole pairs made at births.
C. Leak through a closed gate, D = 9, W = 2, h = 0.008: eps = 1e-12 (what part A allows, roughly),
   1e-6, 1e-4, 1e-3, 1e-2, 0.05.
D. Long runs (240,000 ticks, cap 400), D = 9, W = 2, h = 0.003 and 0.008.
E. Slow growth, D = 9 and 6, h = 0.0005 and 0.001, long runs.

Labels: numerical (toy model).
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from etools import universe, count_large, Tee

ARMS = {"noise rule (Phase 12)": (6, 1.0, 0), "ripple rule exact": (7, 1.0, 0),
        "ripple reach 3": (7, 3.0, 0), "ripple soft": (7, 1.0, 1), "axis-only": (8, 1.0, 0)}


def hist(b):
    b = np.asarray(b)
    return '[' + ' '.join(str(int((b == k).sum())) for k in range(6)) + ' ' + str(int((b >= 6).sum())) + ']'


def one(spec):
    (tag, D, W, h, arm, eps, L0, cap, T, cq, N) = spec
    gate, xi, soft = ARMS[arm]
    res = []
    for s in range(N):
        L, t, left, t3, uf = universe(D, W, h, gate, 0.5, xi, 1, soft, 0.0, eps, L0, cap, T,
                                      hash((D, W, h, s)) % (2**31), cq, 3.0)
        res.append((count_large(L), uf))
    return spec, res


def share3(r):
    return sum(1 for b, _ in r if b == 3) / len(r)


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "04_breaks_output.txt"))
    specs = []
    for D in range(5, 11):
        for W in (2, 6):
            for h in (0.003, 0.006, 0.012):
                for arm in ARMS:
                    specs.append(("A", D, W, h, arm, 0.0, 3, 200, 60000, 0.0, 16))
    for W in (2, 6):
        for (L0, cq) in ((1, 0.0), (2, 0.0), (1, 0.3), (2, 0.3), (0, 0.0)):
            for arm in ("noise rule (Phase 12)", "ripple rule exact", "ripple reach 3"):
                specs.append(("B", 9, W, 0.008, arm, 0.0, L0, 200, 60000, cq, 16))
    for eps in (1e-12, 1e-6, 1e-4, 1e-3, 1e-2, 0.05):
        specs.append(("C", 9, 2, 0.008, "ripple rule exact", eps, 3, 200, 60000, 0.0, 16))
    for h in (0.003, 0.008):
        for arm in ("noise rule (Phase 12)", "ripple rule exact"):
            specs.append(("D", 9, 2, h, arm, 0.0, 3, 400, 240000, 0.0, 12))
    for D in (6, 9):
        for h in (0.0005, 0.001):
            specs.append(("E", D, 2, h, "ripple rule exact", 0.0, 3, 400, 240000, 0.0, 12))
    with Pool(4) as p:
        R = dict((s, r) for s, r in p.imap_unordered(one, specs, chunksize=1))

    out("A. Phase 10's growth window: share of universes with exactly 3 large  [numerical]")
    names = list(ARMS)
    out("   D   W  h      | " + " | ".join(names))
    tot = {a: [] for a in names}
    ends12 = {a: 0 for a in names}
    for D in range(5, 11):
        for W in (2, 6):
            for h in (0.003, 0.006, 0.012):
                row = []
                for a in names:
                    r = R[("A", D, W, h, a, 0.0, 3, 200, 60000, 0.0, 16)]
                    tot[a].append(share3(r))
                    ends12[a] += sum(1 for b, _ in r if b in (1, 2))
                    row.append(f"{share3(r):.2f} {hist([b for b, _ in r])}")
                out(f"   {D:2d} {W:2d}  {h:.3f} | " + " | ".join(row))
    for a in names:
        x = np.array(tot[a])
        out(f"   {a:22s} mean share 3 = {x.mean():.2f}; 3 usual in {int((x > 0.5).sum())} of 36; >= 0.9 in {int((x >= 0.9).sum())}; universes ending 1 or 2: {ends12[a]} of 576")
    out("   (hist = universes ending with 0,1,2,3,4,5,6+ large directions)")

    out("\nB. Single-block and random starts, D = 9, h = 0.008  [numerical]")
    for s in specs:
        if s[0] == "B":
            r = R[s]
            lab = "random 0..6" if s[6] == 0 else f"{s[6]} block(s) wide"
            out(f"   W={s[2]} start {lab:16s} poles at births {s[9]:.1f}  {s[4]:22s}: share 3 {share3(r):.2f} {hist([b for b, _ in r])} unwound at first birth {sorted(set(u for _, u in r))}")

    out("\nC. Leak through a closed gate, ripple rule, D = 9, W = 2, h = 0.008  [numerical]")
    for s in specs:
        if s[0] == "C":
            r = R[s]
            out(f"   eps {s[5]:.0e}: share 3 {share3(r):.2f} {hist([b for b, _ in r])}")

    out("\nD. Long runs (240,000 ticks, cap 400), D = 9, W = 2  [numerical]")
    for s in specs:
        if s[0] == "D":
            r = R[s]
            out(f"   h {s[3]:.3f} {s[4]:22s}: share 3 {share3(r):.2f} {hist([b for b, _ in r])}")

    out("\nE. Slow growth, ripple rule, W = 2, long runs  [numerical]")
    for s in specs:
        if s[0] == "E":
            r = R[s]
            out(f"   D {s[1]} h {s[3]:.4f}: share 3 {share3(r):.2f} {hist([b for b, _ in r])}")
