"""
03  Breaking the derived noise rule: Phase 10's growth window, a control on the number 3,
    Ali's single-block start, leaks, and long runs.

A. Phase 10's own growth window (h = 0.003, 0.006, 0.012, from blocks 800-3000 Planck lengths),
   D = 5..10, W = 2, 6; poles only vs Phase 11 postulate vs noise rule.
B. Control: change how many cancelling directions a birth needs (q = 0, 1, 2, 3). If the rule
   is what picks the number, the result should move to q + 2 large directions.
C. Single-block start: every direction 1 or 2 blocks wide, with and without pole pairs made at
   births (Phase 11 branch S2), plus a random 2..6 start.
D. Leak: a closed gate lets eps of births through, eps = 1e-4 .. 0.05.
E. Long runs: 4x longer, cap 400, to see whether a 4th direction opens late.

Labels: numerical (toy model). Seeds as in 02.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dtools import universe, count_large, Tee


def hist(b):
    b = np.asarray(b)
    return '[' + ' '.join(str(int((b == k).sum())) for k in range(6)) + ' ' + str(int((b >= 6).sum())) + ']'

GATES = {"poles only": (0, 0.5), "Phase 11 postulate": (2, 0.5), "noise rule": (6, 0.5)}


def one(spec):
    (tag, D, W, h, gate, c, xi, q, eps, L0, cap, T, cq, N) = spec
    res = []
    for s in range(N):
        L, t, left, t3, uf = universe(D, W, h, gate, c, xi, q, 0, 0.0, eps, L0, cap, T,
                                      hash((D, W, h, s)) % (2**31), cq, 3.0)
        res.append((count_large(L), uf))
    return spec, res


def share3(r):
    return sum(1 for b, _ in r if b == 3) / len(r)


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "03_breaks_output.txt"))
    specs = []
    for D in range(5, 11):
        for W in (2, 6):
            for h in (0.003, 0.006, 0.012):
                for name, (g, c) in GATES.items():
                    specs.append(("A", D, W, h, g, c, 1.0, 1, 0.0, 3, 200, 60000, 0.0, 16))
    for q in (0, 1, 2, 3):
        for W in (2, 6):
            for h in (0.008, 0.03):
                specs.append(("B", 9, W, h, 6, 0.5, 1.0, q, 0.0, 3, 200, 60000, 0.0, 16))
    for W in (2, 6):
        for (L0, cq, g) in ((1, 0.0, 6), (2, 0.0, 6), (1, 0.0, 2), (1, 0.3, 6), (2, 0.3, 6),
                            (1, 0.3, 2), (0, 0.0, 6), (0, 0.0, 2)):
            specs.append(("C", 9, W, 0.008, g, 0.5, 1.0, 1, 0.0, L0, 200, 60000, cq, 16))
    for eps in (1e-4, 1e-3, 1e-2, 0.05):
        for g in (2, 6):
            specs.append(("D", 9, 2, 0.008, g, 0.5, 1.0, 1, eps, 3, 200, 60000, 0.0, 16))
    for h in (0.003, 0.008):
        for g in (2, 6):
            specs.append(("E", 9, 2, h, g, 0.5, 1.0, 1, 0.0, 3, 400, 240000, 0.0, 12))
    with Pool(4) as p:
        R = dict((s, r) for s, r in p.imap_unordered(one, specs, chunksize=1))
    gname = {0: "poles only", 2: "Phase 11 postulate", 6: "noise rule"}

    out("A. Phase 10's growth window: share of universes with exactly 3 large  [numerical]")
    out("   D   W  h      | poles only | Phase 11 | noise rule")
    tot = {0: [], 2: [], 6: []}
    for s in specs:
        if s[0] != "A" or s[4] != 0:
            continue
        row = []
        for g in (0, 2, 6):
            ss = s[:4] + (g,) + s[5:]
            r = R[ss]
            tot[g].append(share3(r))
            row.append(f"{share3(r):.2f} {hist([b for b, _ in r])}")
        out(f"   {s[1]:2d} {s[2]:2d}  {s[3]:.3f} | " + " | ".join(row))
    for g in (0, 2, 6):
        a = np.array(tot[g])
        out(f"   {gname[g]:20s} mean share 3 = {a.mean():.2f}; 3 usual in {int((a > 0.5).sum())} of {len(a)}; >= 0.9 in {int((a >= 0.9).sum())}")
    out("   (hist = count of universes ending with 0,1,2,... large directions)")

    out("\nB. Control on the 3: births need q cancelling directions  [numerical]")
    for q in (0, 1, 2, 3):
        allb = []
        for s in specs:
            if s[0] == "B" and s[7] == q:
                allb += [b for b, _ in R[s]]
        out(f"   q = {q} (rule says >= {q + 2} unwound): ends with 0,1,2,..  large = {hist(allb)}")

    out("\nC. Single-block and random starts, D = 9, h = 0.008  [numerical]")
    for s in specs:
        if s[0] != "C":
            continue
        r = R[s]
        lab = "random 2..6" if s[9] == 0 else f"{s[9]} block(s) wide"
        out(f"   W={s[2]} start {lab:16s} pole pairs at births {s[12]:.1f}  {gname[s[4]]:18s}: share 3 {share3(r):.2f}  {hist([b for b, _ in r])}  unwound at first birth {sorted(set(u for _, u in r))}")

    out("\nD. Leak through a closed gate, D = 9, W = 2, h = 0.008  [numerical]")
    for s in specs:
        if s[0] == "D":
            r = R[s]
            out(f"   eps {s[8]:.0e}  {gname[s[4]]:18s}: share 3 {share3(r):.2f}  {hist([b for b, _ in r])}")

    out("\nE. Long runs (240,000 ticks, cap 400), D = 9, W = 2  [numerical]")
    for s in specs:
        if s[0] == "E":
            r = R[s]
            out(f"   h {s[3]:.3f}  {gname[s[4]]:18s}: share 3 {share3(r):.2f}  {hist([b for b, _ in r])}")
