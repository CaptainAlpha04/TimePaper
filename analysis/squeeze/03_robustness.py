"""
03  Breaking the squeeze: growth rates, starting directions, wavelength, start width, leaks,
    longer runs and much larger regrowth.

Rule under test: Phase 10's pole race plus the transverse ripple gate (births in direction i
only if at least two other directions are at least c L_i wide; extent ruler), the best arm of
script 02. Each check changes one thing from the baseline D = 9, W = 2, c = 0.5, start 3 blocks.
24 universes per row unless noted. "Share 3" = share of universes ending with exactly 3
directions above 30 blocks.

  A. Growth-rate scan, h = 1e-4 ... 0.1, D = 5 ... 10 (poles only vs both)
  B. Wavelength factor c = 0.25, 0.5, 0.75, 1.0
  C. Start width 2, 3, 4, 6 blocks
  D. Leaky gate eps = 0, 1e-3, 1e-2, 5e-2
  E. Ripples alone with uneven start widths (no poles)
  F. Longer runs and larger regrowth: expansion continues to 10^9 blocks (batched births above
     2,000 blocks), 60,000 vs 240,000 ticks; does a 4th direction open late?

Labels: numerical (all); the rule's ingredients as in sqtools.py.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqtools import universe, count_large, Tee

N = 24


def run(job):
    D, W, h, gate, meas, c, eps, L0, Lcap, T, tag, Lbatch, n = job
    out = []
    for s in range(n):
        rng = np.random.default_rng(hash((D, W, h, L0, s, tag)) % (2**31))
        L0s = -1 if tag == "uneven" else L0
        L, t, left, t3, t4 = universe(D, W, h, gate, meas, c, eps, L0s, Lcap, T,
                                      int(rng.integers(2**31)), 0.0, 3.0, Lbatch)
        out.append((count_large(L), t3, t4, int(np.max(L)), left))
    return job, out


def share3(r):
    b = np.array([x[0] for x in r])
    return np.mean(b == 3), np.bincount(b, minlength=11)[:11].tolist()


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "03_robustness_output.txt"))
    hs = [1e-4, 2.5e-4, 5e-4, 1e-3, 2e-3, 4e-3, 8e-3, 0.016, 0.03, 0.1]
    jobs = []
    for D in (5, 6, 7, 8, 9, 10):
        for h in hs:
            for gate in (0, 2):
                jobs.append((D, 2, h, gate, 1, 0.5, 0.05, 3, 200, 120000, "A", 10**12, N))
    for c in (0.25, 0.5, 0.75, 1.0):
        for D in (6, 9):
            for h in (5e-4, 2e-3, 8e-3, 0.03):
                jobs.append((D, 2, h, 2, 1, c, 0.05, 3, 200, 120000, "B", 10**12, N))
    for L0 in (2, 3, 4, 6):
        for D in (6, 9):
            for h in (5e-4, 2e-3, 8e-3, 0.03):
                jobs.append((D, 2, h, 2, 1, 0.5, 0.05, L0, 200, 120000, "C", 10**12, N))
    for eps in (0.0, 1e-3, 1e-2, 5e-2):
        for D in (6, 9):
            for h in (5e-4, 2e-3, 8e-3, 0.03):
                jobs.append((D, 2, h, 4, 1, 0.5, eps, 3, 200, 120000, "D", 10**12, N))
    for D in (3, 6, 9):
        for h in (2e-3, 8e-3, 0.03):
            jobs.append((D, 0, h, 2, 1, 0.5, 0.05, 3, 200, 60000, "uneven", 10**12, 12))
    for D in (6, 9):
        for W in (2, 6):
            for h in (2e-3, 8e-3, 0.03):
                for T in (60000, 240000):
                    jobs.append((D, W, h, 2, 1, 0.5, 0.05, 3, 10**9, T, "F", 2000, 16))
    jobs.sort(key=lambda j: -j[9] * (1 + (j[0] >= 9)))
    with Pool(4) as p:
        res = dict(p.map(run, jobs, chunksize=1))

    out("A. Growth-rate scan, W = 2, c = 0.5, start 3 blocks, 120,000 ticks: share of universes with exactly 3  [numerical]")
    out("   D | rule        | " + " ".join(f"{h:7.4f}" for h in hs))
    for D in (5, 6, 7, 8, 9, 10):
        for gate, nm in ((0, "poles only"), (2, "both      ")):
            row = [share3(res[(D, 2, h, gate, 1, 0.5, 0.05, 3, 200, 120000, "A", 10**12, N)])[0] for h in hs]
            out(f"  {D:2d} | {nm}  | " + " ".join(f"{x:7.2f}" for x in row))
    out("   Typical outcomes for 'both' (counts of universes with 0..10 large directions):")
    for D in (5, 6, 7, 8, 9, 10):
        for h in (1e-4, 1e-3, 0.03):
            out(f"   D={D:2d} h={h:6.4f}: {share3(res[(D, 2, h, 2, 1, 0.5, 0.05, 3, 200, 120000, 'A', 10**12, N)])[1]}")

    out("\nB. Wavelength factor c (a wave along i is c times as long as direction i), W = 2: share 3  [numerical]")
    out("   c    | D=6: h=0.0005 0.002 0.008 0.03 | D=9: h=0.0005 0.002 0.008 0.03")
    for c in (0.25, 0.5, 0.75, 1.0):
        r6 = [share3(res[(6, 2, h, 2, 1, c, 0.05, 3, 200, 120000, "B", 10**12, N)])[0] for h in (5e-4, 2e-3, 8e-3, 0.03)]
        r9 = [share3(res[(9, 2, h, 2, 1, c, 0.05, 3, 200, 120000, "B", 10**12, N)])[0] for h in (5e-4, 2e-3, 8e-3, 0.03)]
        out(f"   {c:4.2f} |      " + "  ".join(f"{x:4.2f}" for x in r6) + "  |      " + "  ".join(f"{x:4.2f}" for x in r9))

    out("\nC. Start width (blocks per direction at the start), W = 2, c = 0.5: share 3  [numerical]")
    out("   L0 | D=6: h=0.0005 0.002 0.008 0.03 | D=9: h=0.0005 0.002 0.008 0.03")
    for L0 in (2, 3, 4, 6):
        r6 = [share3(res[(6, 2, h, 2, 1, 0.5, 0.05, L0, 200, 120000, "C", 10**12, N)]) for h in (5e-4, 2e-3, 8e-3, 0.03)]
        r9 = [share3(res[(9, 2, h, 2, 1, 0.5, 0.05, L0, 200, 120000, "C", 10**12, N)]) for h in (5e-4, 2e-3, 8e-3, 0.03)]
        out(f"   {L0:2d} |      " + "  ".join(f"{x[0]:4.2f}" for x in r6) + "  |      " + "  ".join(f"{x[0]:4.2f}" for x in r9))
        st = [x[1][0] for x in r6 + r9]
        if sum(st):
            out(f"        stalled universes (no direction large) per column: {st}")

    out("\nD. Leaky gate: a closed gate still lets eps of the births through, W = 2: share 3  [numerical]")
    out("   eps   | D=6: h=0.0005 0.002 0.008 0.03 | D=9: h=0.0005 0.002 0.008 0.03")
    for eps in (0.0, 1e-3, 1e-2, 5e-2):
        r6 = [share3(res[(6, 2, h, 4, 1, 0.5, eps, 3, 200, 120000, "D", 10**12, N)])[0] for h in (5e-4, 2e-3, 8e-3, 0.03)]
        r9 = [share3(res[(9, 2, h, 4, 1, 0.5, eps, 3, 200, 120000, "D", 10**12, N)])[0] for h in (5e-4, 2e-3, 8e-3, 0.03)]
        out(f"   {eps:5.3f} |      " + "  ".join(f"{x:4.2f}" for x in r6) + "  |      " + "  ".join(f"{x:4.2f}" for x in r9))

    out("\nE. Ripples alone (no poles), each universe starting with all directions 2 to 6 blocks wide  [numerical]")
    for D in (3, 6, 9):
        for h in (2e-3, 8e-3, 0.03):
            r = res[(D, 0, h, 2, 1, 0.5, 0.05, 3, 200, 60000, "uneven", 10**12, 12)]
            b = sorted(x[0] for x in r)
            out(f"   D={D} h={h:6.4f}: large directions per universe {b}")

    out("\nF. Longer runs and larger regrowth (expansion continues up to 10^9 blocks), 16 universes  [numerical]")
    out("   D W  h      | 60,000 ticks: outcomes 0..7   | 240,000 ticks: outcomes 0..7 | largest width reached")
    for D in (6, 9):
        for W in (2, 6):
            for h in (2e-3, 8e-3, 0.03):
                a = res[(D, W, h, 2, 1, 0.5, 0.05, 3, 10**9, 60000, "F", 2000, 16)]
                b = res[(D, W, h, 2, 1, 0.5, 0.05, 3, 10**9, 240000, "F", 2000, 16)]
                ha = np.bincount([x[0] for x in a], minlength=8)[:8].tolist()
                hb = np.bincount([x[0] for x in b], minlength=8)[:8].tolist()
                out(f"   {D} {W}  {h:6.4f} | {ha} | {hb} | {max(x[3] for x in b):.2e}")
