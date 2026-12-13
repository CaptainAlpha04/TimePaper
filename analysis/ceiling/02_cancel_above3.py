"""
02  Does exact whole-block cancellation get harder above 3 open directions?   (Phase 14, part B)

Candidate ceiling: Phase 13 showed a birth must be cancelled exactly, block by block. If that
cancellation became over-determined (no solution) or much more expensive with 4 or more open
directions, the same rule that gives the floor would also give a ceiling.

Setting: exactly Phase 13 part C (analysis/exact/01_whole_blocks.py): Phase 12's scalar
constraint on whole-number births, residual R(x) = sum_j sum_{a != j} Delta_a c_j(x), one +1
birth along direction 0 at the centre of an open box, partner births along the other open
directions chosen to cancel it exactly inside the box.

B1  count of free birth patterns per wave with the full constraint set, (m - 2)(m + 1)/2, versus
    m  [exact; Lean Ceiling.lean modes_strict_mono]: the system gets MORE under-determined.
B2  fewest whole-number partner births, box 5 wide, m = 2 (+ wound), 3, 4, 5 open
    [exact integer optimisation, HiGHS]
B3  fractional partners, growing box: total and largest partner birth vs width, m = 2..5
    [linear programme]
B4  the same with a cut-off reach: partners allowed only within distance r of the birth
    (Chebyshev), m = 3, 4, 5: smallest reach that cancels exactly  [exact integer optimisation]
"""
import numpy as np, os, sys, time
import scipy.sparse as sps
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ctools import Tee

out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_cancel_above3_output.txt"))


def op_open(shape, periodic, j):
    N = int(np.prod(shape)); idx = np.arange(N).reshape(shape)
    rows, cols, vals = [], [], []
    for a in range(len(shape)):
        if a == j:
            continue
        rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(np.full(N, -2.0))
        for s in (1, -1):
            nb = np.roll(idx, s, a)
            valid = np.ones(shape, bool)
            if not periodic[a]:
                sl = [slice(None)] * len(shape); sl[a] = 0 if s == 1 else -1
                valid[tuple(sl)] = False
            rows.append(idx[valid]); cols.append(nb[valid]); vals.append(np.ones(valid.sum()))
    return sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))


def problem(shape, periodic, opens, reach=None):
    D = len(shape)
    inter = np.ones(shape, bool)
    for a in range(D):
        if not periodic[a]:
            sl = [slice(None)] * D; sl[a] = 0; inter[tuple(sl)] = False
            sl[a] = -1; inter[tuple(sl)] = False
    rmask = inter.ravel()
    ctr = tuple(s // 2 for s in shape)
    e = np.zeros(shape); e[ctr] = 1
    t = -(op_open(shape, periodic, 0) @ e.ravel())[rmask]
    blocks = []
    for j in opens:
        if j == 0:
            continue
        A = op_open(shape, periodic, j)[rmask]
        if reach is not None:
            grid = np.indices(shape)
            dist = np.max(np.abs(grid - np.array(ctr).reshape((-1,) + (1,) * D)), axis=0).ravel()
            A = A[:, dist <= reach]
        blocks.append(A)
    return sps.hstack(blocks).tocsr(), t


def solve_int(shape, periodic, opens, reach=None, K=20, tl=600):
    Ap, t = problem(shape, periodic, opens, reach)
    n = Ap.shape[1]
    r = milp(np.ones(2 * n), constraints=LinearConstraint(sps.hstack([Ap, -Ap]).tocsr(), t, t),
             integrality=np.ones(2 * n), bounds=Bounds(np.zeros(2 * n), np.full(2 * n, K)),
             options={"time_limit": tl})
    if r.x is None:
        return None
    c = np.round(r.x[:n] - r.x[n:])
    return int(np.abs(c).sum()), int(np.abs(c).max()), "optimal" if r.status == 0 else "time limit"


def solve_lp(shape, periodic, opens):
    Ap, t = problem(shape, periodic, opens)
    n = Ap.shape[1]
    r = linprog(np.ones(2 * n), A_eq=sps.hstack([Ap, -Ap]).tocsr(), b_eq=t, bounds=(0, None), method="highs")
    if r.status != 0:
        return None
    c = r.x[:n] - r.x[n:]
    return float(np.abs(c).sum()), float(np.abs(c).max())


out("B1. Free birth patterns per wave with every constraint, (m-2)(m+1)/2  [exact; Lean]")
out("   m:      " + " ".join(f"{m:3d}" for m in range(1, 9)))
out("   shapes: " + " ".join(f"{max(0,(m-2)*(m+1)//2):3d}" for m in range(1, 9)))
out("   Each extra open direction adds m more free shapes: the cancellation gets looser, never")
out("   over-determined. Constraints per block grow like m + 1, unknowns like m(m + 1)/2.")

out("\nB2. Fewest whole-number partner births cancelling one birth exactly, box 5 wide  [exact integer optimisation]")
cases = [("2 open + 1 wound (width 3)", (5, 5, 3), (False, False, True), (0, 1)),
         ("3 open", (5, 5, 5), (False,) * 3, (0, 1, 2)),
         ("4 open", (5, 5, 5, 5), (False,) * 4, (0, 1, 2, 3)),
         ("5 open", (5, 5, 5, 5, 5), (False,) * 5, (0, 1, 2, 3, 4))]
for name, sh, per, op in cases:
    t0 = time.time()
    r = solve_int(sh, per, op)
    out(f"   {name:28s}: {r[0]:3d} partner births, largest {r[1]} ({r[2]}, {time.time()-t0:.0f} s)")

out("\nB3. Fractional partners, total and largest vs box width  [linear programme]")
out("   width | 2 open + wound | 3 open        | 4 open        | 5 open")
for n in (5, 7, 9):
    row = []
    for name, sh, per, op in cases:
        D = len(sh)
        shape = tuple(n if not p else 3 for p in per)
        if np.prod(shape) > 2.0e4:
            row.append("      -      "); continue
        r = solve_lp(shape, per, op)
        row.append(f"{r[0]:6.2f}, {r[1]:4.2f}")
    out(f"   {n:5d} | " + " | ".join(row))

out("\nB4. Smallest reach (blocks from the birth) at which whole-number partners cancel exactly  [exact integer optimisation]")
for name, sh, per, op in cases[1:]:
    for reach in (0, 1, 2):
        r = solve_int(sh, per, op, reach=reach, tl=300)
        if r is not None:
            out(f"   {name:8s}: reach {reach}: {r[0]} partner births, largest {r[1]} ({r[2]})")
            break
        out(f"   {name:8s}: reach {reach}: no exact cancellation")
out("\n   Reading: more open directions make the cancellation smaller and more local, not harder.")
out("   The rule that gives the floor cannot give a ceiling.")
