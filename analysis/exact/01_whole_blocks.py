"""
01  Do whole blocks force the cancellation to be exact?   (Phase 13, part A)

Setting: Phase 12's constraint on the births (the scalar, "energy" constraint of linearised GR,
docs/phase12-growth-law.md part B), on the lattice with whole-number births. c_j(x) = number of
births along direction j at block x. Residual curvature (lattice units, 1 = one block's worth
of curvature at one block):
        R(x) = sum_j  sum_{a != j}  Delta_a c_j(x),      Delta_a = second difference along a.
Exact cancellation means R = 0 everywhere (uniform growth, the k = 0 mode, is free).

A. The slice identity  [exact; Lean ExactCancel.lean]
   Summing R over a slice at fixed x_r kills every second difference except those along r:
        sum over slice(x_r) of R  =  Delta_r ( sum over j != r of S_j(x_r) ),
   S_j(x_r) = births along j inside that slice. Births along r itself drop out. With only two open
   directions i and j, the slice sums across j depend on i's births alone: births along j cannot
   touch them. So a birth along i can only be cancelled if every slice across j holds the same
   number of i-births: a correlation of i-births across the whole region. Holds for fractional
   births too. And the residual is a whole number at every block: not zero means at least one
   whole block's worth somewhere.
B. Periodic grids (tori): which random whole-number births along 0 can be cancelled exactly by
   whole-number partner births?  [exact integer lattice test, python-flint Hermite normal form]
   3 open: fractional births always cancel, but whole-number cancellation depends on the grid
   sizes through wrap-around "torsion" (a 4x4x3 grid allows it, 3x3x3 and 4x4x4 do not). That is
   an artifact of a small closed grid, not physics, so part C uses open regions.
C. Open regions (no wrap-around in the open directions, constraint imposed inside the region):
   a single +1 birth along 0 at the centre; partners chosen to cancel it exactly with the fewest
   births.  [exact integer optimisation, scipy milp/HiGHS, n = 5; linear programme for n = 5..17]
   3 open: is a small local cluster of whole blocks enough? 2 open (+ one wound direction, width 3):
   how far must the compensation reach?
D. What a leftover block costs  [estimate]
   One whole block of leftover curvature (R ~ 1/b^2 over one block) needs energy ~ M_P^2 b to pay
   for it; the largest energy fluctuation at block scale is ~ hbar c / b. Ratio (b / l_P)^2.
   Spread over many blocks the shortfall only grows, so the allowed leftover per birth is about
   (l_P / b)^4. Blocks are 800-3000 Planck lengths (Phase 10).
"""
import numpy as np, os, sys, itertools, time
import scipy.sparse as sps
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
import flint
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from etools import Tee

out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "01_whole_blocks_output.txt"))


def lap1(c, a):
    return np.roll(c, 1, a) - 2 * c + np.roll(c, -1, a)


def residual(cs, shape):
    D = len(shape)
    R = np.zeros(shape, dtype=np.int64)
    for j, c in cs.items():
        for a in range(D):
            if a != j:
                R += lap1(c, a)
    return R


def op_matrix(shape, j):
    """sparse integer matrix of c_j -> sum_{a != j} Delta_a c_j"""
    N = int(np.prod(shape))
    idx = np.arange(N).reshape(shape)
    rows, cols, vals = [], [], []
    for a in range(len(shape)):
        if a == j:
            continue
        for s, v in ((1, 1), (-1, 1), (0, -2)):
            rows.append(idx.ravel())
            cols.append(np.roll(idx, s, a).ravel())
            vals.append(np.full(N, v))
    return sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(N, N))


# ---------------- A ----------------
out("A. Slice identity on random integer fields  [exact check]")
rng = np.random.default_rng(13)
ok_all = True
for trial in range(200):
    D = int(rng.integers(2, 5))
    shape = tuple(int(x) for x in rng.integers(2, 6, size=D))
    cs = {j: rng.integers(-3, 4, size=shape) for j in range(D)}
    R = residual(cs, shape)
    for r in range(D):
        lhs = R.sum(axis=tuple(a for a in range(D) if a != r))
        S = sum(cs[j].sum(axis=tuple(a for a in range(D) if a != r)) for j in range(D) if j != r)
        rhs = np.roll(S, 1) - 2 * S + np.roll(S, -1)
        ok_all &= bool(np.array_equal(lhs, rhs))
out(f"   sum over slice(x_r) of R == Delta_r(sum_(j != r) S_j) in 200 random integer cases: {ok_all}")
out("   So with two open directions {i, j}, the j-slice sums of R are fixed by i's births alone.")


# ---------------- B ----------------
def in_lattice(gens, t):
    """is the integer vector t an integer combination of the columns gens? (HNF comparison)"""
    H1 = flint.fmpz_mat([[int(v) for v in g] for g in gens]).hnf()
    H2 = flint.fmpz_mat([[int(v) for v in g] for g in gens] + [[int(v) for v in t]]).hnf()
    nz = lambda H: [H.table()[k] for k in range(H.nrows()) if any(x != 0 for x in H.table()[k])]
    return nz(H1) == nz(H2)


def real_leftover(A0, Ap, t):
    x = np.linalg.lstsq(Ap, t, rcond=None)[0]
    return float(np.abs(Ap @ x - t).max())


out("\nB. Periodic grids: random whole-number births along 0, exact cancellation by partners  [exact lattice test]")
out("   widths        open dirs | fractional leftover (10 cases, max) | whole-number exact (of 10) | unit birth | torsion factors")
rng = np.random.default_rng(5)
for shape, opens in (((3, 3, 3), (0, 1, 2)), ((4, 4, 4), (0, 1, 2)), ((4, 4, 3), (0, 1, 2)),
                     ((3, 3, 3, 3), (0, 1, 2)), ((4, 4, 4), (0, 1))):
    partners = [j for j in opens if j]
    Apm = np.hstack([op_matrix(shape, j).toarray() for j in partners])
    gens = [Apm[:, k] for k in range(Apm.shape[1])]
    A0 = op_matrix(shape, 0).toarray()
    snf = flint.fmpz_mat([[int(v) for v in g] for g in gens]).snf()
    tors = [int(snf[k, k]) for k in range(min(snf.nrows(), snf.ncols())) if int(snf[k, k]) > 1]
    ok, fr = 0, 0.0
    for trial in range(10):
        t = -(A0 @ rng.poisson(1.0, size=shape).ravel())
        ok += in_lattice(gens, t)
        fr = max(fr, real_leftover(A0, Apm.astype(float), t.astype(float)))
    e = np.zeros(shape, dtype=int); e[(0,) * len(shape)] = 1
    unit = in_lattice(gens, -(A0 @ e.ravel()))
    out(f"   {str(shape):13s} {str(opens):9s} | {fr:35.1e} | {ok:26d} | {str(unit):10s} | {sorted(set(tors))}")
out("   3 open: fractional always cancels; whole numbers depend on grid size (wrap-around torsion): artifact.")
out("   2 open: not even fractional births cancel (part A: the slice sums across 1 are fixed by births along 0).")


# ---------------- C ----------------
def op_open(shape, periodic, j):
    """c_j -> sum_{a != j} Delta_a c_j on a box; periodic[a] wraps, otherwise zero outside the box"""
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


def box_problem(shape, periodic, opens):
    D = len(shape)
    inter = np.ones(shape, bool)
    for a in range(D):
        if not periodic[a]:
            sl = [slice(None)] * D; sl[a] = 0; inter[tuple(sl)] = False
            sl[a] = -1; inter[tuple(sl)] = False
    rmask = inter.ravel()
    e = np.zeros(shape); e[tuple(s // 2 for s in shape)] = 1
    t = -(op_open(shape, periodic, 0) @ e.ravel())[rmask]
    Ap = sps.hstack([op_open(shape, periodic, j)[rmask] for j in opens if j]).tocsr()
    return Ap, t


def box_int(shape, periodic, opens, K=20, tl=300):
    Ap, t = box_problem(shape, periodic, opens)
    n = Ap.shape[1]
    r = milp(np.ones(2 * n), constraints=LinearConstraint(sps.hstack([Ap, -Ap]).tocsr(), t, t),
             integrality=np.ones(2 * n), bounds=Bounds(np.zeros(2 * n), np.full(2 * n, K)),
             options={"time_limit": tl})
    if r.x is None:
        return None
    c = np.round(r.x[:n] - r.x[n:])
    return int(np.abs(c).sum()), int(np.abs(c).max()), "optimal" if r.status == 0 else "time limit"


def box_lp(shape, periodic, opens):
    Ap, t = box_problem(shape, periodic, opens)
    n = Ap.shape[1]
    r = linprog(np.ones(2 * n), A_eq=sps.hstack([Ap, -Ap]).tocsr(), b_eq=t, bounds=(0, None), method="highs")
    c = r.x[:n] - r.x[n:]
    return float(np.abs(c).sum()), float(np.abs(c).max())


out("\nC. Open regions: one +1 birth along 0 at the centre, cancelled exactly with the fewest partner births")
out("   Whole-number births, region 5 blocks wide  [exact integer optimisation]")
r3 = box_int((5, 5, 5), (False,) * 3, (0, 1, 2))
r2 = box_int((5, 5, 3), (False, False, True), (0, 1))
out(f"   3 open:                    {r3[0]} partner births, largest {r3[1]} ({r3[2]})")
out(f"   2 open + 1 wound (width 3): {r2[0]} partner births, largest {r2[1]} ({r2[2]})")
out("   Fractional births allowed, growing region  [linear programme, exact to solver precision]")
out("   width n | 3 open: total, largest | 2 open + wound: total, largest | (n^2 - 1)/4")
for n in (5, 7, 9, 11, 13, 15, 17):
    a = box_lp((n, n, n), (False,) * 3, (0, 1, 2))
    b = box_lp((n, n, 3), (False, False, True), (0, 1))
    out(f"   {n:7d} | {a[0]:6.2f}, {a[1]:5.2f}          | {b[0]:6.2f}, {b[1]:5.2f}                 | {(n * n - 1) / 4:6.1f}")
out("   3 open: a small cluster next to the birth cancels it; the total barely grows with the region.")
out("   2 open: the compensation grows with the area of the region: it has to reach the region's edge,")
out("   which for a real birth is the Hubble distance. Cut off at any finite reach, it leaves whole")
out("   blocks of curvature (part A), each costing part D's price.")

# ---------------- D ----------------
out("\nD. What one leftover block costs  [estimate]")
for b in (800, 3000):
    out(f"   b = {b} Planck lengths: energy needed / energy available at block scale ~ (b/l_P)^2 = {b**2:.1e};"
        f"  allowed leftover per birth, coarse-grained ~ (l_P/b)^4 = {b**-4.0:.1e}")
out("   Coarse-graining: n random leftover blocks in a region of side lam give curvature ~ sqrt(n)/lam^3")
out("   (3 space dims) x b^2 / b^2, needing energy density M_P^2 sqrt(f) (b/lam)^(3/2) / b^2, while the")
out("   vacuum supplies hbar/lam^4. The ratio grows like (lam/b)^(5/2): larger regions are worse, so")
out("   the block scale is the most forgiving, and even there f < (l_P/b)^4.")
out("   The born-empty hole and ordinary matter supply (H b)^2 of what is needed (Phase 12 B2): smaller still.")
