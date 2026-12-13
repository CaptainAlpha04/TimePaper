"""
03  Do the extra ripple shapes of a 4th direction cost energy births cannot supply?  (Phase 14, part C)

Candidate ceiling (coordinator's first idea): a 4th open direction adds ripple shapes,
(m - 2)(m + 1)/2 = 2, 5, 9 for m = 3, 4, 5. If every shape had to be fed energy by born-empty
births, more shapes could mean a cost births cannot pay.

C1  Cheapest exact cancellation of one birth, measured two ways, m = 3, 4, 5 open, box 7 wide
    (Phase 13's scalar constraint, fractional partners)  [numerical, exact linear algebra]:
      size    sum of c^2 over partner births (minimum-norm solution)
      energy  gradient ("ripple") energy of the whole birth pattern, source included,
              sum over blocks, directions j, neighbours a of (c_j(x + e_a) - c_j(x))^2,
              minimised subject to exact cancellation (KKT system)
    compared with the same energy of the lone birth.
C2  Zero-point energy of the new shapes  [argument]: a newborn block is born in the vacuum
    (Phase 10, born empty). The vacuum already contains the zero-point motion of every ripple
    shape, so opening a direction does not ask births for energy per shape; the vacuum energy
    density that goes with it is the cosmological-constant problem, the same for any m.
C3  A ceiling built from a budget of ripple shapes needs an added constant  [exact + numerical]:
    the toy universe with "a birth may feed at most B ripple shapes" (ctools cmode 2, shapes of
    the unwound directions) and the same with shapes counted only on directions wider than a
    ruler (cmode 6). B between 2 and 5 is the only window that gives 3.
C4  Whole-block births are unit stretches at the block, so the cancellation is nonlinear right at
    the birth: a referee check on Phase 13  [estimate].
"""
import numpy as np, os, sys
import scipy.sparse as sps
import scipy.sparse.linalg as spl
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ctools import Tee, universe, count_large, hist
import importlib.util
spec = importlib.util.spec_from_file_location("b2", os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_cancel_above3.py"))

out = None


def op_open(shape, j):
    N = int(np.prod(shape)); idx = np.arange(N).reshape(shape)
    rows, cols, vals = [], [], []
    for a in range(len(shape)):
        if a == j:
            continue
        rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(np.full(N, -2.0))
        for s in (1, -1):
            nb = np.roll(idx, s, a)
            valid = np.ones(shape, bool)
            sl = [slice(None)] * len(shape); sl[a] = 0 if s == 1 else -1
            valid[tuple(sl)] = False
            rows.append(idx[valid]); cols.append(nb[valid]); vals.append(np.ones(valid.sum()))
    return sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))


def grad_op(shape):
    """forward differences inside the box, all directions stacked"""
    N = int(np.prod(shape)); idx = np.arange(N).reshape(shape)
    mats = []
    for a in range(len(shape)):
        sl0 = [slice(None)] * len(shape); sl1 = [slice(None)] * len(shape)
        sl0[a] = slice(0, -1); sl1[a] = slice(1, None)
        i0 = idx[tuple(sl0)].ravel(); i1 = idx[tuple(sl1)].ravel()
        M = sps.csr_matrix((np.concatenate([np.ones(i0.size), -np.ones(i0.size)]),
                            (np.concatenate([np.arange(i0.size)] * 2), np.concatenate([i1, i0]))), shape=(i0.size, N))
        mats.append(M)
    return sps.vstack(mats).tocsr()


def cheapest(m, n):
    shape = (n,) * m
    N = n ** m
    inter = np.ones(shape, bool)
    for a in range(m):
        sl = [slice(None)] * m; sl[a] = 0; inter[tuple(sl)] = False; sl[a] = -1; inter[tuple(sl)] = False
    rm = inter.ravel()
    e = np.zeros(N); e[np.ravel_multi_index(tuple(s // 2 for s in shape), shape)] = 1
    A = sps.hstack([op_open(shape, j)[rm] for j in range(1, m)]).tocsr()
    t = -(op_open(shape, 0)[rm] @ e)
    # minimum norm
    AAT = (A @ A.T).tocsc()
    x = A.T @ spl.spsolve(AAT, t)
    size = float(x @ x)
    res1 = float(np.abs(A @ x - t).max())
    # gradient energy: fields c_0 = e + c0' ... only partners vary; source fixed
    G = grad_op(shape)
    Gb = sps.block_diag([G] * (m - 1)).tocsr()
    Q = (Gb.T @ Gb).tocsr()
    g0 = G @ e
    E_src = float(g0 @ g0)
    # minimise |Gb x|^2 s.t. A x = t  (source energy separate: different direction, no cross term)
    K = sps.bmat([[2 * Q + 1e-10 * sps.eye(Q.shape[0]), A.T], [A, None]]).tocsc()
    rhs = np.concatenate([np.zeros(Q.shape[0]), t])
    sol = spl.spsolve(K, rhs)
    y = sol[:Q.shape[0]]
    E_p = float(y @ (Q @ y))
    res2 = float(np.abs(A @ y - t).max())
    return size, E_src, E_p, max(res1, res2)


def race(job):
    D, W, h, cm, B, rul = job
    r = [count_large(universe(D, W, h, 1, cm, B, rul, 1.0, 3, 200, 60000, hash((D, W, h, s)) % (2**31), 30)[0]) for s in range(16)]
    return job, r


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "03_ripple_energy_output.txt"))
    out("C1. Cheapest exact cancellation of one birth  [numerical, exact linear algebra]")
    out("   open m | box | size: sum c^2 | ripple energy: lone birth, partners, total | residual")
    for m, n in ((3, 5), (4, 5), (5, 5), (3, 7), (4, 7), (3, 9)):
        size, Es, Ep, res = cheapest(m, n)
        out(f"   {m:6d} | {n:3d} | {size:12.3f}  | {Es:6.1f}, {Ep:6.2f}, {Es+Ep:6.2f}       | {res:.0e}")
    out("   The lone birth's own ripple energy is 2m (a spike with 2m neighbours) and rises with m, but")
    out("   it is the birth's cost whatever happens; the extra energy needed to cancel it falls as m")
    out("   rises. More open directions make the cancellation cheaper, not dearer.")

    out("\nC2. Zero-point energy of the extra shapes  [argument]")
    out("   A newborn block is born in the vacuum (Phase 10). The vacuum already holds the zero-point")
    out("   motion of every ripple shape, so births do not pay per shape. Its energy density is the")
    out("   cosmological-constant problem, the same puzzle for any number of directions.")

    out("\nC3. A ceiling from a budget of B ripple shapes  [numerical; 16 universes per setting]")
    out("   (a) shapes counted on all unwound directions (cmode 2); (b) counted on directions wider than a")
    out("   ruler of 10 blocks (cmode 6). D = 9, h = 0.008, no poles (W = 0) and Phase 10 poles (W = 2).")
    jobs = [(9, W, 0.008, cm, B, 10.0) for cm in (2, 6) for W in (0, 2) for B in (1, 2, 3, 4.9, 5, 8, 9, 30)]
    with Pool(4) as p:
        R = dict(p.map(race, jobs))
    out("   rule  poles | B:   " + " ".join(f"{B:>5}" for B in (1, 2, 3, 4.9, 5, 8, 9, 30)) + "   (share ending with exactly 3 large)")
    for cm in (2, 6):
        for W in (0, 2):
            row = []
            for B in (1, 2, 3, 4.9, 5, 8, 9, 30):
                b = R[(9, W, 0.008, cm, B, 10.0)]
                row.append(f"{np.mean(np.array(b) == 3):5.2f}")
            out(f"   ({'a' if cm == 2 else 'b'})   W={W}  |      " + " ".join(row))
    out("   detail, rule (b), no poles: B -> histogram of large directions (0,1,2,3,4,5,6+):")
    for B in (1, 2, 4.9, 5, 9):
        out(f"      B = {B:>4}: " + " ".join(f"{x:4.2f}" for x in hist(R[(9, 0, 0.008, 6, B, 10.0)])))
    out("   Without poles, (a) blocks everything (all 9 unwound directions exceed any B < 27) or")
    out("   nothing: a rule that only counts directions treats them all alike. (b) gives exactly 3 for")
    out("   any B from 2 up to just under 5, but only because it has two added constants: the budget")
    out("   and the ruler; the other directions stop at the ruler's size, not small.")

    out("\nC4. Unit stretch at the birth (referee check on Phase 13)  [estimate]")
    out("   A whole-block birth stretches its own block by one block: strain ~ 1 at the core, so the")
    out("   linear counting fails within about one block of each birth, as in a crystal dislocation")
    out("   core. Away from the core the strain falls off and the linear counting holds; the core adds")
    out("   a fixed energy per birth, the same for every m (C1). Phase 13's floor survives with this caveat.")
