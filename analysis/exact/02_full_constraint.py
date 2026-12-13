"""
02  The full set of constraints, not only the energy one   (Phase 13, part B)

Phase 12 used one of general relativity's n + 1 constraint equations: the energy (Hamiltonian)
one. The other n are the momentum constraints. Births that are born empty carry no momentum
either, and below the Hubble scale nothing nearby can supply the momentum needed (estimate,
part B4), so the birth pattern must obey all of them.

Setting: n space directions, comoving block labels as coordinates, no shift (blocks keep their
labels). The rate of births per block in each direction and orientation is the extrinsic
curvature perturbation dK_ab (a symmetric tensor). Linearised constraints with no energy and no
momentum added, sub-Hubble:
    momentum   d_b dK_ab - d_a dK = 0           (n equations)
    energy     follows: with dh = integral of dK from zero, d_b h_ab = d_a h, so the linearised
               curvature d_a d_b h_ab - lap h = 0.

B1  momentum constraint => energy constraint (linearised)  [exact, sympy]
B2  per Fourier mode, the allowed patterns are ripples (transverse traceless) plus a relabelling
    of time (dK_ab ~ k_a k_b); count them numerically against (m-2)(m+1)/2  [exact formula,
    numerical check], including wound directions (which take no births: dK_ab = 0 if a or b is
    wound) and waves that vary along wound directions.
B3  births that only stretch along the grid axes (diagonal dK, as in Phase 12): a wave that
    varies along every wide direction allows no diagonal pattern at all, in any number of
    directions  [exact; Lean ExactCancel.lean: axis_generic_zero]. Plus a check of the closed form
    used for gate 8 in etools.py against brute force over all sets of wound directions.
B4  momentum budget  [estimate]
"""
import numpy as np, itertools, os, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from etools import Tee, axis_full_weight

out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_full_constraint_output.txt"))

# ---------------- B1 ----------------
out("B1. Momentum constraint implies the energy constraint  [exact, symbolic]")
for n in (2, 3, 4):
    xs = sp.symbols(f"x1:{n+1}", real=True)
    H = sp.Matrix(n, n, lambda a, b: sp.Function(f"h{min(a,b)}{max(a,b)}")(*xs))
    tr = H.trace()
    mom = [sum(sp.diff(H[a, b], xs[b]) for b in range(n)) - sp.diff(tr, xs[a]) for a in range(n)]
    R = sum(sp.diff(H[a, b], xs[a], xs[b]) for a in range(n) for b in range(n)) - sum(sp.diff(tr, x, 2) for x in xs)
    # R equals the divergence of the momentum expression
    ok = sp.simplify(R - sum(sp.diff(mom[a], xs[a]) for a in range(n))) == 0
    out(f"   n = {n}: linearised curvature R = d_a (d_b h_ab - d_a h) identically: {ok}")
out("   So if d_b h_ab = d_a h (the integrated momentum constraint, starting from no perturbation),")
out("   the energy constraint R = 0 holds automatically. The converse fails: Phase 12 checked the")
out("   weaker one.")


# ---------------- B2 ----------------
def sym_basis(U, D):
    B = []
    for a, b in itertools.combinations_with_replacement(U, 2):
        M = np.zeros((D, D))
        M[a, b] = M[b, a] = 1.0
        B.append(M)
    return B


def count_modes(D, U, k):
    """dimension of allowed dK on U (momentum constraint) and of the time-relabelling part"""
    B = sym_basis(U, D)
    if not B:
        return 0, 0
    rows = []
    for a in range(D):
        rows.append([float(M[a] @ k - k[a] * np.trace(M)) for M in B])
    A = np.array(rows)
    sv = np.linalg.svd(A, compute_uv=False)
    rank = int(np.sum(sv > 1e-9 * max(1.0, sv.max() if sv.size else 1.0)))
    allowed = len(B) - rank
    # time relabelling k_a k_b allowed only if it lives on U
    gauge = 1 if np.allclose([k[a] for a in range(D) if a not in U], 0) and np.linalg.norm(k) > 0 else 0
    return allowed, gauge


out("\nB2. Allowed birth patterns per wave, minus time relabelling = ripple shapes  [numerical check of exact count]")
out("   m = unwound directions, D = 6. 'k on unwound' = wave varies only along unwound directions;")
out("   'k mixed' = varies along unwound and wound; 'k on wound' = varies only along wound ones.")
out("   m | k on unwound: ripples (formula) | k mixed: ripples (formula) | k on wound: ripples (formula)")
rng = np.random.default_rng(7)
D = 6
allok = True
for m in range(1, 6):
    U = list(range(m))
    kU = np.zeros(D); kU[:m] = rng.normal(size=m)
    kM = rng.normal(size=D)
    kW = np.zeros(D); kW[m:] = rng.normal(size=D - m)
    a1, g1 = count_modes(D, U, kU)
    a2, g2 = count_modes(D, U, kM)
    a3, g3 = count_modes(D, U, kW)
    f1 = max(0, (m - 2) * (m + 1) // 2)
    f3 = m * (m + 1) // 2 - 1
    r1, r2, r3 = a1 - g1, a2 - g2, a3 - g3
    allok &= (r1 == f1 and r2 == f1 and r3 == f3)
    out(f"   {m} | {r1} ({f1})                         | {r2} ({f1})                    | {r3} ({f3})")
out(f"   all match the formulas: {allok}")
out("   So with births free to stretch in any orientation, below the Hubble scale the only free")
out("   (non-relabelling) part of the birth pattern is a ripple. Ripples on the unwound directions")
out("   exist for every wave only if m >= 3; with m = 2 only for waves that vary along wound")
out("   directions alone (births identical across the open plane: sheets); with m = 1 never.")
out("   This is Phase 12's rule stated for all waves at once, with no partner bookkeeping, and the")
out("   3 is literally 'room for a ripple'.")

# ---------------- B3 ----------------
out("\nB3. Births only along grid axes (diagonal dK)  [exact]")
out("   Momentum constraint for diagonal e_a(x): d_a (sum over j != a of e_j) = 0 for each a.")
out("   For a wave varying along a set S of directions: e_a equal to the total T for a in S, so if")
out("   S is every direction, e_a = T for all a and T = n T, hence T = 0 and all e_a = 0.")
for n in (2, 3, 4, 5, 6):
    k = rng.normal(size=n)
    A = np.array([[(-k[a] if j != a else 0.0) for j in range(n)] for a in range(n)])
    out(f"   n = {n}: generic wave, diagonal null space dimension = {n - np.linalg.matrix_rank(A)}")
out("   So random births that only stretch along axes break the momentum constraint in ANY number")
out("   of directions; Phase 7 already found gravity needs a full tensor per block.")


def brute_axis(L, wound, i, xi):
    """brute force: births along i excite every wave varying along subsets S of wide dirs;
    each must be solvable with diagonal births on unwound dirs, e_i fixed nonzero."""
    D = len(L)
    Wd = [a for a in range(D) if L[a] > xi]
    U = [a for a in range(D) if wound[a] == 0]
    for r in range(1, len(Wd) + 1):
        for S in itertools.combinations(Wd, r):
            # unknowns e_j for j in U; equations: for a in S: sum_{j != a} e_j = 0
            idx = {j: n for n, j in enumerate(U)}
            rows = []
            for a in S:
                rows.append([0.0 if j == a else 1.0 for j in U])
            A = np.array(rows) if rows else np.zeros((0, len(U)))
            # need a solution with e_i = 1: solve A e = 0 with e_i = 1
            ci = A[:, idx[i]].copy()
            Ao = np.delete(A, idx[i], axis=1)
            if Ao.shape[1] == 0:
                ok = np.allclose(ci, 0)
            else:
                x, *_ = np.linalg.lstsq(Ao, -ci, rcond=None)
                ok = np.allclose(Ao @ x + ci, 0, atol=1e-9)
            if not ok:
                return 0.0
    return 1.0


agree = 0
tot = 0
for trial in range(3000):
    Dd = int(rng.integers(2, 7))
    L = rng.integers(1, 5, size=Dd).astype(np.int64)
    wound = (rng.random(Dd) < 0.4).astype(np.int64)
    U = [a for a in range(Dd) if wound[a] == 0]
    if not U:
        continue
    i = int(rng.choice(U))
    xi = float(rng.integers(1, 3))
    tot += 1
    agree += int(brute_axis(L, wound, i, xi) == axis_full_weight(L, wound, i, xi))
out(f"   closed form for gate 8 vs brute force over wave supports: agree in {agree} of {tot} random cases")

# ---------------- B4 ----------------
out("\nB4. Momentum budget below the Hubble scale  [estimate]")
out("   Breaking the momentum constraint by an amount set by births at the Hubble rate on scale")
out("   lam needs a momentum density ~ M_P^2 H / lam. Matter can carry at most ~ rho ~ M_P^2 H^2.")
out("   Ratio needed / available ~ 1 / (H lam): large below the Hubble length, as for energy.")
