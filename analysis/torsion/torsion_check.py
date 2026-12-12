"""
Exact check of the open torsion step in the time-paper conversation.

Pure Python, exact rational arithmetic (fractions.Fraction), no dependencies.
All statements are algebraic and pointwise, so we work in an orthonormal
frame where the tetrad is e^I = dx^I (any nondegenerate tetrad can be brought
to this form at a point; the equations are frame-covariant).

Checks performed
 1. D(e^I ^ e^J) = T^I ^ e^J - T^J ^ e^I  (correct graded Leibniz sign).
    Build the 24x24 linear map T -> D(e^I ^ e^J) and compute its rank.
 2. The same for the dual branch B = *(e ^ e).
 3. The conversation's version with a plus sign, T^I^e^J + e^I^T^J, and whether
    pure vector torsion solves the correct and the plus-sign equations.
 4. Rank of the map restricted to each irreducible torsion piece
    (vector 4, axial 4, tensor 16).
 5. Simplicity constraint Sigma^{IJKL} = 0: both geometric branches satisfy it
    for a random tetrad; Jacobian rank at B = e^e (number of independent
    constraints) and the dimension of the geometric branch.
 6. Plebanski field equation F_IJ = phi_IJKL B^KL with T = 0, so F = Riemann:
    which Riemann tensors are allowed in each branch, with phi epsilon-traceless
    (the action as written in the chat) and with a free trace part.
"""

from fractions import Fraction as Fr
from itertools import combinations, permutations
import random

N = 4
ETA = [-1, 1, 1, 1]  # eta_IJ = diag(-1, 1, 1, 1); results do not depend on this choice
PAIRS = list(combinations(range(N), 2))  # 6 index pairs I<J
TRIPLES = list(combinations(range(N), 3))  # 4 basis 3-forms


def perm_sign(p):
    p = list(p)
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def eps_lower(i, j, k, l):
    if len({i, j, k, l}) < 4:
        return 0
    return perm_sign((i, j, k, l))  # eps_0123 = +1


def eps_upper(i, j, k, l):
    # raise all four indices with eta: eps^0123 = det(eta^-1) * eps_0123 = -1
    return eps_lower(i, j, k, l) * ETA[i] * ETA[j] * ETA[k] * ETA[l]


# ---------------------------------------------------------------- exact linear algebra
def rank(rows):
    m = [list(map(Fr, r)) for r in rows]
    if not m:
        return 0
    ncol = len(m[0])
    r = 0
    for c in range(ncol):
        piv = None
        for i in range(r, len(m)):
            if m[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        pv = m[r][c]
        m[r] = [x / pv for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        r += 1
        if r == len(m):
            break
    return r


def nullspace(rows, ncol):
    """Basis of the null space of the matrix (list of rows)."""
    m = [list(map(Fr, r)) for r in rows]
    pivcols = []
    r = 0
    for c in range(ncol):
        piv = None
        for i in range(r, len(m)):
            if m[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        pv = m[r][c]
        m[r] = [x / pv for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        pivcols.append(c)
        r += 1
    free = [c for c in range(ncol) if c not in pivcols]
    basis = []
    for fc in free:
        v = [Fr(0)] * ncol
        v[fc] = Fr(1)
        for i, pc in enumerate(pivcols):
            v[pc] = -m[i][fc]
        basis.append(v)
    return basis


# ---------------------------------------------------------------- forms in the frame basis
# 1-form: list of 4; 2-form: dict {(a,b) a<b: coeff}; 3-form: dict {(a,b,c) sorted: coeff}
def wedge_11(u, v):
    out = {}
    for a, b in PAIRS:
        out[(a, b)] = u[a] * v[b] - u[b] * v[a]
    return out


def wedge_21(w, v):
    """(2-form) ^ (1-form) -> 3-form, components on sorted triples."""
    out = {t: Fr(0) for t in TRIPLES}
    for (a, b), c2 in w.items():
        if c2 == 0:
            continue
        for c in range(N):
            if v[c] == 0 or c in (a, b):
                continue
            idx = (a, b, c)
            srt = tuple(sorted(idx))
            out[srt] += c2 * v[c] * perm_sign([srt.index(x) for x in idx])
    return out


def wedge_22(w1, w2):
    """(2-form) ^ (2-form) -> coefficient of e^0^e^1^e^2^e^3."""
    s = Fr(0)
    for (a, b), x in w1.items():
        for (c, d), y in w2.items():
            if len({a, b, c, d}) == 4:
                s += x * y * perm_sign((a, b, c, d))
    return s


def add3(x, y, sx=1, sy=1):
    return {t: sx * x[t] + sy * y[t] for t in TRIPLES}


def unit(i):
    v = [Fr(0)] * N
    v[i] = Fr(1)
    return v


E = [unit(i) for i in range(N)]  # tetrad e^I = dx^I

# torsion unknowns T^I_{ab}, a<b : 24 variables, index = 6*I + pair_index
NVAR = N * len(PAIRS)


def torsion_from_vector(x):
    """x: list of 24 numbers -> T^I as 2-forms {pair: coeff} (T^I = 1/2 T^I_ab e^a^e^b = sum_{a<b} T^I_ab e^a^e^b)."""
    return [{p: Fr(x[N * 0 + 6 * I + k]) for k, p in enumerate(PAIRS)} for I in range(N)]


def DB_geometric(T, sign=-1):
    """D(e^I ^ e^J) = T^I ^ e^J + sign * T^J ^ e^I (correct sign = -1)."""
    out = {}
    for I, J in PAIRS:
        out[(I, J)] = add3(wedge_21(T[I], E[J]), wedge_21(T[J], E[I]), 1, sign)
    return out


def DB_plus_conversation(T):
    """The chat's expression T^I^e^J + e^I^T^J, kept for all ordered (I,J) incl. I=J."""
    out = {}
    for I in range(N):
        for J in range(N):
            # e^I ^ T^J = T^J ^ e^I (2-form and 1-form commute)
            out[(I, J)] = add3(wedge_21(T[I], E[J]), wedge_21(T[J], E[I]), 1, 1)
    return out


def matrix_of(linear_fn):
    cols = []
    for k in range(NVAR):
        x = [0] * NVAR
        x[k] = 1
        res = linear_fn(torsion_from_vector(x))
        col = []
        for key in sorted(res):
            for t in TRIPLES:
                col.append(res[key][t])
        cols.append(col)
    nrow = len(cols[0])
    return [[cols[c][r] for c in range(NVAR)] for r in range(nrow)]


def raise_frame(I):
    return ETA[I]


def dual_pair_form(I, J, forms_ee):
    """(*B)^{IJ} = 1/2 eps^{IJ}_{KL} B^{KL}, with eps^{IJ}_{KL} = eps^{IJMN} eta_MK eta_NL."""
    out = {p: Fr(0) for p in PAIRS}
    for K, L in PAIRS:
        coeff = Fr(eps_upper(I, J, K, L) * ETA[K] * ETA[L])  # sum over K<L counts the 1/2 * 2
        if coeff == 0:
            continue
        for p in PAIRS:
            out[p] += coeff * forms_ee[(K, L)][p]
    return out


def DB_dual(T):
    """D( *(e^e) )^{IJ} = 1/2 eps^{IJ}_{KL} D(e^K^e^L) (eps is constant, D eta = 0)."""
    base = DB_geometric(T, -1)
    out = {}
    for I, J in PAIRS:
        acc = {t: Fr(0) for t in TRIPLES}
        for K, L in PAIRS:
            coeff = Fr(eps_upper(I, J, K, L) * ETA[K] * ETA[L])
            if coeff:
                acc = add3(acc, base[(K, L)], 1, coeff)
        out[(I, J)] = acc
    return out


# ---------------------------------------------------------------- irreducible torsion pieces
def T_full(x):
    """Return T^I_{ab} as a full 4x4x4 array (antisymmetric in ab) from 24-vector x."""
    t = [[[Fr(0)] * N for _ in range(N)] for _ in range(N)]
    for I in range(N):
        for k, (a, b) in enumerate(PAIRS):
            t[I][a][b] = Fr(x[6 * I + k])
            t[I][b][a] = -Fr(x[6 * I + k])
    return t


def vec_from_full(t):
    return [t[I][a][b] for I in range(N) for (a, b) in PAIRS]


def vector_piece_basis():
    # T^I_{ab} = delta^I_a V_b - delta^I_b V_a
    basis = []
    for c in range(N):
        t = [[[Fr(0)] * N for _ in range(N)] for _ in range(N)]
        for I in range(N):
            for a in range(N):
                for b in range(N):
                    t[I][a][b] = Fr((1 if I == a else 0) * (1 if b == c else 0) - (1 if I == b else 0) * (1 if a == c else 0))
        basis.append(vec_from_full(t))
    return basis


def axial_piece_basis():
    # T_{Iab} = eps_{Iabc} A^c, then raise I with eta: T^I_{ab} = eta^{II} eps_{Iabc} A^c
    basis = []
    for c in range(N):
        t = [[[Fr(0)] * N for _ in range(N)] for _ in range(N)]
        for I in range(N):
            for a in range(N):
                for b in range(N):
                    t[I][a][b] = Fr(ETA[I] * eps_lower(I, a, b, c))
        basis.append(vec_from_full(t))
    return basis


def projections():
    """Split R^24 = vector (4) + axial (4) + tensor (16): tensor = traceless and with no totally antisymmetric part."""
    # trace map: v_b = T^a_{ab}
    trace_rows = []
    for b in range(N):
        row = [Fr(0)] * NVAR
        for a in range(N):
            if a == b:
                continue
            x = [0] * NVAR
            for I in range(N):
                pass
        # build via full arrays
        for k in range(NVAR):
            x = [0] * NVAR
            x[k] = 1
            t = T_full(x)
            row[k] = sum(t[a][a][b] for a in range(N))
        trace_rows.append(row)
    # totally antisymmetric part: T_[Iab] for I<a<b, with I lowered
    anti_rows = []
    for (I, a, b) in TRIPLES:
        row = [Fr(0)] * NVAR
        for k in range(NVAR):
            x = [0] * NVAR
            x[k] = 1
            t = T_full(x)
            low = lambda i, j, l: ETA[i] * t[i][j][l]
            row[k] = low(I, a, b) + low(a, b, I) + low(b, I, a)
        anti_rows.append(row)
    return trace_rows, anti_rows


# ---------------------------------------------------------------- simplicity constraint
def random_tetrad(seed):
    rnd = random.Random(seed)
    while True:
        m = [[Fr(rnd.randint(-5, 5)) for _ in range(N)] for _ in range(N)]
        if rank(m) == N:
            return m


def B_geom_from_tetrad(e):
    return {(I, J): wedge_11(e[I], e[J]) for I, J in PAIRS}


def B_dual_from(Bgeom):
    return {(I, J): dual_pair_form(I, J, Bgeom) for I, J in PAIRS}


def BB(B, IJ, KL):
    return wedge_22(B[IJ], B[KL])


def ordered(I, J):
    return ((I, J), 1) if I < J else ((J, I), -1)


def Sigma(B):
    """Sigma^{IJKL} = B^IJ^B^KL - eps^{IJKL}/24 * eps_MNPQ B^MN^B^PQ (as volume-form coefficients)."""
    tr = Fr(0)
    for M, Nn, P, Q in permutations(range(N), 4):
        (p1, s1), (p2, s2) = ordered(M, Nn), ordered(P, Q)
        tr += eps_lower(M, Nn, P, Q) * s1 * s2 * BB(B, p1, p2)
    out = {}
    for p1 in PAIRS:
        for p2 in PAIRS:
            if p2 < p1:
                continue
            I, J = p1
            K, L = p2
            # project out the part along eps: divide by eps_ABCD eps^ABCD (= -24 for
            # Lorentzian eta with eps^IJKL the eta-raised tensor; = +24 if eps^IJKL is
            # read as the bare permutation symbol, which is the chat's 1/24 convention)
            out[(p1, p2)] = BB(B, p1, p2) - Fr(eps_upper(I, J, K, L)) * tr / EPS_NORM
    return out


EPS_NORM = sum(eps_lower(*q) * eps_upper(*q) for q in permutations(range(4), 4))


def simplicity_jacobian_rank(B0):
    keys = [(p, q) for p in PAIRS for q in PAIRS]  # 36 B components
    base = Sigma(B0)
    rows_by_var = []
    # Sigma is quadratic, so the linearisation is exact by finite difference with
    # symmetric difference: (S(B0+h)-S(B0-h))/2h
    for (pIJ, pab) in keys:
        Bp = {k: dict(v) for k, v in B0.items()}
        Bm = {k: dict(v) for k, v in B0.items()}
        Bp[pIJ][pab] += 1
        Bm[pIJ][pab] -= 1
        Sp, Sm = Sigma(Bp), Sigma(Bm)
        rows_by_var.append([(Sp[k] - Sm[k]) / 2 for k in sorted(base)])
    # transpose to constraint rows x variable columns
    ncon = len(rows_by_var[0])
    J = [[rows_by_var[v][c] for v in range(len(keys))] for c in range(ncon)]
    return rank(J), ncon


# ---------------------------------------------------------------- Plebanski field equation
def pair_index(I, J):
    (p, s) = ordered(I, J)
    return PAIRS.index(p), s


def sym6_basis():
    """Basis of symmetric 6x6 matrices on Lambda^2 = tensors X_{IJKL} antisym in IJ, KL, pair-symmetric (21 dims)."""
    basis = []
    for i in range(6):
        for j in range(i, 6):
            m = [[Fr(0)] * 6 for _ in range(6)]
            m[i][j] = Fr(1)
            m[j][i] = Fr(1)
            basis.append(m)
    return basis


def eps_trace(m):
    # eps^{IJKL} X_IJKL summed over all orderings = 4 * sum_{pairs} eps^{p q} X_{pq}
    s = Fr(0)
    for a, (I, J) in enumerate(PAIRS):
        for b, (K, L) in enumerate(PAIRS):
            s += eps_upper(I, J, K, L) * m[a][b]
    return s


def bianchi_ok_space():
    """Riemann space: symmetric 6x6 with vanishing eps-trace (equivalently R_[IJKL]=0): 20 dims."""
    return [m for m in sym6_basis()]


def hodge_matrix():
    """(*X)_{IJ} = 1/2 eps_IJ^{KL} X_KL on Lambda^2 with lowered pair indices: 6x6 matrix S, (*X)_a = sum_b S[a][b] X_b."""
    S = [[Fr(0)] * 6 for _ in range(6)]
    for a, (I, J) in enumerate(PAIRS):
        for b, (K, L) in enumerate(PAIRS):
            S[a][b] = Fr(eps_lower(I, J, K, L) * ETA[K] * ETA[L])
    return S


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def flat(m):
    return [x for row in m for x in row]


def plebanski_allowed_riemann(branch, trace_free_phi):
    """
    Field equation: F_{IJ} = phi_{IJKL} B^{KL}. With T = 0, F_{IJ} = 1/2 R_{IJab} e^a ^ e^b.
    Branch I : B^{KL} = e^K ^ e^L          -> R = 2 phi           (as 6x6 matrices)
    Branch II: B^{KL} = *(e ^ e)^{KL}      -> R = 2 phi . S^T      (S = Hodge matrix)
    phi ranges over symmetric 6x6 (21 dims); trace_free_phi imposes eps-trace(phi) = 0 (20 dims).
    Returns (dimension of allowed Riemann tensors, list of their 6x6 matrices).
    """
    S = hodge_matrix()
    # Riemann space: symmetric 6x6 with eps_trace = 0
    phis = sym6_basis()
    # parametrise phi = sum c_k phis[k]; constraints: (a) trace-free if requested,
    # (b) image R must be symmetric with eps_trace 0 (Riemann symmetries incl. Bianchi).
    images = []
    for ph in phis:
        if branch == "I":
            R = [[2 * x for x in row] for row in ph]
        else:
            R = matmul(ph, [list(r) for r in zip(*S)])
            R = [[2 * x for x in row] for row in R]
        images.append(R)
    nc = len(phis)
    cons = []
    if trace_free_phi:
        cons.append([eps_trace(ph) for ph in phis])
    # symmetry of R
    for a in range(6):
        for b in range(a + 1, 6):
            cons.append([images[k][a][b] - images[k][b][a] for k in range(nc)])
    # Bianchi (eps-trace of R = 0)
    cons.append([eps_trace(images[k]) for k in range(nc)])
    sol = nullspace(cons, nc)
    Rs = []
    for c in sol:
        R = [[sum(c[k] * images[k][a][b] for k in range(nc)) for b in range(6)] for a in range(6)]
        Rs.append(R)
    return rank([flat(R) for R in Rs]) if Rs else 0, Rs


def ricci(Rm):
    """Ricci_{IK} = eta^{JL} R_{IJKL} from 6x6 pair matrix."""
    def R4(I, J, K, L):
        if I == J or K == L:
            return Fr(0)
        a, s1 = pair_index(I, J)
        b, s2 = pair_index(K, L)
        return s1 * s2 * Rm[a][b]
    return [[sum(ETA[J] * R4(I, J, K, J) for J in range(N)) for K in range(N)] for I in range(N)]


def is_einstein(Rm):
    """Ricci proportional to eta? returns (bool, Lambda-like factor)."""
    Ric = ricci(Rm)
    lam = Ric[1][1] / ETA[1]
    ok = all(Ric[i][j] == (lam * ETA[i] if i == j else 0) for i in range(N) for j in range(N))
    return ok, lam


# ---------------------------------------------------------------- run
def main():
    print("=" * 72)
    print("1. Geometric branch B = e^e : D B = T^I^e^J - T^J^e^I")
    M = matrix_of(lambda T: DB_geometric(T, -1))
    r = rank(M)
    print(f"   24 torsion unknowns, {len(M)} equations, rank = {r}")
    print(f"   -> solution space dimension = {24 - r}  (0 means T = 0 is the only solution)")

    print("2. Dual branch B = *(e^e)")
    Md = matrix_of(DB_dual)
    rd = rank(Md)
    print(f"   rank = {rd} -> solution space dimension = {24 - rd}")

    print("3. The conversation's plus-sign expression T^I^e^J + e^I^T^J")
    Mp = matrix_of(DB_plus_conversation)
    rp = rank(Mp)
    print(f"   rank = {rp} (of 24) -> solution space dimension = {24 - rp}")
    vb = vector_piece_basis()
    def apply(Mx, x):
        return [sum(Mx[i][k] * x[k] for k in range(NVAR)) for i in range(len(Mx))]
    vec_ok_plus = all(all(y == 0 for y in apply(Mp, v)) for v in vb)
    vec_ok_correct = all(all(y == 0 for y in apply(M, v)) for v in vb)
    print(f"   pure vector torsion solves plus-sign version: {vec_ok_plus}")
    print(f"   pure vector torsion solves the correct D(e^e)=0: {vec_ok_correct}")
    # the plus-sign expression is symmetric in (I,J): show (0,1) and (1,0) entries agree
    T_test = torsion_from_vector([random.Random(7).randint(-3, 3) for _ in range(NVAR)])
    pc = DB_plus_conversation(T_test)
    symm = all(pc[(I, J)] == pc[(J, I)] for I in range(N) for J in range(N))
    print(f"   plus-sign expression is symmetric in IJ (so it is not D of the antisymmetric B^IJ): {symm}")

    print("4. Irreducible pieces")
    ab = axial_piece_basis()
    trace_rows, anti_rows = projections()
    tensor_basis = nullspace(trace_rows + anti_rows, NVAR)
    print(f"   dims: vector {rank(vb)}, axial {rank(ab)}, tensor {len(tensor_basis)}, total {rank(vb + ab + tensor_basis)}")
    for name, basis in (("vector", vb), ("axial", ab), ("tensor", tensor_basis)):
        img = [apply(M, v) for v in basis]
        print(f"   rank of D(e^e) map on {name} piece = {rank(img)} (= dim -> no solutions in that piece alone)")

    print("5. Simplicity constraint Sigma^{IJKL} = 0")
    print(f"   eps_ABCD eps^ABCD with eta = diag(-1,1,1,1): {EPS_NORM} (the chat's 1/24 assumes +24, i.e. eps^IJKL as a bare symbol)")
    for seed in (1, 2, 3):
        e = random_tetrad(seed)
        Bg = B_geom_from_tetrad(e)
        Bd = B_dual_from(Bg)
        sg = all(v == 0 for v in Sigma(Bg).values())
        sd = all(v == 0 for v in Sigma(Bd).values())
        print(f"   random tetrad #{seed}: Sigma(e^e) = 0: {sg}; Sigma(*(e^e)) = 0: {sd}")
    e = random_tetrad(1)
    Bg = B_geom_from_tetrad(e)
    jr, ncon = simplicity_jacobian_rank(Bg)
    print(f"   Sigma has {ncon} pair-symmetric components; Jacobian rank at B=e^e = {jr}")
    print(f"   -> constraint surface dimension = 36 - {jr} = {36 - jr} (tetrad has 16 components)")
    # a non-simple B violates the constraint
    Bbad = {k: dict(v) for k, v in Bg.items()}
    Bbad[(0, 1)][(2, 3)] += 1
    print(f"   perturbed non-geometric B violates Sigma = 0: {any(v != 0 for v in Sigma(Bbad).values())}")

    print("6. Plebanski field equation with T = 0 (F = Riemann)")
    for branch in ("I", "II"):
        for tf in (True, False):
            d, Rs = plebanski_allowed_riemann(branch, tf)
            einst = [is_einstein(R) for R in Rs]
            ricci_flat = all(ok and lam == 0 for ok, lam in einst)
            all_einstein = all(ok for ok, _ in einst)
            lams = sorted({lam for ok, lam in einst})
            tag = "phi eps-traceless (action as written)" if tf else "phi with free eps-trace"
            print(f"   branch {branch}, {tag}: allowed Riemann tensors span {d} dims; "
                  f"all Einstein: {all_einstein}; all Ricci-flat: {ricci_flat}")
    print("   (Riemann space is 20-dim; Weyl is 10-dim; Weyl + constant curvature is 11-dim)")


if __name__ == "__main__":
    main()
