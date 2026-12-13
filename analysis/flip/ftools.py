"""Shared tools for Phase 15: each new block is one flip of Ali's two-state pole.

Two parts.

1. Linear algebra of a flip feeding ripples.
   A ripple travelling along a unit vector k in m large directions is a transverse-traceless (TT)
   symmetric tensor; there are (m - 2)(m + 1)/2 independent shapes per wave. A birth that is a
   flip of an n-state pole couples to the field through the flip operators of the pole. The
   functions here build TT projections, count how many independent shapes a set of source
   tensors feeds for one wave, and find the source tensors that a rotation-respecting law allows
   for a pole (a thread along p, a time pole, or a pole with a handedness).

2. The toy universe of Phases 10-14 (copied from analysis/ceiling/ctools.py, cmode 0 and 6) with
   two new birth gates that come from the flip:
     gate 6  "flip budget" (counting route): a birth must feed every ripple shape on the wide
             directions, and a flip can feed at most B shapes, B = (flip channels) x (poles that
             flip). Same as Phase 14's cmode 6, but B is now read off the pole, not chosen.
     gate 8  "handedness" (symmetry route): the pole is a thread along direction d0 whose
             two states are a handedness (left / right turn about the thread). A birth is allowed
             only if, after it, the rotations that keep the thread fixed among the wide directions
             form a circle (so that left and right stay different states): with d0 wide, at most
             2 other wide directions; with d0 not wide, at most 2 wide directions in all.
             Option tension = 1: the thread has energy per length, so a born-empty birth along d0
             is forbidden (Phase 14 winding_blocks).
   Wide = longer than a ruler (par2 blocks; default 1 block, a birth's own reach, Phase 13).

Labels: numerical (toy model) for the universe; the linear algebra is exact up to floating point.
"""
import numpy as np
from numba import njit


# ----------------------------------------------------------------------------------------------
# Part 1: linear algebra
# ----------------------------------------------------------------------------------------------

def n_tt(m):
    return 0 if m < 3 else (m - 2) * (m + 1) // 2


def tt_project(S, k):
    """TT part of a (possibly complex) symmetric tensor S for a wave along unit vector k."""
    m = len(k)
    P = np.eye(m) - np.outer(k, k)
    A = P @ S @ P
    return A - P * np.trace(A) / (m - 1)


def shapes_fed(sources, k, tol=1e-9):
    """Number of independent real TT shapes the sources feed for the wave k.
    Complex sources count their real and imaginary parts separately (a complex coupling is two real
    channels)."""
    vecs = []
    for S in sources:
        T = tt_project(S, k)
        for part in (np.real(T), np.imag(T)):
            if np.linalg.norm(part) > tol:
                vecs.append(part.ravel())
    if not vecs:
        return 0
    s = np.linalg.svd(np.array(vecs), compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0])))


def sym_basis(m):
    """Basis of real symmetric m x m tensors."""
    B = []
    for i in range(m):
        for j in range(i, m):
            E = np.zeros((m, m))
            E[i, j] = E[j, i] = 1.0
            B.append(E)
    return B


def so_generators(m, fixed=()):
    """Generators of rotations of R^m that leave the listed axes fixed."""
    free = [i for i in range(m) if i not in fixed]
    G = []
    for a in range(len(free)):
        for b in range(a + 1, len(free)):
            i, j = free[a], free[b]
            X = np.zeros((m, m))
            X[i, j], X[j, i] = -1.0, 1.0
            G.append(X)
    return G


def invariant_sources(m, fixed=(), charge=None, tol=1e-9):
    """Symmetric tensors S that a rotation-respecting flip law allows.

    The rotations are those that keep the axes in `fixed` (the pole) in place. charge=None:
    S must be unchanged by every such rotation (the flip carries no turn, as for a pole whose two
    states are its two ends). charge=q (only possible when one generator is left, a circle): the
    flip carries q units of turn, so the rotation by angle t multiplies S by exp(i q t).
    Returns a list of complex symmetric tensors spanning the allowed sources."""
    basis = sym_basis(m)
    nb = len(basis)
    G = so_generators(m, fixed)
    rows = []
    for X in G:
        # action L_X S = X S + S X^T on the basis, as an nb x nb matrix
        M = np.zeros((nb, nb), dtype=complex)
        Bmat = np.array([b.ravel() for b in basis]).T  # (m*m, nb)
        for a, Sb in enumerate(basis):
            LS = X @ Sb + Sb @ X.T
            M[:, a] = np.linalg.lstsq(Bmat, LS.ravel(), rcond=None)[0]
        if charge is None:
            rows.append(M)
        else:
            rows.append(M - 1j * charge * np.eye(nb))
    if not rows:
        return [b.astype(complex) for b in basis]
    A = np.vstack(rows)
    u, s, vh = np.linalg.svd(A)
    null = vh[np.sum(s > tol):].conj()
    out = []
    for v in null:
        S = sum(c * b for c, b in zip(v, basis))
        out.append(S)
    return out


def random_unit(m, rng):
    v = rng.normal(size=m)
    return v / np.linalg.norm(v)


# ----------------------------------------------------------------------------------------------
# Part 2: toy universe (Phases 10-14) with flip gates
# ----------------------------------------------------------------------------------------------

@njit(cache=True)
def modes(n):
    if n < 3:
        return 0.0
    return (n - 2) * (n + 1) / 2.0


@njit(cache=True)
def floor_weight(L, wound, xi):
    """Phase 13 ripple rule (gate 7 of etools, exact version)."""
    D = L.shape[0]
    m = 0
    wideU = 0
    wideW = 0
    for j in range(D):
        if wound[j] == 0:
            m += 1
            if L[j] > xi:
                wideU += 1
        elif L[j] > xi:
            wideW += 1
    if wideU == 0 and wideW == 0:
        return 1.0
    need = 3 if wideU > 0 else 2
    return 1.0 if m >= need else 0.0


@njit(cache=True)
def gate_ok(L, i, gate, B, par2, d0, tension):
    """1 if one birth along direction i is allowed by the flip gate, else 0."""
    if gate == 0:
        return 1
    D = L.shape[0]
    nw = 0
    d0wide = False
    for j in range(D):
        Lj = L[j] + 1 if j == i else L[j]
        if Lj > par2:
            nw += 1
            if j == d0:
                d0wide = True
    if gate == 6:
        return 0 if modes(nw) > B else 1
    if gate == 8:
        if tension == 1 and i == d0:
            return 0
        if d0wide:
            return 0 if nw - 1 > 2 else 1
        return 0 if nw > 2 else 1
    return 1


@njit(cache=True)
def universe(D, W, h, gate, B, par2, d0, tension, xi, L0, Lcap, T, seed, thr):
    """One toy universe. gate 0: none; 6: flip budget B; 8: handedness about thread d0.
    W: Phase 10 wound pole pairs per direction (0 = none). Returns final sizes, steps, and the
    step when 3 directions first passed thr."""
    np.random.seed(seed)
    L = np.full(D, max(L0, 1), dtype=np.int64)
    if L0 <= 0:
        for j in range(D):
            L[j] = np.random.randint(2, 7)
    cap = 2 * W * D + 4
    pdir = np.zeros(cap, dtype=np.int64)
    psgn = np.zeros(cap, dtype=np.int64)
    pos = np.zeros((cap, D), dtype=np.int64)
    alive = np.zeros(cap, dtype=np.bool_)
    n = 0
    for i in range(D):
        for s in (1, -1):
            for w in range(W):
                pdir[n] = i
                psgn[n] = s
                for j in range(D):
                    pos[n, j] = np.random.randint(0, L[j])
                alive[n] = True
                n += 1
    wound = np.zeros(D, dtype=np.int64)
    t3 = -1
    t = 0
    for t in range(T):
        wound[:] = 0
        for p in range(n):
            if alive[p]:
                wound[pdir[p]] += 1
        fw = floor_weight(L, wound, xi)
        for i in range(D):
            if L[i] >= Lcap or wound[i] > 0:
                continue
            wgt = fw
            if wgt <= 0.0:
                continue
            if gate_ok(L, i, gate, B, par2, d0, tension) == 0:
                continue
            k = np.random.poisson(h * L[i] * wgt)
            for _ in range(k):
                # each birth is checked on its own (a burst cannot slip past the gate)
                if gate_ok(L, i, gate, B, par2, d0, tension) == 0:
                    break
                r = np.random.randint(0, L[i] + 1)
                for p in range(n):
                    if alive[p] and pos[p, i] >= r:
                        pos[p, i] += 1
                L[i] += 1
        nb = 0
        for i in range(D):
            if L[i] > thr:
                nb += 1
        if nb >= 3 and t3 < 0:
            t3 = t
        anyalive = False
        for p in range(n):
            if not alive[p]:
                continue
            anyalive = True
            ax = np.random.randint(0, D - 1)
            if ax >= pdir[p]:
                ax += 1
            st = 1 if np.random.random() < 0.5 else -1
            pos[p, ax] = (pos[p, ax] + st) % L[ax]
        if anyalive:
            for p in range(n):
                if not alive[p] or psgn[p] != 1:
                    continue
                for qq in range(n):
                    if not alive[qq] or psgn[qq] != -1 or pdir[qq] != pdir[p]:
                        continue
                    same = True
                    for j in range(D):
                        if j != pdir[p] and pos[p, j] != pos[qq, j]:
                            same = False
                            break
                    if same:
                        alive[p] = False
                        alive[qq] = False
                        break
        done = True
        for i in range(D):
            if L[i] < Lcap:
                done = False
        if done:
            break
    return L, t, t3


def count_large(L, thr=30):
    return int(np.sum(np.asarray(L) > thr))


class Tee:
    def __init__(self, path):
        self.f = open(path, "w")

    def __call__(self, *a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        self.f.write(s + "\n")
        self.f.flush()
