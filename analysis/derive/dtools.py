"""Shared tools for Phase 12 (why would space grow only where ripples fit?).

Same universe as Phase 11 (analysis/squeeze/sqtools.py): D directions, each a ring of L_i
blocks, all starting small; births insert a slice into direction i at rate h * L_i per tick
(born empty); W pairs of opposite poles wound around each direction random-walk in the other
directions and cancel on meeting; a direction with a pole still wound around it gets no births.

New here: the "noise rule", derived in docs/phase12-growth-law.md (route 1), replaces the
postulated "a direction grows only if 2 other directions are as wide as its ripple" rule.

  Real births are local and random (one block at a time; Lorentz invariance makes them
  Poisson). So the births along direction i differ from row to row. Write c_j(k) for the
  Fourier pattern of births along direction j. Linearised general relativity (Phase 7) with
  born-empty births (Phase 10, no energy added) forbids the scalar part of any sub-Hubble
  pattern:
          sum over birth-capable j of  c_j(k) (1 - khat_j^2)  =  0    for every k != 0.
  The pattern along i alone has scalar part c_i(k) (k is across i, so khat_i = 0). It must be
  cancelled by births in other directions j with khat_j^2 < 1. For a pattern varying along one
  direction r only (k parallel to r), every direction except r can cancel. So:
     births in i can be random only if, for every direction r != i that is wider than one
     birth's reach xi, some birth-capable direction other than i and r exists.
  A wound direction cannot take births, so it cannot cancel anything (it can still be the
  direction the pattern varies along). With xi = 1 block and every direction at least 2
  blocks wide, this is simply: an unwound direction grows only while at least 3 directions
  are unwound. Nothing in the rule mentions widths compared with a wavelength.

Gates (int code):
  0 none        Phase 10 baseline (poles only)
  2 phase11     Phase 11 postulate: >= 2 other directions at least c * L_i wide (extent ruler)
  6 noise       the derived noise rule above (xi = reach of one birth, in blocks).
                q = number of extra cancelling directions demanded (real value 1; the control
                uses made-up q = 0, 2, 3).
                soft = 1: instead of all-or-nothing, births are slowed by the share of noise
                patterns that CAN be cancelled (referee alternative: "most noise is fine").
                tol > 0: births pass if the uncancellable share is below tol.
  leak eps: a closed gate still lets eps of the births through.
"""
import numpy as np
from numba import njit


@njit(cache=True)
def noise_weight(L, wound, i, xi, q, soft, tol):
    """Allowed share of births in direction i under the noise rule."""
    D = L.shape[0]
    nU = 0
    for j in range(D):
        if wound[j] == 0:
            nU += 1
    # hard rule: every wide direction r != i needs >= q cancellers other than i and r
    ok = True
    for r in range(D):
        if r == i or L[r] <= xi:
            continue
        others = nU - 1  # unwound directions other than i (i is unwound when we get here)
        if wound[r] == 0:
            others -= 1
        if others < q:
            ok = False
            break
    if soft == 0 and tol <= 0.0:
        return 1.0 if ok else 0.0
    # share of non-zero noise patterns (lattice modes across i, on directions wider than xi)
    # that cannot be cancelled. Only computed for q = 1 (the real rule).
    Nperp = 1.0
    for r in range(D):
        if r != i and L[r] > xi:
            Nperp *= L[r]
    if Nperp <= 1.0:
        return 1.0
    others = nU - 1
    if others >= 2:
        f = 0.0
    elif others == 1:
        j = -1
        for r in range(D):
            if r != i and wound[r] == 0:
                j = r
        f = (L[j] - 1.0) / (Nperp - 1.0) if L[j] > xi else 0.0
    else:
        f = 1.0
    if soft == 1:
        return 1.0 - f
    return 1.0 if f < tol else 0.0


@njit(cache=True)
def ext_room(L, i, lam):
    n = 0
    for j in range(L.shape[0]):
        if j != i and L[j] >= lam:
            n += 1
    return n


@njit(cache=True)
def universe(D, W, h, gate, c, xi, q, soft, tol, eps, L0, Lcap, T, seed, create_q, create_ls):
    """One universe. Returns (final widths, ticks used, poles left, tick the 3rd direction
    passed 30 blocks or -1, number of unwound directions when the first birth happened).
    L0 = 0 means a random start 2..6 blocks; L0 > 0 every direction L0 blocks.
    create_q > 0: pole pairs made at births (breaks born-empty; Phase 11 branch S2)."""
    np.random.seed(seed)
    L = np.full(D, max(L0, 1), dtype=np.int64)
    if L0 <= 0:
        for j in range(D):
            L[j] = np.random.randint(2, 7)
    cap = 2 * W * D + 20000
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
    t3 = -1
    u_first = -1
    wound = np.zeros(D, dtype=np.int64)
    t = 0
    for t in range(T):
        wound[:] = 0
        for p in range(n):
            if alive[p]:
                wound[pdir[p]] += 1
        for i in range(D):
            if L[i] >= Lcap or wound[i] > 0:
                continue
            if gate == 0:
                wgt = 1.0
            elif gate == 2:
                nT = ext_room(L, i, c * L[i])
                wgt = 1.0 if nT * (nT + 1) / 2 - 1 > 0 else 0.0
            else:
                wgt = noise_weight(L, wound, i, xi, q, soft, tol)
            if wgt <= 0.0:
                wgt = eps
            if wgt <= 0.0:
                continue
            k = np.random.poisson(h * L[i] * wgt)
            if k > 0 and u_first < 0:
                nu = 0
                for j in range(D):
                    if wound[j] == 0:
                        nu += 1
                u_first = nu
            for _ in range(k):
                r = np.random.randint(0, L[i] + 1)
                for p in range(n):
                    if alive[p] and pos[p, i] >= r:
                        pos[p, i] += 1
                L[i] += 1
                if create_q > 0.0 and D > 1:
                    ii = np.random.randint(0, D - 1)
                    if ii >= i:
                        ii += 1
                    if np.random.random() < create_q * np.exp(-L[ii] / create_ls) and n + 2 <= cap:
                        for s in (1, -1):
                            pdir[n] = ii
                            psgn[n] = s
                            for j in range(D):
                                pos[n, j] = pos[n - 1, j] if s == -1 else np.random.randint(0, L[j])
                            if s == 1:
                                pos[n, i] = r
                            else:
                                pos[n, i] = (pos[n - 1, i] + 1) % L[i]
                            alive[n] = True
                            n += 1
        nbig = 0
        for i in range(D):
            if L[i] > 30:
                nbig += 1
        if nbig >= 3 and t3 < 0:
            t3 = t
        anyalive = False
        for p in range(n):
            if not alive[p]:
                continue
            anyalive = True
            if D == 1:
                continue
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
    left = 0
    for p in range(n):
        if alive[p]:
            left += 1
    return L, t, left, t3, u_first


def count_large(L, thr=30):
    return int(np.sum(np.asarray(L) > thr))


def hist(b):
    b = np.asarray(b)
    return [float(np.mean(b == k)) for k in range(6)] + [float(np.mean(b >= 6))]


class Tee:
    def __init__(self, path):
        self.f = open(path, "w")

    def __call__(self, *a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        self.f.write(s + "\n")
        self.f.flush()
