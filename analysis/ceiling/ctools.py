"""Shared tools for Phase 14 (what stops a 4th space direction besides the poles?).

Same toy universe as Phases 10-13 (analysis/exact/etools.py): D small directions, each L0 blocks
around, W pole pairs wound around each direction (Phase 10), births along unwound directions at
h per block per tick, the Phase 13 floor (gate 7, "ripple rule": births need >= 3 unwound
directions while any direction is wider than a birth's reach). New here: a CEILING factor that
multiplies the birth rate, built from things the model already has, so we can see whether any of
them stops a 4th direction when the poles are weak or absent.

  cmode 0  none (Phase 13 as is)
  cmode 1  "shared budget": the energy that powers growth is fixed (Phase 10's leak / Lambda),
           so by the Friedmann constraint sum_{i<j} H_i H_j = const the rate per growing
           direction falls as sqrt(6 / (g (g - 1))) with g growing directions (g = 3 gives 1).
  cmode 2  "ripple-mode budget": a birth must feed every ripple shape the open directions allow,
           (m - 2)(m + 1)/2 of them, from a budget of par ripple shapes; above the budget the
           birth is blocked (hard). par is an added constant: this arm tests how much it must
           be tuned.
  cmode 3  "small-direction cost" (Casimir-like): a birth along a direction L blocks around
           changes the zero-point energy of the ripple modes wrapped on it by about
           N_pol / L^2 in block units; with born-empty births that has to be paid from a
           fluctuation, weight exp(-par * modes(D) / L_i^2).
  cmode 4  "collapse feedback" (Phase 9a): once 4 or more directions are large (wider than the
           structure scale, 30 blocks), a share par of clocks stops (horizons), so births slow
           by (1 - par) everywhere. Phase 9a measured par ~ 0.85 in 4D clusters.
  cmode 6  "ripple budget with a ruler": like 2, but the ripple shapes are counted on directions
           wider than a ruler par2 blocks (Phase 11 style), so it can tell large from small.
  cmode 5  "isotropising GR": released directions are pulled toward the mean expansion rate
           (Phase 14 part A, cosmic no-hair): weight 1 + par for directions smaller than the
           median (the opposite of a ceiling; control).

Labels: numerical (toy model). The factors are exact consequences of their stated inputs
except where a docstring says otherwise.
"""
import numpy as np
from numba import njit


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
def universe(D, W, h, floor, cmode, par, par2, xi, L0, Lcap, T, seed, thr):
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
        fw = floor_weight(L, wound, xi) if floor == 1 else 1.0
        # growing set for cmode 1
        g = 0
        nbig = 0
        for j in range(D):
            if wound[j] == 0 and L[j] < Lcap:
                g += 1
            if L[j] > thr:
                nbig += 1
        med = np.median(L.astype(np.float64))
        nU = 0
        for j in range(D):
            if wound[j] == 0:
                nU += 1
        for i in range(D):
            if L[i] >= Lcap or wound[i] > 0:
                continue
            wgt = fw
            if wgt <= 0.0:
                continue
            if cmode == 1:
                if g >= 3:
                    wgt *= np.sqrt(6.0 / (g * (g - 1.0)))
            elif cmode == 2:
                if modes(nU) > par:
                    wgt = 0.0
            elif cmode == 3:
                wgt *= np.exp(-par * modes(D) / (L[i] * L[i]))
            elif cmode == 4:
                if nbig >= 4:
                    wgt *= (1.0 - par)
            elif cmode == 5:
                if L[i] < med:
                    wgt *= (1.0 + par)
            elif cmode == 6:
                # ripple budget counted on directions wider than a ruler par2 (i counted if it
                # would be wider after the birth): blocked if modes > par
                nw = 0
                for j in range(D):
                    if j == i:
                        if L[j] + 1 > par2:
                            nw += 1
                    elif L[j] > par2:
                        nw += 1
                if modes(nw) > par:
                    wgt = 0.0
            if wgt <= 0.0:
                continue
            k = np.random.poisson(h * L[i] * wgt)
            for _ in range(k):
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
    return L, t, t3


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
