"""Shared tools for Phase 13 (must the cancellation be exact?).

Same toy universe as Phases 11 and 12 (analysis/derive/dtools.py, copied below with two new
growth gates). New gates:

  7  "ripple rule" (full constraint, births may stretch in any orientation inside the unwound
     directions). Phase 13 part B: below the Hubble scale the birth pattern must satisfy all
     n + 1 linearised constraints (energy AND momentum), so it must be a ripple (transverse,
     traceless) plus a relabelling of time. Counting ripples on the m unwound directions:
       a wave that varies along some unwound wide direction has (m - 2)(m + 1)/2 ripple shapes,
       a wave that varies only along wound directions has m(m + 1)/2 - 1.
     A birth pattern excites every wave that varies along directions wider than one birth's
     reach xi. So: if some unwound direction is wide, growth needs m >= 3; else if some wound
     direction is wide, growth needs m >= 2; if no direction is wide there is nothing to cancel.
     soft = 1: births slowed by the share of excited waves that have ripple room (referee
     alternative; the exact rule is all or nothing).
  8  "axis-only full constraint": the same constraints, but births only stretch along the grid
     axes (diagonal strain), as in Phase 12. Closed form derived in docs/phase13: a wide
     direction grows only if every wide direction is unwound AND some unwound direction is
     narrow; a narrow one grows if (every wide direction is unwound and there are >= 2 of them)
     or another narrow direction is unwound.
"""
import numpy as np
from numba import njit
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "derive"))
from dtools import noise_weight, ext_room, count_large, hist, Tee  # noqa: F401


@njit(cache=True)
def tt_weight(L, wound, i, xi, soft):
    D = L.shape[0]
    m = 0
    wideU = 0
    wideW = 0
    nmodes = 1.0
    nmodes_woundonly = 1.0
    for j in range(D):
        if wound[j] == 0:
            m += 1
            if L[j] > xi:
                wideU += 1
                nmodes *= L[j]
        else:
            if L[j] > xi:
                wideW += 1
                nmodes *= L[j]
                nmodes_woundonly *= L[j]
    if wideU == 0 and wideW == 0:
        return 1.0
    if wideU > 0:
        need = 3
    else:
        need = 2
    if m >= need:
        return 1.0
    if soft == 0:
        return 0.0
    # soft: share of excited (non-zero) waves that still have ripple room
    if wideU > 0 and m == 2:
        # only waves varying along wound directions alone have room (m(m+1)/2 - 1 = 2 > 0)
        if nmodes <= 1.0:
            return 1.0
        return (nmodes_woundonly - 1.0) / (nmodes - 1.0)
    return 0.0


@njit(cache=True)
def axis_full_weight(L, wound, i, xi):
    D = L.shape[0]
    nW = 0
    W_in_U = True
    narrowU = 0
    for j in range(D):
        if L[j] > xi:
            nW += 1
            if wound[j] != 0:
                W_in_U = False
        elif wound[j] == 0:
            narrowU += 1
    if nW == 0:
        return 1.0
    if L[i] > xi:
        if nW == 1:
            return 1.0
        return 1.0 if (W_in_U and narrowU >= 1) else 0.0
    # i narrow (i itself counted in narrowU)
    if W_in_U and nW >= 2:
        return 1.0
    return 1.0 if narrowU >= 2 else 0.0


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
            elif gate == 6:
                wgt = noise_weight(L, wound, i, xi, q, soft, tol)
            elif gate == 7:
                wgt = tt_weight(L, wound, i, xi, soft)
            else:
                wgt = axis_full_weight(L, wound, i, xi)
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


