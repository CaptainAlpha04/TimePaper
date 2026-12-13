"""Shared tools for Phase 11 (the two-sided squeeze on the number of space directions).

The universe is Phase 10's pole race: D directions, each a ring of L_i blocks (a torus), all
starting small. Births insert a new slice into direction i at a random place, at rate h * L_i
per tick (every block can spawn, so growth is exponential, like expansion). Newborn slices
carry nothing (Phase 10: born empty from energy conservation).

Upper side (Ali's poles as wound threads, Brandenberger-Vafa type, from Phases 9a and 10):
each direction starts with W pairs of opposite poles wound around it. A pole wound around
direction i is a point in the other D - 1 directions and takes one random step per tick.
A + and a - of the same direction cancel when they land on the same point. A direction with
a pole still wound around it gets no births ("block").

Lower side (Ali's idea: time's tensor needs room to ripple). A gravitational wave running
along direction i has its polarisation in the directions across it. A symmetric, traceless
tensor in n_T across-directions has n_T (n_T + 1) / 2 - 1 independent components, which is
0 for n_T = 1 and 2 for n_T = 2 (exact; summed over the n space directions this is the
standard count (n + 1)(n - 2) / 2 of graviton polarisations, zero in 1 and 2 directions).
A compact direction counts as "room" only if it is at least as wide as the wave: a wave
longer than a direction cannot carry a tensor component along it (in Kaluza-Klein language
that component becomes a scalar or vector, not a ripple).

The room is MEASURED from the grid, never read off a declared dimension label:
  M1 "extent": count the other directions at least lambda = c * L_i wide.
  M3 "spectral": the spectral dimension of the across-space, read from how fast a random
      walk forgets where it started, at the time a walk needs to cover lambda. Each ring adds
      delta(L_j / lambda), a smooth number between 0 (much narrower than lambda) and 1 (much
      wider), so the room is a real number, not a count. Uses the continuum heat kernel on a
      ring (model choice: lattice corrections ignored at wavelengths of a few blocks).
  M2 "ball": the lattice ball-growth dimension of the across-space between radius R and 2R
      with R = lambda / 4, on the real lattice. Included to show what a strict lattice ruler
      does to a universe a few blocks wide.

Gates (how the ripple test acts on births):
  0 none                  Phase 10 baseline (poles only).
  1 location, hard        births anywhere only if the whole space at scale c * Lmax has
                          (d + 1)(d - 2)/2 > 0 ripple modes, i.e. measured d > 2.
  2 transverse, hard      births in direction i only if the across-room at scale c * L_i has
                          n_T (n_T + 1)/2 - 1 > 0 tensor components.
  3 transverse, soft      births in i slowed by w = clip(components / 2, 0, 1).
  4 transverse, leaky     like 2 but a closed gate still lets eps = 0.05 of the births through.
  5 control               births in i only if the across-room is at least eps (eps = 1, 2, 3, 4):
                          a made-up threshold, to see which side sets the final number.
"""
import numpy as np
from numba import njit

# ---- spectral contribution of one ring, delta(x), x = width / wavelength ------------------

def _delta_cont(u):
    k = np.arange(-60, 61)
    e = np.exp(-(k * u) ** 2)
    return 2.0 * np.sum((k * u) ** 2 * e) / np.sum(e)

# choose the walk time so that a ring exactly one wavelength wide contributes 1/2
_us = np.linspace(0.05, 8.0, 4000)
_ds = np.array([_delta_cont(u) for u in _us])
U_HALF = float(_us[np.argmin(np.abs(_ds - 0.5))])
XGRID = np.exp(np.linspace(np.log(1e-3), np.log(1e4), 4001))
DGRID = np.array([_delta_cont(U_HALF / x) for x in XGRID])


@njit(cache=True)
def delta_of(x):
    """Spectral contribution of a ring of width x wavelengths (0 for x -> 0, 1 for x -> inf)."""
    if x <= 1e-3:
        return 0.0
    if x >= 1e4:
        return 1.0
    lx = np.log(x)
    f = (lx - np.log(1e-3)) / (np.log(1e4) - np.log(1e-3)) * 4000.0
    i = int(f)
    if i >= 4000:
        return DG[4000]
    w = f - i
    return DG[i] * (1 - w) + DG[i + 1] * w

DG = DGRID  # numba reads this global at compile time


@njit(cache=True)
def ball_count(Ls, skip, R):
    """Number of lattice points within L1 distance R of a point on the product of rings Ls,
    leaving out direction `skip`. Exact convolution of the ring distance profiles."""
    prof = np.zeros(R + 1)
    prof[0] = 1.0
    for j in range(Ls.shape[0]):
        if j == skip:
            continue
        L = Ls[j]
        ring = np.zeros(R + 1)
        for d in range(min(R, L // 2) + 1):
            if d == 0:
                ring[d] = 1.0
            elif L % 2 == 0 and d == L // 2:
                ring[d] = 1.0
            else:
                ring[d] = 2.0
        new = np.zeros(R + 1)
        for a in range(R + 1):
            if prof[a] == 0:
                continue
            for b in range(R + 1 - a):
                new[a + b] += prof[a] * ring[b]
        prof = new
    return prof.sum()


@njit(cache=True)
def room(Ls, i, lam, measure):
    """Measured number of across-directions available to a wave of length lam along i
    (i = -1: all directions, for the location gate)."""
    D = Ls.shape[0]
    if measure == 1:
        n = 0.0
        for j in range(D):
            if j != i and Ls[j] >= lam:
                n += 1.0
        return n
    elif measure == 3:
        s = 0.0
        for j in range(D):
            if j != i:
                s += delta_of(Ls[j] / lam)
        return s
    else:  # ball growth between R and 2R, R = lam / 4 (at least 1)
        R = int(max(1.0, lam / 4.0))
        a = ball_count(Ls, i, R)
        b = ball_count(Ls, i, 2 * R)
        return np.log(b / a) / np.log(2.0)


@njit(cache=True)
def tt_components(nT):
    return nT * (nT + 1.0) / 2.0 - 1.0


@njit(cache=True)
def ripple_modes(n):
    return (n + 1.0) * (n - 2.0) / 2.0


@njit(cache=True)
def birth_weight(Ls, i, gate, measure, c, eps):
    if gate == 0:
        return 1.0
    if gate == 1:
        Lmax = 0
        for j in range(Ls.shape[0]):
            if Ls[j] > Lmax:
                Lmax = Ls[j]
        n = room(Ls, -1, c * Lmax, measure)
        return 1.0 if ripple_modes(n) > 0 else 0.0
    nT = room(Ls, i, c * Ls[i], measure)
    m = tt_components(nT)
    if gate == 2:
        return 1.0 if m > 0 else 0.0
    if gate == 3:
        return min(1.0, max(0.0, m / 2.0))
    if gate == 5:  # control: demand at least eps across-directions instead of the tensor count
        return 1.0 if nT >= eps else 0.0
    return 1.0 if m > 0 else eps  # gate 4


@njit(cache=True)
def universe(D, W, h, gate, measure, c, eps, L0, Lcap, T, seed, create_q, create_ls, Lbatch=10**12):
    """One universe. Returns (final widths, ticks used, poles left, tick when the 3rd
    direction passed 30 blocks or -1, tick when the 4th did or -1).
    create_q > 0 switches on pole-pair creation at births (breaks empty birth; branch S2):
    a birth in direction j makes a +/- pair wound around a random other direction i with
    chance create_q * exp(-L_i / create_ls), one block apart along j.
    Lbatch: above this width, births in a tick are applied as one batch (k slices at random
    places; each pole moves up by a binomial share), so universes can keep expanding to
    millions of blocks at fixed cost. Same statistics as one-by-one insertion."""
    np.random.seed(seed)
    L = np.full(D, L0, dtype=np.int64)
    if L0 < 0:  # uneven start: every direction 2 to 6 blocks wide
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
    t4 = -1
    wound = np.zeros(D, dtype=np.int64)
    t = 0
    for t in range(T):
        wound[:] = 0
        for p in range(n):
            if alive[p]:
                wound[pdir[p]] += 1
        # births
        grew = False
        for i in range(D):
            if L[i] >= Lcap or wound[i] > 0:
                continue
            wgt = birth_weight(L, i, gate, measure, c, eps)
            if wgt <= 0.0:
                continue
            k = np.random.poisson(h * L[i] * wgt)
            if k > 0 and L[i] >= Lbatch:
                if L[i] + k > Lcap:
                    k = Lcap - L[i]
                for p in range(n):
                    if alive[p]:
                        pos[p, i] += np.random.binomial(k, (pos[p, i] + 0.5) / L[i])
                L[i] += k
                grew = True
                k = 0
            for _ in range(k):
                r = np.random.randint(0, L[i] + 1)
                for p in range(n):
                    if alive[p] and pos[p, i] >= r:
                        pos[p, i] += 1
                L[i] += 1
                grew = True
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
        if nbig >= 4 and t4 < 0:
            t4 = t
        # walks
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
        # annihilation
        if anyalive:
            for p in range(n):
                if not alive[p] or psgn[p] != 1:
                    continue
                for q in range(n):
                    if not alive[q] or psgn[q] != -1 or pdir[q] != pdir[p]:
                        continue
                    same = True
                    for j in range(D):
                        if j != pdir[p] and pos[p, j] != pos[q, j]:
                            same = False
                            break
                    if same:
                        alive[p] = False
                        alive[q] = False
                        break
        # stop when every direction is at the cap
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
    return L, t, left, t3, t4


def count_large(L, thr=30):
    return int(np.sum(np.asarray(L) > thr))


class Tee:
    """Print to screen and to the output file next to the script."""
    def __init__(self, path):
        self.f = open(path, "w")

    def __call__(self, *a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        self.f.write(s + "\n")
        self.f.flush()
