"""Shared tools for Phase 10 (how is a new block born?).

Content with a conserved, positive energy: a lattice gas of particles, one bit per block
(occupied or empty). One step = cut the grid into 2 x 2 squares (the cut shifts by one block
every other step, Margolus 1984) and turn the contents of each square a quarter turn,
clockwise or anticlockwise as set by a fixed table of (square position, step). This is the
TM-gas diffusion rule (Toffoli and Margolus 1987): deterministic, one-to-one, and it conserves
the number of particles exactly, so particle number plays the role of a conserved positive
energy (each particle = 1 unit). On large scales particles diffuse, so density lumps smooth out.

Coarse entropy: cut the grid into P x P patches; a patch with n particles in P^2 blocks has
ln C(P^2, n) microstates. S = sum over patches. S_max = the same sum with the particles spread
as evenly as possible. The gap S_max - S is the room for the arrow; dS/dt between births is the
arrow itself.
"""
import numpy as np
from math import lgamma



def lnC(n, k):
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)


_lnC_cache = {}


def lnC_vec(nmax, ks):
    key = nmax
    if key not in _lnC_cache:
        _lnC_cache[key] = np.array([lnC(nmax, k) for k in range(nmax + 1)])
    return _lnC_cache[key][ks]


_TABLE = np.random.default_rng(12345).integers(2, size=(101, 103, 107)).astype(bool)


def step(g, t):
    """g: bool array (L0, L1). One TM-gas step at time t. Deterministic, one-to-one, conserves count."""
    off = t % 2
    h = np.roll(g, (-off, -off), axis=(0, 1))
    L0, L1 = h.shape[0] // 2 * 2, h.shape[1] // 2 * 2
    a = h[0:L0:2, 0:L1:2]; b = h[0:L0:2, 1:L1:2]; c = h[1:L0:2, 1:L1:2]; d = h[1:L0:2, 0:L1:2]
    I = np.arange(L0 // 2)[:, None] % 101; J = np.arange(L1 // 2)[None, :] % 103
    cw = _TABLE[I, J, t % 107]
    # clockwise: a->b->c->d->a ; anticlockwise: a->d->c->b->a
    na = np.where(cw, d, b); nb = np.where(cw, a, c); nc = np.where(cw, b, d); nd = np.where(cw, c, a)
    h = h.copy()
    h[0:L0:2, 0:L1:2] = na; h[0:L0:2, 1:L1:2] = nb; h[1:L0:2, 1:L1:2] = nc; h[1:L0:2, 0:L1:2] = nd
    return np.roll(h, (off, off), axis=(0, 1))


def coarse(g, P=8):
    """Coarse entropy S and S_max (same patches, same particle number spread evenly)."""
    # patches cover the whole grid; the last row/column of patches may be smaller
    e0 = list(range(0, g.shape[0], P)) + [g.shape[0]]
    e1 = list(range(0, g.shape[1], P)) + [g.shape[1]]
    cs = np.cumsum(np.cumsum(np.pad(g.astype(np.int64), ((1, 0), (1, 0))), 0), 1)
    A, B = np.array(e0), np.array(e1)
    n = (cs[A[1:]][:, B[1:]] - cs[A[:-1]][:, B[1:]] - cs[A[1:]][:, B[:-1]] + cs[A[:-1]][:, B[:-1]]).ravel()
    cap = (np.diff(A)[:, None] * np.diff(B)[None, :]).ravel()
    Sv = sum(lnC_vec(c, n[cap == c]).sum() for c in np.unique(cap))
    # S_max: spread the same particles over the same patches as evenly as possible (density-matched)
    tot = int(n.sum())
    ideal = cap * tot / cap.sum()
    base = np.floor(ideal).astype(np.int64); rem = tot - base.sum()
    order = np.argsort(-(ideal - base)); base[order[:rem]] += 1
    Smax = sum(lnC_vec(c, base[cap == c]).sum() for c in np.unique(cap))
    return Sv, Smax, tot


