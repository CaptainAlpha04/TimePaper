"""Shared tools for Phase 9c (why the start was low-entropy).

Content rule: the Phase 6 reversible rule  x_next = F(x_now) - x_prev  (mod q),
imported from analysis/grid/grid_content.py so every phase uses the same dynamics.

Entropy used here (all in nats):
  * coarse entropy S: for each P x P patch, histogram the values of the blocks that
    exist into `bins` bins, take the Shannon entropy H with the Miller-Madow small-sample
    correction, and add n_exist * H.  Translation-invariant, local coarse-graining.
  * maximum entropy S_max = (number of existing blocks) * ln(bins).
  * gap = S_max - S.
  * fine-grained entropy: the log of the number of microstates the universe could be in.
    With a known seed and a deterministic one-to-one rule it is exactly 0 forever
    (proofs/lean/LowEntropyStart.lean, `seed_fine_entropy_zero`).
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "grid"))
from grid_content import F_chaotic, F_linear, step  # noqa: E402

Q = 256
BINS = 8
LNB = np.log(BINS)


def coarse_entropy(x, mask=None, q=Q, P=16, bins=BINS):
    """Total coarse entropy and max entropy over existing blocks (mask True = exists)."""
    if mask is None:
        mask = np.ones(x.shape, bool)
    n0, n1 = x.shape[0] // P, x.shape[1] // P
    xb = (x[:n0 * P, :n1 * P] * bins // q).reshape(n0, P, n1, P).transpose(0, 2, 1, 3).reshape(n0 * n1, P * P)
    mb = mask[:n0 * P, :n1 * P].reshape(n0, P, n1, P).transpose(0, 2, 1, 3).reshape(n0 * n1, P * P)
    n = mb.sum(1)
    S = 0.0
    Hs = np.zeros(n0 * n1)
    for k in range(n0 * n1):
        if n[k] == 0:
            continue
        c = np.bincount(xb[k][mb[k]], minlength=bins)
        p = c[c > 0] / n[k]
        H = -(p * np.log(p)).sum() + (len(p) - 1) / (2 * n[k])   # Miller-Madow
        H = min(H, np.log(bins))
        Hs[k] = H
        S += n[k] * H
    return S, n.sum() * np.log(bins), Hs.reshape(n0, n1), n.reshape(n0, n1)


def insert_lines(prev, now, rng, h, birth="blank", q=Q):
    """Hubble-like growth: on average h * L new rows and h * L new columns per step,
    at random interior positions.  Birth rule decides the content of new blocks."""
    for axis in (0, 1):
        k = rng.poisson(h * now.shape[axis])
        for _ in range(k):
            pos = rng.integers(1, now.shape[axis])
            if birth == "blank":
                newp = 0; newn = 0
            elif birth == "vacuum":                      # uniform nonzero 'vacuum' value
                newp = 7; newn = 7
            elif birth == "random":
                shp = list(now.shape); shp[axis] = 1
                newp = rng.integers(q, size=shp); newn = rng.integers(q, size=shp)
            elif birth == "copy":                        # copy the neighbouring line
                newp = np.take(prev, [pos - 1], axis=axis); newn = np.take(now, [pos - 1], axis=axis)
            prev = np.insert(prev, pos, newp if np.ndim(newp) == 0 else np.squeeze(newp, axis), axis=axis)
            now = np.insert(now, pos, newn if np.ndim(newn) == 0 else np.squeeze(newn, axis), axis=axis)
    return prev, now


def diamond(L, r):
    i, j = np.indices((L, L))
    c = L // 2
    return (np.abs(i - c) + np.abs(j - c)) <= r
