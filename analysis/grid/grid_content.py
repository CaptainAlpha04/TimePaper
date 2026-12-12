"""Shared content rule for the grid scripts.

Each block holds an integer value. Ali's rewind idea ("multiply by a negative and
add") is literally a second-order reversible rule:
        x_next = F(x_now) - x_prev     (mod q)
which can be run backward exactly: x_prev = F(x_now) - x_next.
F is local (a block and its 4 neighbours) and F(all zeros) = 0, so a zero region
stays zero until activity reaches it: blocks come alive through neighbours, at one
block per tick (the grid's light speed).
"""
import numpy as np

def F_chaotic(x, q):
    s = np.roll(x, 1, 0) + np.roll(x, -1, 0) + np.roll(x, 1, 1) + np.roll(x, -1, 1)
    return (s + x * x + 3 * x) % q          # nonlinear, mixing

def F_linear(x, q):
    s = np.roll(x, 1, 0) + np.roll(x, -1, 0) + np.roll(x, 1, 1) + np.roll(x, -1, 1)
    return s % q                              # linear: waves only, no chaos

def step(prev, now, q, F=F_chaotic):
    return now, (F(now, q) - prev) % q

def patch_entropy(x, q, P=16, bins=16):
    """Coarse-grained entropy (nats) of each P x P patch: histogram of values in `bins` bins."""
    n0, n1 = x.shape[0] // P, x.shape[1] // P
    b = (x[:n0*P, :n1*P] * bins // q).reshape(n0, P, n1, P).transpose(0, 2, 1, 3).reshape(n0, n1, P*P)
    S = np.zeros((n0, n1))
    for k in range(bins):
        p = (b == k).mean(axis=2)
        with np.errstate(divide="ignore", invalid="ignore"):
            S -= np.where(p > 0, p * np.log(p), 0.0)
    return S
