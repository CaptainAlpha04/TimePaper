"""
01  How many ripple shapes can one flip feed?  (Phase 15, part A)

A1  [exact] An n-state pole has n(n - 1) real flip channels (the off-diagonal Hermitian
    operators; for two states, sigma_x and sigma_y). A flip that couples linearly to the ripple
    field (one ripple quantum per flip) feeds at most that many independent shapes per wave.
    Checked with random couplings in m = 3..6 large directions.
A2  [exact] Which sources a rotation-respecting law allows, for each reading of the pole:
      * a thread whose two states are its two ends (no turn): only the thread's own direction and
        the identity are available, so the flip feeds 1 shape per wave, in every m;
      * a thread whose two states are a handedness (the flip carries q units of turn about the
        thread): possible only when the rotations around the thread are a circle (m = 3);
        q = 1 or 2 feeds 2 shapes per wave, the full ripple space of 3D;
      * a time pole (fixed by every space rotation): only the identity, no ripple at all;
      * a thread lying along a small direction: the large directions all turn freely around it,
        the same as a time pole for the ripples.
A3  [exact] For a wave along the thread, the charge-2 flip feeds exactly the helicity-2 ripple
    (rotation about the wave by angle t multiplies it by exp(2 i t)): one flip, two units of
    turn handed from the thread to the ripple.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ftools import Tee, n_tt, tt_project, shapes_fed, invariant_sources, random_unit

rng = np.random.default_rng(15)
out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "01_flip_channels_output.txt"))


def offdiag_hermitian_dim(n):
    basis = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), dtype=complex); E[i, j] = E[j, i] = 1; basis.append(E)
            F = np.zeros((n, n), dtype=complex); F[i, j] = -1j; F[j, i] = 1j; basis.append(F)
    if not basis:
        return 0
    M = np.array([np.concatenate([b.real.ravel(), b.imag.ravel()]) for b in basis])
    return int(np.linalg.matrix_rank(M))


out("A1. Flip channels of an n-state pole and shapes fed per wave  [exact]")
for n in (2, 3, 4, 5):
    out(f"    n = {n}: real flip channels = {offdiag_hermitian_dim(n)}  (n(n-1) = {n*(n-1)})")
out("    Shapes fed per wave by random linear couplings (median over 200 waves; ripple shapes per wave in brackets):")
out("        m | n=2 (2 ch) | n=3 (6 ch) | n=4 (12 ch)")
for m in (3, 4, 5, 6):
    row = []
    for n in (2, 3, 4):
        ch = n * (n - 1)
        src = [rng.normal(size=(m, m)) for _ in range(ch)]
        src = [S + S.T for S in src]
        fed = [shapes_fed(src, random_unit(m, rng)) for _ in range(200)]
        row.append(f"{int(np.median(fed)):>3d} [{n_tt(m)}]")
    out(f"        {m} | " + " | ".join(f"{r:>10s}" for r in row))
out("    A flip feeds min(channels, ripple shapes). Two states: at most 2 per wave, in any m.")

out("\nA2. Sources a rotation-respecting flip law allows, per reading of the pole  [exact]")
out("    reading                         |   m=2 |   m=3 |   m=4 |   m=5 |   m=6   (shapes fed per wave, generic wave)")
readings = [
    ("thread, two ends (no turn)", lambda m: invariant_sources(m, fixed=(0,))),
    ("thread, handedness q=1", lambda m: invariant_sources(m, fixed=(0,), charge=1)),
    ("thread, handedness q=2", lambda m: invariant_sources(m, fixed=(0,), charge=2)),
    ("thread, handedness q=3", lambda m: invariant_sources(m, fixed=(0,), charge=3)),
    ("time pole (all rotations)", lambda m: invariant_sources(m, fixed=())),
]
for name, f in readings:
    cells = []
    for m in (2, 3, 4, 5, 6):
        src = f(m)
        if not src:
            cells.append("none")
            continue
        fed = max(shapes_fed(src, random_unit(m, rng)) for _ in range(50))
        cells.append(str(fed))
    out(f"    {name:32s}| " + " | ".join(f"{c:>5s}" for c in cells))
out("    'none' = no source tensor exists: a flip carrying q units of turn needs the rotations around")
out("    the thread to be a circle, which happens only for m = 3 (m = 2 has no ripples at all).")
out("    A thread lying along a SMALL direction: all large directions turn around it, so it is the")
out("    'time pole' row for the ripples: 0 shapes.")

out("\nA3. Charge-2 flip along the thread hands two units of turn to the ripple  [exact]")
src = invariant_sources(3, fixed=(0,), charge=2)
c = src[0]
k = np.array([1.0, 0.0, 0.0])
T = tt_project(c, k)
for t in (0.3, 1.1, 2.0):
    R = np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])
    TR = R @ T @ R.T
    ratio = np.vdot(T, TR) / np.vdot(T, T)
    out(f"    rotate by t = {t}: ripple multiplied by {ratio:.6f}  vs exp(-2it) = {np.exp(-2j*t):.6f}, exp(2it) = {np.exp(2j*t):.6f}")
out(f"    shapes fed for the wave along the thread: {shapes_fed([c], k)} of {n_tt(3)} (both polarisations)")
out("    The phase rotates at twice the angle: the ripple carries helicity 2, the flip's turn.")
