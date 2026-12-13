"""
01  Is each pole shape still different from its mirror image when it sits in m big directions?
    (Phase 16, part A)

Every shape is a concrete point set built in its own frame (stools.py), with no reference to how
many directions the space has. It is placed in the first coordinates of R^m and a numerical search
over all rotations of R^m (ICP from 1000 Haar-random starts, Kabsch steps) looks for one that turns
it into its mirror image. "distinct" = no rotation found (smallest chamfer distance > 1e-6);
"same" = a rotation found (distance at rounding level).

A1 [numerical] the named pole shapes, m = (their own span) to 7.
A2 [numerical] generic bodies (random smooth curves, no symmetry) spanning k = 1..6 directions,
   3 seeds each, m = k to 7. This is the sensitivity check: does the answer track the body's own
   span k?
A3 [numerical] a 2-direction check that the search is not blind: in each case where it says
   "distinct", the improper search (reflections allowed) must find the mirror (sanity).
"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stools import SHAPES, generic_body, mirror, best_rotation_distance, Tee

out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "01_mirror_orbit_output.txt"))
TOL = 1e-6
MMAX = 7


def cell(P, m):
    k = P.shape[1]
    X = np.zeros((len(P), m)); X[:, :k] = P
    Y = np.zeros((len(P), m)); Y[:, :k] = mirror(P)
    v = best_rotation_distance(X, Y)
    vi = best_rotation_distance(X, Y, improper=True)
    return v, vi


out("A1. Named pole shapes: can a rotation of m big directions turn the shape into its mirror?")
out("    D = distinct (no rotation found), s = same (rotation found); smallest distance in brackets")
out(f"{'shape':16s} span  " + "  ".join(f"m={m:<10d}" for m in range(1, MMAX + 1)))
sanity = []
for name, f in SHAPES.items():
    P = f()
    k = P.shape[1]
    cells = []
    for m in range(1, MMAX + 1):
        if m < k:
            cells.append(f"{'-':12s}")
            continue
        v, vi = cell(P, m)
        cells.append(f"{'D' if v > TOL else 's'}({v:.0e})".ljust(12))
        sanity.append(vi < TOL)
    out(f"{name:16s} {k:4d}  " + " ".join(cells))
out()
out("A2. Generic bodies spanning k directions (3 seeds each): first m at which the mirror is reached")
out(f"{'k':>3s}  distinct for m =        mirror reached from m =")
for k in range(1, 7):
    for seed in range(3):
        P = generic_body(k, seed=seed)
        dist_ms, same_ms = [], []
        for m in range(k, MMAX + 1):
            v, vi = cell(P, m)
            sanity.append(vi < TOL)
            (dist_ms if v > TOL else same_ms).append(m)
        out(f"{k:3d}  seed {seed}: {str(dist_ms):18s}  {same_ms[0] if same_ms else 'never (up to 7)'}")
out()
out(f"A3. Sanity: with reflections allowed the mirror was found in {sum(sanity)}/{len(sanity)} cases.")
out()
out("Reading: a shape is distinct from its mirror only when m equals the number of directions the")
out("shape itself spans, and only if it has no mirror symmetry inside that span (the flat ribbon")
out("does, so its two states are never distinct). One unused big direction always lets a rotation")
out("mirror it (exact lemma, proofs/lean/HandedSpan.lean). So the cap is set by the shape's span.")
