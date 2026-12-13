"""
02  Which "turns" can a pole of dimension p carry in m big directions?  (Phase 16, part B)

A pole whose two states differ by a turn (a sense of rotation) can hand that turn to a ripple
(Phase 15: one flip, two units of turn, the two ripple polarisations). A turn is a one-dimensional
charge of the rotations that keep the pole in place. Those rotations are SO(p) inside the pole
times SO(m - p) around it. A charge exists only for an abelian factor: the number of independent
charges is dim h - dim [h, h] (the abelianisation), computed here numerically from the
generators, with no dimension number written in.

B1 [exact, numerical linear algebra] independent turn charges around a p-pole (normal part) and
   within it (tangent part), p = 0..3, m = p..8.
B2 [exact] for a thread (p = 1): shapes a charged flip feeds per wave (Phase 15's source search,
   reused), m = 2..7.
B3 [exact] minimal span of a body whose two states differ by a turn around a p-pole: a turn needs
   a 2-plane, so span = p + 2 when the turn is around the pole. Checked against B1: the normal
   charge appears exactly at m = p + 2, and nowhere else.
B4 [numerical] a thread with a flag at one end (span 2) is distinct from its mirror in 2 big
   directions (part A machinery) but carries no turn: its two states differ by a reflection, not
   a rotation sense, so it has no charge to hand to a ripple.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "flip"))
from stools import Tee, best_rotation_distance, mirror
from ftools import invariant_sources, shapes_fed, random_unit

out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_turn_charge_output.txt"))
rng = np.random.default_rng(16)


def gens(axes, m):
    G = []
    for a in range(len(axes)):
        for b in range(a + 1, len(axes)):
            X = np.zeros((m, m)); X[axes[a], axes[b]] = -1; X[axes[b], axes[a]] = 1
            G.append(X)
    return G


def abelian_dim(G, m):
    """dim span(G) - dim span([G, G])."""
    if not G:
        return 0
    span = np.linalg.matrix_rank(np.array([g.ravel() for g in G]))
    br = [a @ b - b @ a for a in G for b in G]
    dspan = np.linalg.matrix_rank(np.array([g.ravel() for g in br])) if br else 0
    return int(span - dspan)


out("B1. Independent turn charges around (normal) and within (tangent) a p-dimensional pole")
out("    computed as dim h - dim [h,h] for the rotations keeping the pole in place")
out("    p | " + " | ".join(f"m={m}" for m in range(1, 9)))
for p in range(0, 4):
    cells = []
    for m in range(1, 9):
        if m < p:
            cells.append("  -  ")
            continue
        tang = gens(list(range(p)), m)
        norm = gens(list(range(p, m)), m)
        cells.append(f"{abelian_dim(norm, m)},{abelian_dim(tang, m)}".center(5))
    out(f"    {p} | " + " | ".join(cells))
out("    cell = (normal charges, tangent charges). A normal charge appears only at m = p + 2.")
out("    A tangent charge appears for p = 2 (a sheet spinning in its own plane) in every m, but")
out("    part A shows the sheet's two spin senses are the same state once m >= 3.")
out()
out("B2. Thread (p = 1): ripple shapes one charged flip feeds per wave (Phase 15 source search)")
out("    q | " + " | ".join(f"m={m}" for m in range(2, 8)))
for q in (1, 2, 3):
    cells = []
    for m in range(2, 8):
        src = invariant_sources(m, fixed=(0,), charge=q)
        cells.append("none" if not src else str(max(shapes_fed(src, random_unit(m, rng)) for _ in range(40))))
    out(f"    {q} | " + " | ".join(f"{c:>4s}" for c in cells))
out("    Charged flips exist only at m = 3 (q = 1, 2 feed the 2 ripple polarisations; q = 3 feeds 0).")
out()
out("B3. A turn needs a 2-plane; around a p-pole that plane is normal to it, so a turned body")
out("    spans p + 2 directions: point 2, thread 3, sheet 4, volume 5. From B1, a normal charge")
out("    exists exactly at m = p + 2, and from part A a body spanning p + 2 is distinct from its")
out("    mirror exactly at m = p + 2. The two routes (charge, handedness) agree for every p.")
out()
t = np.linspace(-2, 2, 41)
pts = [(x, 0.0) for x in t] + [(x, s) for x in np.linspace(1, 2, 11) for s in (0.2, 0.4)]
F = np.array(pts)
vals = []
for m in (2, 3, 4):
    X = np.zeros((len(F), m)); X[:, :2] = F
    Y = np.zeros((len(F), m)); Y[:, :2] = mirror(F)
    vals.append(best_rotation_distance(X, Y))
out("B4. Thread with a flag at one end (span 2): smallest distance to its mirror under rotations")
out("    " + "  ".join(f"m={m}: {'distinct' if v > 1e-6 else 'same'} ({v:.0e})" for m, v in zip((2, 3, 4), vals)))
out("    Distinct only in 2 big directions, and its states differ by a reflection, not a turn:")
out("    no charge (B1 for p = 1 at m = 2 is 0), so it has nothing to hand to a ripple, and 2")
out("    directions have no ripples anyway.")
