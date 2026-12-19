"""
01  Does the closed-form gate agree with Phase 16's orbit search?   [exact vs numerical]

A. Axis-aligned poles (the only case Phase 16 and the second review computed): D = 5, the screw
   placed on 3 random coordinate axes in random order, every set of wide directions, branches A
   and B. The closed form (atools.mismatch < 1e-6) must give the same verdict as
   stools.states_distinct (orbit search, 300 restarts).
B. Tilted poles: random orientations and orientations a small angle away from the axes. The orbit
   search matches points freely, so its distance can only be smaller than or equal to the closed
   form's fixed matching; for a gate the question is whether both call the same cases "same".
C. The second review's gate cases (pole on 0, 1, 2; which of 0, 1, 2 are wide; any other wide).
D. The screw's own symmetry: which mirror maps tau exist.
"""
import os, sys, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from atools import Body, screw, mismatch, haar_frame, Tee
from stools import states_distinct, orbit_search, embed, mirror

out = Tee(os.path.join(HERE, "01_gate_check_output.txt"))
body = Body(screw())
P = body.P
out("D. Mirror maps of the screw (mirror composed with its own symmetries):")
for tau in body.taus:
    out("   diag", np.diag(tau).astype(int).tolist())
out("   -> the mirror can be made by reflecting the twist-plane axis or the thread axis.")
out()

rng = np.random.default_rng(7)
D = 5
agree = disagree = 0
for branch in ("A", "B"):
    for trial in range(3):
        place = list(rng.choice(D, size=3, replace=False))
        Q = np.zeros((D, 3))
        for j, c in enumerate(place):
            Q[c, j] = 1.0
        for r in range(D + 1):
            for wide in itertools.combinations(range(D), r):
                w = np.zeros(D, bool)
                w[list(wide)] = True
                cf = mismatch(Q, w, body, branch) >= 1e-6
                ob = states_distinct(P, D, list(wide), place, branch, restarts=300)[0]
                if cf == ob:
                    agree += 1
                else:
                    disagree += 1
                    out(f"   DISAGREE branch {branch} place {place} wide {wide}: closed {cf} orbit {ob}")
out(f"A. Axis-aligned, D = 5, branches A and B, 3 placements each, every wide set: "
    f"{agree} agree, {disagree} disagree")
out()

out("B. Tilted poles, D = 5, branch A: closed-form delta^2 vs orbit-search chamfer (both relative"
    " to the body's size^2)")
for angle in (0.0, 1e-3, 1e-2, 0.1, None):
    for trial in range(2):
        if angle is None:
            Q = haar_frame(D, rng, body.k)
        else:
            Q0 = np.zeros((D, 3)); Q0[0, 0] = Q0[1, 1] = Q0[2, 2] = 1.0
            G = rng.normal(size=(D, D)); G = G - G.T
            G *= angle / np.linalg.norm(G, 2)
            from scipy.linalg import expm
            Q = expm(G) @ Q0
        w = np.zeros(D, bool); w[[0, 1, 2, 3]] = True
        cf = mismatch(Q, w, body, "A") ** 2
        X = body.P @ Q.T
        Y = (body.P @ np.diag([1, 1, -1.0])) @ Q.T
        W = np.nonzero(w)[0]; S = np.nonzero(~w)[0]
        ob = orbit_search(X[:, W], X[:, S], Y[:, W], Y[:, S], improper=False, restarts=200) / body.size2
        lab = "random" if angle is None else f"tilt {angle:g}"
        out(f"   {lab:12s} wide 0-3: closed {cf:.3e}   orbit {ob:.3e}")
out()

out("C. Second review's gate cases (pole on 0,1,2; True = births allowed):")
Q = np.zeros((D, 3)); Q[0, 0] = Q[1, 1] = Q[2, 2] = 1.0
for r in range(4):
    for sub in itertools.combinations((0, 1, 2), r):
        for other in (False, True):
            w = np.zeros(D, bool); w[list(sub)] = True
            if other:
                w[3] = True
            out(f"   {sub}, other wide {other}: {mismatch(Q, w, body, 'A') >= 1e-6}")
