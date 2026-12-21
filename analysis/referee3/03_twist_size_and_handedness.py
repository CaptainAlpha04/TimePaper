"""
03  How strong is the twist a closed shape forces, and who picks its handedness?   (third review)

(a) [exact] On a round 3-sphere of radius R, the Hopf pole turns by an angle a / R across a block of
    size a (left-invariant fields satisfy |grad X| = 1/R). On the half-turn space of side L the
    forced twist is pi a / L per block. Checked on grids: mismatch per link against R.
(b) [exact] The Poincare space as S3 / I* with I* acting on the LEFT keeps only the left Hopf frame.
    With I* acting on the RIGHT (x -> x g), the mirror-image Poincare space, only the right Hopf
    frame survives. Both are the same space up to mirror image, so the handedness comes from which
    of the two we choose: an input, not an output.
Labels as stated.
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "topology")); sys.path.insert(0, os.path.join(HERE, "..", "align"))
from ttools import round_graph, energy, binary_icosahedral, qmul, left_frame, right_frame, uniform_s3
from atools import Tee

out = Tee(os.path.join(HERE, "03_twist_size_and_handedness_output.txt"))
out("(a) Twist per block forced by the shape")
for N in (500, 2000, 8000):
    g = round_graph(N, 12, np.random.default_rng(1))
    T = g["T"]
    # Hopf pole is constant in local axes: mismatch angle per link from T alone
    ang = np.arccos(np.clip((np.trace(T, axis1=2, axis2=3) - 1) / 2, -1, 1))
    d = np.linalg.norm(g["X"][:, None, :] - g["X"][g["idx"]], axis=-1)
    out(f"   S3 with {N:5d} blocks: median turn per link {np.median(ang):.4f} rad, median link length "
        f"{np.median(d):.4f} (R = 1): ratio {np.median(ang / d):.3f} (exact: 1)")
lp = 1.6e-35
for a_lp in (10, 23000):
    R = 4.4e26                      # metres: a 3-sphere at least as big as the visible universe
    out(f"   block of {a_lp} Planck lengths in a 3-sphere of radius >= 4.4e26 m: twist per block "
        f"<= {a_lp * lp / R:.1e} rad")
out("   So the forced twist is real but tiny per block once space is large; it cannot by itself")
out("   give a small direction a handedness of order one.")

out("(b) Who picks the handedness on the Poincare space")
G = binary_icosahedral()
x = uniform_s3(500, np.random.default_rng(2))
for side in ("left action x -> g x", "right action x -> x g"):
    eL = eR = 0.0
    for g in G:
        act = (lambda y: qmul(g[None], y)) if side.startswith("left") else (lambda y: qmul(y, g[None]))
        # transported frame = the action applied to each frame vector (an isometry of S3)
        for F, frame in ((left_frame, "L"), (right_frame, "R")):
            moved = np.stack([act(F(x)[:, :, j]) for j in range(3)], -1)
            err = np.abs(moved - F(act(x))).max()
            if frame == "L":
                eL = max(eL, err)
            else:
                eR = max(eR, err)
    out(f"   {side}: left Hopf frame mismatch {eL:.1e}, right Hopf frame mismatch {eR:.2f}")
out("   Each version keeps exactly one twist sense, and the two versions are mirror images. [exact]")
