"""
01  Exact facts behind Part A (checked numerically where a check is possible)   (Phase 18, A1)

1. I* (binary icosahedral group): 120 unit quaternions, closed under multiplication, acting freely
   on S3 by x -> g x (no g other than 1 fixes any point). [exact; checked]
2. Left Hopf frame E(x) = (x i, x j, x k) satisfies E(g x) = g E(x): it is the same frame after the
   Poincare gluing, so it lives on S3 / I*. Right Hopf frame (i x, j x, k x) does not: g (i x) is
   not i (g x) for g outside +-1. So the Poincare space allows only one twist sense. [exact; checked]
3. Spheres: S^m carries k everywhere-independent directions exactly when k <= rho(m+1) - 1 (Radon-
   Hurwitz numbers; Adams 1962). A screw pole needs 3 (thread plus twist plane). [published]
4. Half-turn space: a loop along z comes back turned by a half turn about z, so no pole can be the
   same everywhere; a pole that turns by a half turn along z closes up. [exact]
5. K x S1: a loop along y comes back mirrored, and a proper (handed) frame can never equal its
   mirror image, so any handed pole must break on every such loop. [exact]
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "align"))
from ttools import binary_icosahedral, check_group, qmul, left_frame, right_frame, uniform_s3
from atools import Tee

out = Tee(os.path.join(HERE, "01_exact_facts_output.txt"))
G = binary_icosahedral()
n, err = check_group(G)
out(f"1. I*: {n} elements, products land back in the set to within {err:.1e}")
x = uniform_s3(2000, np.random.default_rng(0))
gx = qmul(G[:, None, :], x[None, :, :])
fixed = np.linalg.norm(gx - x[None], axis=-1)
fixed[np.all(np.abs(G - [1, 0, 0, 0]) < 1e-12, 1)] = np.inf
out(f"   smallest distance from a point to its image under g != 1: {fixed.min():.3f} "
    f"(> 0: acts freely; theory 2 sin(pi/10) = {2*np.sin(np.pi/10):.3f})")
EL = left_frame(x); ER = right_frame(x)
errL = errR = 0.0
for g in G:
    gEL = np.stack([qmul(g[None], EL[:, :, j]) for j in range(3)], -1)
    gER = np.stack([qmul(g[None], ER[:, :, j]) for j in range(3)], -1)
    errL = max(errL, np.abs(gEL - left_frame(qmul(g[None], x))).max())
    errR = max(errR, np.abs(gER - right_frame(qmul(g[None], x))).max())
out(f"2. left Hopf frame: largest mismatch after the gluing {errL:.1e} (survives)")
out(f"   right Hopf frame: largest mismatch after the gluing {errR:.2f} (does not survive)")


def rho(n):
    a, b = 0, 0
    while n % 2 == 0:
        n //= 2; b += 1
    a, b = divmod(b, 4)
    return 2 ** b + 8 * a


out("3. Independent directions on spheres S^m (Radon-Hurwitz, Adams 1962):")
for m in range(1, 16):
    k = rho(m + 1) - 1
    out(f"   S^{m:<2d}: {k:2d}   " + ("screw pole fits" if k >= 3 else ("thread fits, no twist plane" if k >= 1 else "no pole at all (hairy ball)")))
out("   Smallest sphere that holds a defect-free screw pole: S^3.")
Rz = np.diag([-1.0, -1.0, 1.0])
out(f"4. half-turn space: the loop map has det {np.linalg.det(Rz):+.0f} and turns by 180 degrees: a pole "
    f"turning by pi along z closes up; a uniform pole cannot (R != I).")
M = np.diag([-1.0, 1.0, 1.0])
best = 2 * (3 - 1)
out(f"5. K x S1: loop map det {np.linalg.det(M):+.0f}; best match of a proper frame to its mirror "
    f"leaves |T G - G'|^2 = {best} on the crossing link (exact minimum), so a wall is forced.")
