"""
02  A left and a right screw are different only in 3 large directions; what the flips radiate
    (Phase 15, part B)

B1  [exact] A thread with a handedness is a screw: the thread's line plus a sense of turning
    around it. Is there a rotation of the large directions that keeps the thread's line in place
    and turns a right screw into a left one?
      m = 3: no. Rotations about the line commute with the turn, and turning the thread end over
             end reverses both its direction and its turn, so the screw stays right-handed.
      m >= 4: yes, a half-turn in a plane that holds one turning direction and one spare
             direction (it does not touch the line). Left and right are then one state seen
             from two angles, so "a flip between them" is not a rotation-respecting event.
    Checked by brute-force search over rotations, and by the explicit half-turn.
B2  [exact] A single cosmic pole would make the flips' ripples lopsided: the power radiated at
    angle theta to the thread, summed over the two flip directions, is proportional to
    (1 + cos)^4 + (1 - cos)^4, eight times stronger along the thread than across it. Its
    multipoles relative to the average: l = 2: 10/7, l = 4: 1/14. Many poles pointing every way
    average this out.
B3  [Lean: alternation in PoleFlip.lean; numerical here] A two-state pole can only toggle, so
    its births alternate left and right ripples: the net handedness of all ripples from one pole
    is never more than one quantum. Compared with a branch where each birth picks its handedness
    at random (net grows like the square root of the number of births).
"""
import os, sys
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ftools import Tee, tt_project, invariant_sources, so_generators

rng = np.random.default_rng(152)
out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_handedness_pattern_output.txt"))


def screw(m):
    """Thread along e0, turning e1 -> e2: (line direction, turn generator)."""
    p = np.zeros(m); p[0] = 1
    X = np.zeros((m, m)); X[2, 1], X[1, 2] = 1.0, -1.0
    return p, X


def helicity_distance(R, p, X):
    """How far R sends the screw (p, X) from its mirror. A screw is the same screw if it maps to
    (p, X) or to (-p, -X) (turned end over end); its mirror is (p, -X) or (-p, X)."""
    Rp = R @ p
    RX = R @ X @ R.T
    s = 1.0 if Rp @ p > 0 else -1.0
    # mirror: same line orientation s with turn -s*X
    return np.linalg.norm(Rp - s * p) + np.linalg.norm(RX + s * X)


out("B1. Can a rotation keeping the thread's line turn a right screw into a left one?  [exact]")
for m in (3, 4, 5, 6):
    p, X = screw(m)
    G = so_generators(m)
    best = np.inf
    for trial in range(40):
        a0 = rng.normal(size=len(G)) * 2

        def f(a):
            R = expm(sum(ai * g for ai, g in zip(a, G)))
            return helicity_distance(R, p, X)
        r = minimize(f, a0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-10, "fatol": 1e-12})
        best = min(best, r.fun)
    if m >= 4:
        H = np.eye(m); H[2, 2] = H[3, 3] = -1
        wit = helicity_distance(H, p, X)
        out(f"    m = {m}: best search distance to the mirror = {best:.2e}; half-turn in plane (e2, e3): distance {wit:.1e}, det {np.linalg.det(H):+.0f}")
    else:
        out(f"    m = {m}: best search distance to the mirror = {best:.3f} (never reaches 0)")
out("    Only in 3 large directions is a screw's handedness a real two-state label; in 4 or more it")
out("    can be rotated away, so the pole's two states would not be different states.")

out("\nB2. Ripple power from one pole's flips at angle theta to the thread  [exact]")
c = invariant_sources(3, fixed=(0,), charge=2)[0]
th = np.linspace(0, np.pi, 2001)
P = []
for t in th:
    k = np.array([np.cos(t), np.sin(t), 0.0])
    T1 = tt_project(c, k); T2 = tt_project(c.conj(), k)
    P.append(np.vdot(T1, T1).real + np.vdot(T2, T2).real)
P = np.array(P)
cth = np.cos(th)
form = (1 + cth) ** 4 + (1 - cth) ** 4
ratio = P / form
out(f"    power / [(1+cos)^4 + (1-cos)^4] = {ratio.min():.6f} .. {ratio.max():.6f} (constant)")
out(f"    along / across the thread = {P[0] / P[1000]:.4f} (exact 8)")
from numpy.polynomial import legendre as Lg
w = np.sin(th)
coef = []
for l in (0, 1, 2, 3, 4, 5, 6):
    Pl = Lg.legval(cth, [0] * l + [1])
    coef.append((2 * l + 1) / 2 * np.trapezoid(P * Pl * w, th))
coef = np.array(coef)
out("    multipoles relative to l = 0: " + ", ".join(f"l={l}: {coef[l]/coef[0]:+.5f}" for l in range(7)))
out(f"    exact: l = 2: 10/7 = {10/7:.5f}, l = 4: 1/14 = {1/14:.5f}, odd l and l >= 6: 0")
out("    With many poles pointing every way, the sum over poles is isotropic (l = 0 only).")

out("\nB3. Net handedness of the ripples from one pole  [numerical; the bound is Lean: alternation]")
for N in (10, 1000, 100000):
    alt = np.where(np.arange(N) % 2 == 0, 1, -1)
    rnd = rng.choice([-1, 1], size=(400, N))
    out(f"    {N:6d} births: toggling pole: max |net| over all prefixes = {np.max(np.abs(np.cumsum(alt)))};"
        f"  random-handedness branch: typical |net| = {np.mean(np.abs(rnd.sum(axis=1))):.1f}")
out("    A two-state pole hands out left and right in strict turn, so the birth ripples carry no net")
out("    handedness (no circular polarisation) beyond one quantum per pole.")
