"""Phase 17 tools: does the pole line up with the growing directions on its own?

The second referee review (docs/referee-review-2.md) found that Phase 16's cap at 3 needs the pole
to lie along whichever directions grow. Here the pole gets a real orientation in the D directions
(an orthonormal frame Q, D x k with k the number of directions the body fills, 3 for the screw:
column 0 is the thread, columns 1 and 2 the twist plane), and every
birth is checked against the directions that are actually wide.

The gate (same question as Phase 16, branch A unless stated):
    Is there an allowed symmetry g (a rotation of the wide directions, small directions left as
    they are) that turns the pole into its mirror image?
If yes, the two polarity states are one state seen from two angles, a flip is not a real event,
and the birth that would make this so is not allowed.

Phase 16 answered this with a numerical orbit search for poles sitting on coordinate axes. Here it
is answered in closed form for any orientation. For a rigid body with frame Q and second moment C,
every isometry taking the body onto its mirror acts on the body's own 3 directions as one of a few
improper 3x3 maps tau (the mirror composed with the body's own symmetries). The smallest mismatch
over allowed g, matching each point to its mirror point, is

    delta^2 = | Q_S (I - tau) C^1/2 |^2  +  min over R in SO(m) of | R Q_W C^1/2 - Q_W tau C^1/2 |^2

(S = small rows, W = wide rows, m = number of wide directions). The second term is a Procrustes
problem with a determinant constraint, solved exactly by one SVD (Kabsch). delta is reported
relative to the body's size (divided by sqrt(trace C)). The states count as the same when
delta < eps. eps is the smallest mismatch the grid can resolve: about one block divided by the
pole's size in blocks. It is swept, not fitted.

check_against_orbit_search() in 01_gate_check.py confirms that this closed form gives the same
verdicts as Phase 16's orbit search on every axis-aligned case, and smaller or equal distances on
tilted ones.

No number of directions is written anywhere in this file. The body is Phase 16's screw.
Labels: the closed form is exact linear algebra; every growth result is numerical (toy model).
"""
import os, sys, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "shapes"))


# ----------------------------------------------------------------------------------------------
# The pole body and its mirror maps
# ----------------------------------------------------------------------------------------------

def screw(n=160):
    """Phase 16's screw: thread on frame axis 0, turn in frame axes 1, 2 (same as stools.screw)."""
    t = np.linspace(-3 * np.pi, 3 * np.pi, n)
    return np.c_[0.5 * t, np.cos(t), np.sin(t)]


def generic_handed_body(n=60, seed=0):
    """A generic handed curve in 3 frame directions (no symmetry of its own)."""
    rng = np.random.default_rng(4242 + seed)
    t = np.linspace(0, 1, n)
    P = np.zeros((n, 3))
    for j in range(3):
        for f in range(1, 6):
            P[:, j] += rng.normal() * np.sin(2 * np.pi * f * t + rng.uniform(0, 2 * np.pi)) / f
        P[:, j] += 0.3 * rng.normal() * t
    return P - P.mean(axis=0)


def _chamfer(A, B):
    d = ((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)
    return 0.5 * (d.min(1).mean() + d.min(0).mean())


def mirror_maps(P, tol=1e-9):
    """All improper 3x3 maps tau with tau P = mirror(P) as sets, among sign matrices composed with
    the frame mirror (mirror = last frame axis negated, as in Phase 16). Found by direct check."""
    k = P.shape[1]
    sig = np.eye(k)
    sig[-1, -1] = -1.0
    M = P @ sig.T
    taus = []
    for signs in itertools.product((1.0, -1.0), repeat=k):
        h = np.diag(signs)
        if np.linalg.det(h) < 0:
            continue
        if _chamfer(P @ h.T, P) < tol:          # h is a symmetry of the body
            taus.append(sig @ h)
    for tau in taus:
        assert _chamfer(P @ tau.T, M) < tol
    return taus


class Body:
    def __init__(self, P):
        P = P - P.mean(axis=0)
        self.P = P
        C = P.T @ P / len(P)
        w, V = np.linalg.eigh(C)
        self.Cs = V @ np.diag(np.sqrt(w)) @ V.T
        self.size2 = np.trace(C)
        self.taus = mirror_maps(P)
        self.k = P.shape[1]                 # how many directions the body itself fills


# ----------------------------------------------------------------------------------------------
# Closed-form gate
# ----------------------------------------------------------------------------------------------

def _procrustes(A, B):
    """min over R in SO(m) and over R in O(m)\\SO(m) of |R A - B|^2, A, B m x 3."""
    base = (A * A).sum() + (B * B).sum()
    if A.shape[0] == 0:
        return base, np.inf
    M = A @ B.T
    U, s, Vt = np.linalg.svd(M)
    dsgn = np.sign(np.linalg.det(Vt.T @ U.T))
    tot = s.sum()
    smin = s[-1]
    if dsgn >= 0:
        prop, impr = base - 2 * tot, base - 2 * (tot - 2 * smin)
    else:
        prop, impr = base - 2 * (tot - 2 * smin), base - 2 * tot
    return max(prop, 0.0), max(impr, 0.0)


def mismatch(Q, wide, body, branch="A"):
    """Relative mismatch delta between the pole (frame Q, D x 3) and its mirror after the best
    allowed symmetry. wide: boolean array over the D directions.
    branch A: small directions rigid (no mirror symmetry of their own).
    branch B: each small direction may also be reflected (a plain circle), total map proper."""
    QW, QS = Q[wide], Q[~wide]
    best = np.inf
    for tau in body.taus:
        A = QW @ body.Cs
        B = QW @ tau @ body.Cs
        kp, ki = _procrustes(A, B)
        if branch == "A":
            s2 = ((QS @ (np.eye(body.k) - tau) @ body.Cs) ** 2).sum()
            val = kp + s2
        else:
            X = QS @ body.Cs
            Y = QS @ tau @ body.Cs
            cplus = ((X - Y) ** 2).sum(1)
            cminus = ((X + Y) ** 2).sum(1)
            pick_minus = cminus < cplus
            base = np.minimum(cplus, cminus).sum()
            par = -1 if (pick_minus.sum() % 2) else 1
            extra = np.abs(cplus - cminus).min() if len(cplus) else np.inf
            s_par_plus = base if par == 1 else base + extra
            s_par_minus = base if par == -1 else base + extra
            val = min(kp + s_par_plus, ki + s_par_minus)
        best = min(best, val)
    return np.sqrt(max(best, 0.0) / body.size2)


def polar(B):
    """Closest orthonormal frame to B (D x k): B (B^T B)^-1/2, computed as U V^T from the SVD of B
    (stays orthonormal when B is nearly flat, as after very strong stretching)."""
    U, s, Vt = np.linalg.svd(B, full_matrices=False)
    return U @ Vt


def haar_frame(D, rng, k):
    X = rng.normal(size=(D, k))
    q, r = np.linalg.qr(X)
    return q * np.sign(np.diag(r))


def axis_frame(D, rng, k):
    ax = rng.choice(D, size=k, replace=False)
    Q = np.zeros((D, k))
    for j, c in enumerate(ax):
        Q[c, j] = 1.0
    return Q


# ----------------------------------------------------------------------------------------------
# Toy universe (the Phase 10-16 loop with no wound poles, as in referee2/02), event-driven
# ----------------------------------------------------------------------------------------------

def universe(D, h, rule, par, eps, ruler, start, seed, body, branch="A", gate=True,
             T=20000.0, Lcap=200, dtmax=5.0, frame0="haar", npoles=1):
    """One toy universe. Each direction i below Lcap gets births at rate h * L_i (per unit time;
    the earlier discrete loops used Poisson(h L_i) per step, the same rate). Every birth is checked
    against the gate computed from the actual wide set after the birth. A blocked birth is dropped.

    rule / par (how the pole moves):
      'fixed'   : pole never moves.
      'turns'   : unbiased random turns, rotational diffusion rate par (angle^2 ~ par * time).
      'stretch' : carried by the medium: each birth along i stretches the pole's material along i by
                  ((L_i+1)/L_i)^par; the pole keeps its rigid shape and takes the orientation of
                  the stretched material (polar decomposition). par = 1 is plain passive transport.
      'tension' : turns toward the shortest directions at rate par (gradient flow of the length the
                  pole spans, sum_i L_i |Q_i|^2, with L scaled by its largest value).
      'follow'  : births follow the pole (rate in direction i times (Q Q^T)_ii) and the pole is
                  carried by the medium as in 'stretch' with par = 1.
      'followfixed': births follow the pole, but the pole is not carried (never turns).
    npoles: for 'follow' with the gate off, several poles with independent random directions, all
      carried by the same medium; births follow their average.
    start: 'one' (every direction 1 block) or 'wide' (2 to 6 blocks at random).
    Returns (final L, frozen flag)."""
    rng = np.random.default_rng(seed)
    L = np.ones(D, dtype=np.int64) if start == "one" else rng.integers(2, 7, D)
    Q = haar_frame(D, rng, body.k) if frame0 == "haar" else axis_frame(D, rng, body.k)
    B = Q.copy()
    otherB = [haar_frame(D, rng, body.k) for _ in range(npoles - 1)]
    otherQ = [E.copy() for E in otherB]
    assert npoles == 1 or not gate
    t = 0.0
    cache = {}
    version = 0
    moving = rule in ("turns", "tension")

    def distinct(Lnew):
        if not gate:
            return True
        w = Lnew > ruler
        key = (version, w.tobytes())
        v = cache.get(key)
        if v is None:
            if len(cache) > 4096:
                cache.clear()
            v = mismatch(Q, w, body, branch) >= eps
            cache[key] = v
        return v

    def move(dt):
        nonlocal Q
        if rule == "turns":
            left = dt
            while left > 0:
                d = min(left, 0.5 / max(par, 1e-12))
                G = rng.normal(size=(D, D)) * np.sqrt(par * d / 2)
                G = G - G.T
                Q = polar(Q + G @ Q)
                left -= d
        elif rule == "tension":
            Lam = L / L.max()
            left = dt
            while left > 0:
                d = min(left, 0.5 / max(par, 1e-12))
                LQ = Lam[:, None] * Q
                Q = polar(Q - par * d * (LQ - Q @ (Q.T @ LQ)))
                left -= d

    frozen = False
    while t < T:
        live = L < Lcap
        if not live.any():
            break
        rates = h * L * live
        if rule in ("follow", "followfixed"):
            wgt = (Q * Q).sum(1)
            for E in otherQ:
                wgt = wgt + (E * E).sum(1)
            rates = rates * wgt / npoles
        R = rates.sum()
        dt = rng.exponential(1.0 / R) if R > 0 else np.inf
        if dt > dtmax and moving:
            t += dtmax
            move(dtmax)
            version += 1
            continue
        if not np.isfinite(dt):
            frozen = True
            break
        t += dt
        if t >= T:
            break
        if moving:
            move(dt)
            version += 1
        i = rng.choice(D, p=rates / R)
        Ln = L.copy()
        Ln[i] += 1
        if distinct(Ln):
            if rule in ("stretch", "follow"):
                k = par if rule == "stretch" else 1.0
                B[i] *= ((L[i] + 1) / L[i]) ** k
                B /= np.abs(B).max()
                Q = polar(B)
                for n, E in enumerate(otherB):
                    E = E.copy()
                    E[i] *= ((L[i] + 1) / L[i]) ** k
                    otherB[n] = E / np.abs(E).max()
                    otherQ[n] = polar(otherB[n])
                version += 1
            L = Ln
        elif not moving:
            # pole does not move unless a birth happens: stop if no birth anywhere can go ahead
            anyok = False
            for j in np.nonzero(live & (rates > 0))[0]:
                Lj = L.copy()
                Lj[j] += 1
                if distinct(Lj):
                    anyok = True
                    break
            if not anyok:
                frozen = True
                break
    return L, frozen


def count_large(L, thr=30):
    return int(np.sum(np.asarray(L) > thr))


class Tee:
    def __init__(self, path):
        self.f = open(path, "w")

    def __call__(self, *a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        self.f.write(s + "\n")
        self.f.flush()
