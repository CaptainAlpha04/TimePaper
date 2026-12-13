"""Shared tools for Phase 16: which pole shapes cap the number of big directions, with no
dimension number written anywhere in the test.

The referee review (PR #17) found that Phase 15's handedness gate was written as "at most 3 wide
directions", so 3 was an input. Here nothing in the gate names a number of directions. Each pole
shape is a concrete point set, built in its own frame. The gate asks one geometric question,
answered by a numerical search over rotations:

    Can a rotation of the big (wide) directions, possibly together with the symmetries the small
    directions allow, turn the pole into its mirror image?

If it can, the pole's two polarity states are one state seen from two angles, so a flip is not a
real event, and the birth that would make this so is not allowed. If it cannot, the two states
stay different and the birth goes ahead. The number of big directions at which this changes is
whatever the shape's geometry says.

Two small-direction branches:
  A "rigid small directions": rotations act only on the wide directions; the small directions
    are left exactly as they are (a small space with no mirror symmetry of its own).
  B "mirror-symmetric small directions": as A, plus every small circle may be reflected
    (x -> -x is a symmetry of a plain circle), as long as the whole map is proper (det +1).

Labels: the orbit search is numerical (it finds a rotation or fails to); the lemma it agrees with
("a body that leaves one big direction unused can always be mirrored by a rotation") is exact and
is checked in Lean (proofs/lean/HandedSpan.lean) in its signed-axis form.
"""
import numpy as np
from scipy.spatial import cKDTree
from numba import njit


# ----------------------------------------------------------------------------------------------
# Shapes. Each returns points (N, k) in the shape's own frame; frame axis 0 is the thread (if any).
# ----------------------------------------------------------------------------------------------

def thread_end(n=60):
    """Polarity = which end points forward: an arrow along the thread (axis 0)."""
    t = np.linspace(0.0, 1.0, n)
    P = np.zeros((n, 1))
    P[:, 0] = t
    return P


def flat_ribbon(n=40):
    """A thread with a flag on one side (an untwisted framed thread). Polarity = which side."""
    t = np.linspace(-2.0, 2.0, n)
    pts = []
    for s in (0.0, 0.2, 0.4):
        for x in t:
            pts.append((x, s))
    return np.array(pts)


def planar_spiral(n=120):
    """A flat chiral body (clockwise vs anticlockwise spiral): a sheet's own orientation."""
    th = np.linspace(0.0, 4 * np.pi, n)
    r = 0.2 + 0.1 * th
    return np.c_[r * np.cos(th), r * np.sin(th)]


def screw(n=160):
    """Ali's pole read as a twist: a thread (axis 0) with a turn about it (a helix)."""
    t = np.linspace(-3 * np.pi, 3 * np.pi, n)
    return np.c_[0.5 * t, np.cos(t), np.sin(t)]


def twisted_ribbon(n=80):
    """A framed thread whose flag turns as you go along it."""
    t = np.linspace(-3 * np.pi, 3 * np.pi, n)
    pts = []
    for s in (0.25, 0.6):
        pts.append(np.c_[0.5 * t, s * np.cos(t), s * np.sin(t)])
    return np.vstack(pts)


def trefoil(n=200):
    """A rigid right-handed trefoil knot (published parametrisation)."""
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.c_[np.sin(t) + 2 * np.sin(2 * t), np.cos(t) - 2 * np.cos(2 * t), -np.sin(3 * t)]


def twisted_sheet(n=14):
    """A 2D sheet (axes 0, 1) with a turn in the plane normal to it (axes 2, 3)."""
    u = np.linspace(-np.pi, np.pi, n)
    v = np.linspace(0.0, 1.5, 6)
    pts = []
    for a in u:
        for b in v:
            ph = a + 0.7 * b
            pts.append((a, b, 0.6 * np.cos(ph), 0.6 * np.sin(ph)))
    return np.array(pts)


def generic_body(k, n=60, seed=0):
    """A generic curve spanning exactly k directions (random smooth Fourier curve). Generic bodies
    have no symmetry, so any chirality they have is not an accident of a nice shape."""
    rng = np.random.default_rng(1000 + 17 * k + seed)
    t = np.linspace(0, 1, n)
    P = np.zeros((n, k))
    for j in range(k):
        for f in range(1, k + 3):
            P[:, j] += rng.normal() * np.sin(2 * np.pi * f * t + rng.uniform(0, 2 * np.pi)) / f
        P[:, j] += 0.3 * rng.normal() * t
    P -= P.mean(axis=0)
    return P


SHAPES = {
    "thread end": thread_end,
    "flat ribbon": flat_ribbon,
    "planar spiral": planar_spiral,
    "screw (twist)": screw,
    "twisted ribbon": twisted_ribbon,
    "trefoil": trefoil,
    "twisted sheet": twisted_sheet,
}


def mirror(P):
    """The other polarity state: the shape reflected within its own span (last frame axis)."""
    Q = P.copy()
    Q[:, -1] *= -1
    return Q


# ----------------------------------------------------------------------------------------------
# Orbit search: can a proper symmetry map the shape onto its mirror?
# ----------------------------------------------------------------------------------------------

def chamfer(A, B, treeB=None):
    if treeB is None:
        treeB = cKDTree(B)
    d1, _ = treeB.query(A)
    d2, _ = cKDTree(A).query(B)
    return 0.5 * (np.mean(d1 ** 2) + np.mean(d2 ** 2))


def haar_rotation(m, rng, improper=False):
    Q, R = np.linalg.qr(rng.normal(size=(m, m)))
    Q = Q @ np.diag(np.sign(np.diag(R)))
    if (np.linalg.det(Q) < 0) != improper:
        Q[:, 0] *= -1
    return Q


def kabsch(A, B, improper=False):
    """Best R (det +1, or -1 if improper) minimising sum |R a - b|^2 over matched rows."""
    H = A.T @ B
    U, S, Vt = np.linalg.svd(H)
    d = np.ones(len(S))
    want = -1.0 if improper else 1.0
    if np.sign(np.linalg.det(Vt.T @ U.T)) != want:
        d[-1] = -1.0
    return Vt.T @ np.diag(d) @ U.T


def orbit_search(Xw, Xs, Yw, Ys, improper=False, restarts=1000, seed=0, tol=1e-7, iters=200):
    """min over R in SO(m) (improper=True: the other half of O(m)) of the chamfer distance between
    {(R xw, xs)} and {(yw, ys)}. Small coordinates xs are carried along unchanged.
    Method: ICP (nearest-neighbour matching + Kabsch) from many Haar-random starts."""
    m = Xw.shape[1]
    Y = np.c_[Yw, Ys] if Ys.shape[1] else Yw
    treeY = cKDTree(Y)
    if m == 0:
        return chamfer(np.c_[Xw, Xs], Y, treeY)
    if m == 1:
        J = np.array([[-1.0]]) if improper else np.eye(1)
        return chamfer(np.c_[Xw @ J.T, Xs] if Xs.shape[1] else Xw @ J.T, Y, treeY)
    rng = np.random.default_rng(seed)
    best = np.inf
    for r in range(restarts):
        R = haar_rotation(m, rng, improper) if r else (np.diag([-1.0] + [1.0] * (m - 1)) if improper else np.eye(m))
        prev = np.inf
        for _ in range(iters):
            Z = np.c_[Xw @ R.T, Xs] if Xs.shape[1] else Xw @ R.T
            d, idx = treeY.query(Z)
            R = kabsch(Xw, Yw[idx], improper)
            val = np.mean(d ** 2)
            if prev - val < 1e-14:
                break
            prev = val
        Z = np.c_[Xw @ R.T, Xs] if Xs.shape[1] else Xw @ R.T
        val = chamfer(Z, Y, treeY)
        best = min(best, val)
        if best < tol:
            break
    return best


def best_rotation_distance(X, Y, improper=False, restarts=1000, seed=0, tol=1e-7):
    e = np.zeros((X.shape[0], 0))
    return orbit_search(X, e, Y, e, improper, restarts, seed, tol)


def embed(P, place, D):
    """Put the k frame axes of P on coordinates place[0..k-1] of R^D."""
    X = np.zeros((P.shape[0], D))
    for j, c in enumerate(place):
        X[:, c] = P[:, j]
    return X


def states_distinct(P, D, wide, place, branch="A", restarts=1000, tol=1e-6, max_flips=None):
    """Are the two polarity states (P and its mirror), placed on coordinates `place` of R^D, still
    different once the allowed symmetries act? wide: list of wide coordinates.
    Returns (distinct: bool, smallest distance found)."""
    X = embed(P, place, D)
    Y = embed(mirror(P), place, D)
    W = list(wide)
    small = [c for c in range(D) if c not in W]
    used_small = [c for c in small if c in place]
    unused_small = [c for c in small if c not in place]
    best = np.inf
    if branch == "A":
        patterns = [()]
    else:
        patterns = []
        for bits in range(2 ** len(used_small)):
            pat = tuple(c for i, c in enumerate(used_small) if bits >> i & 1)
            if max_flips is None or len(pat) <= max_flips:
                patterns.append(pat)
    for flips in patterns:
        Xs = X.copy()
        for c in flips:
            Xs[:, c] *= -1
        parity = len(flips) % 2
        dets = []
        if branch == "B" and unused_small:
            dets = [False, True]  # an unused small circle can absorb the parity
        else:
            dets = [parity == 1]   # wide part must make the total proper
        for imp in dets:
            if imp and len(W) == 0:
                continue
            if len(W) == 0:
                val = chamfer(Xs, Y)
            else:
                # rotate wide coordinates only; small coordinates fixed. Search on the wide block,
                # with the small block carried along unchanged.
                Xw, Yw = Xs[:, W], Y[:, W]
                val = orbit_search(Xw, Xs[:, small], Yw, Y[:, small], improper=imp, restarts=restarts)
            best = min(best, val)
            if best < tol:
                return False, best
    return best >= tol, best


def placement(k, D, d0, wide, rule="wide-first"):
    """Which coordinates the shape's k frame axes sit on. Axis 0 (the thread) is on d0.
    wide-first: the other axes take wide coordinates first, then small ones.
    fixed: the other axes sit on fixed coordinates d0+1, d0+2, ... whatever their width."""
    others = [c for c in range(D) if c != d0]
    if rule == "wide-first":
        others = [c for c in others if c in wide] + [c for c in others if c not in wide]
    return [d0] + others[: k - 1]


def gate_table(P, D, branch="A", rule="wide-first", restarts=1000, max_flips=None):
    """table[nw, d0wide] = 1 if the two states are distinct with nw wide directions (d0 among them
    if d0wide), else 0. Computed by the orbit search; no direction count is written in."""
    k = P.shape[1]
    T = np.zeros((D + 1, 2), dtype=np.int64)
    dist = np.full((D + 1, 2), np.nan)
    for nw in range(D + 1):
        for d0w in (0, 1):
            if d0w == 1 and nw == 0:
                continue
            if d0w == 0 and nw == D:
                continue
            d0 = 0
            if d0w:
                wide = [0] + list(range(1, nw))
            else:
                wide = list(range(1, nw + 1))
            place = placement(k, D, d0, wide, rule)
            ok, val = states_distinct(P, D, wide, place, branch, restarts, max_flips=max_flips)
            T[nw, d0w] = 1 if ok else 0
            dist[nw, d0w] = val
    return T, dist


# ----------------------------------------------------------------------------------------------
# Toy universe of Phases 10-15 (copied from analysis/flip/ftools.py) with gate = a computed table
# ----------------------------------------------------------------------------------------------

@njit(cache=True)
def floor_weight(L, wound, xi):
    D = L.shape[0]
    m = 0
    wideU = 0
    wideW = 0
    for j in range(D):
        if wound[j] == 0:
            m += 1
            if L[j] > xi:
                wideU += 1
        elif L[j] > xi:
            wideW += 1
    if wideU == 0 and wideW == 0:
        return 1.0
    need = 3 if wideU > 0 else 2
    return 1.0 if m >= need else 0.0


@njit(cache=True)
def table_ok(L, i, table, par2, d0, use_table):
    if use_table == 0:
        return 1
    D = L.shape[0]
    nw = 0
    d0w = 0
    for j in range(D):
        Lj = L[j] + 1 if j == i else L[j]
        if Lj > par2:
            nw += 1
            if j == d0:
                d0w = 1
    return table[nw, d0w]


@njit(cache=True)
def universe(D, W, h, table, use_table, par2, d0, xi, L0, Lcap, T, seed, thr):
    """One toy universe. use_table 0: no gate (Phase 13 alone); 1: the shape's computed table.
    Returns final sizes, steps, step when 3 directions first passed thr."""
    np.random.seed(seed)
    L = np.full(D, max(L0, 1), dtype=np.int64)
    if L0 <= 0:
        for j in range(D):
            L[j] = np.random.randint(2, 7)
    cap = 2 * W * D + 4
    pdir = np.zeros(cap, dtype=np.int64)
    psgn = np.zeros(cap, dtype=np.int64)
    pos = np.zeros((cap, D), dtype=np.int64)
    alive = np.zeros(cap, dtype=np.bool_)
    n = 0
    for i in range(D):
        for s in (1, -1):
            for w in range(W):
                pdir[n] = i
                psgn[n] = s
                for j in range(D):
                    pos[n, j] = np.random.randint(0, L[j])
                alive[n] = True
                n += 1
    wound = np.zeros(D, dtype=np.int64)
    t3 = -1
    t = 0
    for t in range(T):
        wound[:] = 0
        for p in range(n):
            if alive[p]:
                wound[pdir[p]] += 1
        fw = floor_weight(L, wound, xi)
        for i in range(D):
            if L[i] >= Lcap or wound[i] > 0:
                continue
            if fw <= 0.0:
                continue
            if table_ok(L, i, table, par2, d0, use_table) == 0:
                continue
            k = np.random.poisson(h * L[i] * fw)
            for _ in range(k):
                if table_ok(L, i, table, par2, d0, use_table) == 0:
                    break
                r = np.random.randint(0, L[i] + 1)
                for p in range(n):
                    if alive[p] and pos[p, i] >= r:
                        pos[p, i] += 1
                L[i] += 1
        nb = 0
        for i in range(D):
            if L[i] > thr:
                nb += 1
        if nb >= 3 and t3 < 0:
            t3 = t
        anyalive = False
        for p in range(n):
            if not alive[p]:
                continue
            anyalive = True
            ax = np.random.randint(0, D - 1)
            if ax >= pdir[p]:
                ax += 1
            st = 1 if np.random.random() < 0.5 else -1
            pos[p, ax] = (pos[p, ax] + st) % L[ax]
        if anyalive:
            for p in range(n):
                if not alive[p] or psgn[p] != 1:
                    continue
                for qq in range(n):
                    if not alive[qq] or psgn[qq] != -1 or pdir[qq] != pdir[p]:
                        continue
                    same = True
                    for j in range(D):
                        if j != pdir[p] and pos[p, j] != pos[qq, j]:
                            same = False
                            break
                    if same:
                        alive[p] = False
                        alive[qq] = False
                        break
        done = True
        for i in range(D):
            if L[i] < Lcap:
                done = False
        if done:
            break
    return L, t, t3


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
