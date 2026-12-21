"""Phase 18 tools: global shape of space.

Shapes are given as graphs of blocks. Each block keeps its own 3 local axes, and each link carries a
3x3 map T (the shape's own parallel transport) that rewrites a neighbour's directions in this
block's axes. A pole is a proper frame G (3x3 rotation, fixed handedness, like Phase 16's screw:
thread plus twist plane) written in the block's axes.

Flat shapes are cubic grids n^3 whose faces are glued as follows:
  ball      : no gluing (edges are open, as in every phase so far)
  T3        : opposite faces glued straight (3-torus)
  halfturn  : x, y glued straight; z glued with a half turn about z (orientable, flat)
  KxS1      : x, z glued straight; y glued with a mirror in x (Klein bottle times circle,
              not orientable)
Round shapes are point sets on the unit 3-sphere in R^4 (unit quaternions), k nearest neighbours,
with the round sphere's own (Levi-Civita) transport:
  S3        : the 3-sphere
  poincare  : the Poincare dodecahedral space S3 / I*, I* = binary icosahedral group (120 unit
              quaternions) acting on the left, x -> g x. Points of the space are orbits.
Local axes on round shapes: E(x) = (x i, x j, x k), the left-invariant frame. So a constant G is a
left Hopf frame, and a right Hopf frame is G(x) = E(x)^T (i x, j x, k x) (up to a fixed sign).
"""
import numpy as np
from scipy.spatial import cKDTree

PHI = (1 + 5 ** 0.5) / 2


# ----------------------------------------------------------------------------------------------
# Quaternions (w, x, y, z)
# ----------------------------------------------------------------------------------------------

def qmul(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    w1, x1, y1, z1 = np.moveaxis(a, -1, 0)
    w2, x2, y2, z2 = np.moveaxis(b, -1, 0)
    return np.stack([w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
                     w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
                     w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
                     w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2], -1)


UNITS = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], float)   # i, j, k


def left_frame(x):
    """E(x) = (x i, x j, x k) as (..., 4, 3)."""
    return np.stack([qmul(x, u) for u in UNITS], -1)


def right_frame(x):
    """(i x, j x, k x) as (..., 4, 3)."""
    return np.stack([qmul(u, x) for u in UNITS], -1)


def binary_icosahedral():
    """The 120 unit quaternions of I* (24 Hurwitz units plus 96 golden ones). Checked to close
    under multiplication by check_group()."""
    G = []
    for s in (1, -1):
        for a in range(4):
            v = np.zeros(4); v[a] = s; G.append(v)
    for signs in np.ndindex(2, 2, 2, 2):
        G.append(0.5 * np.array([(-1) ** s for s in signs], float))
    even = [p for p in __import__("itertools").permutations(range(4))
            if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0]
    base = np.array([0.0, 1.0, 1 / PHI, PHI]) * 0.5
    for p in even:
        for sg in np.ndindex(2, 2, 2):
            v = base.copy()
            v[1:] *= np.array([(-1) ** s for s in sg])
            G.append(v[list(p)])
    G = np.unique(np.round(np.array(G), 12), axis=0)
    return G


def check_group(G):
    P = qmul(G[:, None, :], G[None, :, :]).reshape(-1, 4)
    tree = cKDTree(G)
    d, _ = tree.query(P)
    return len(G), float(d.max())


def uniform_s3(n, rng):
    x = rng.normal(size=(n, 4))
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def lc_transport(x, y):
    """Rotation of R^4 in the plane of x, y taking y to x (Levi-Civita transport along the short
    great-circle arc), as (..., 4, 4)."""
    c = (x * y).sum(-1)[..., None, None]
    s = (x + y)[..., :, None]
    I = np.eye(4)
    return I - s * s.swapaxes(-1, -2) / (1 + c) + 2 * x[..., :, None] * y[..., None, :]


# ----------------------------------------------------------------------------------------------
# Graphs of blocks: idx (N, K) neighbour index (-1 = no neighbour), T (N, K, 3, 3)
# ----------------------------------------------------------------------------------------------

def cubic(n, glue):
    N = n ** 3
    ids = np.arange(N).reshape(n, n, n)
    idx = np.full((N, 6), -1, np.int64)
    T = np.tile(np.eye(3), (N, 6, 1, 1))
    I = np.eye(3)
    for a in range(3):
        for s, col in ((1, 2 * a), (-1, 2 * a + 1)):
            for p in np.ndindex(n, n, n):
                q = list(p)
                q[a] += s
                M = I
                if 0 <= q[a] < n:
                    pass
                else:
                    if glue == "ball":
                        continue
                    q[a] %= n
                    if glue == "halfturn" and a == 2:
                        q[0], q[1] = n - 1 - q[0], n - 1 - q[1]
                        M = np.diag([-1.0, -1.0, 1.0])
                    if glue == "KxS1" and a == 1:
                        q[0] = n - 1 - q[0]
                        M = np.diag([-1.0, 1.0, 1.0])
                i = ids[p]
                idx[i, col] = ids[tuple(q)]
                T[i, col] = M
    return dict(idx=idx, T=T, kind="flat", n=n, glue=glue)


def round_graph(N, k, rng, quotient=False, pts=None):
    """k nearest neighbours on S3 (quotient=False) or on S3 / I* (quotient=True: N orbit
    representatives, neighbours searched among all 120 N lifted points)."""
    X = uniform_s3(N, rng) if pts is None else pts
    if quotient:
        G = binary_icosahedral()
        lift = qmul(G[:, None, :], X[None, :, :]).reshape(-1, 4)     # (120 N, 4), g-major
        owner = np.tile(np.arange(N), len(G))
    else:
        lift, owner = X, np.arange(N)
    tree = cKDTree(lift)
    _, nb = tree.query(X, k + 1)
    nb = nb[:, 1:]
    Y = lift[nb]                                                      # (N, k, 4)
    Ex = left_frame(X)                                                # (N, 4, 3)
    Ey = left_frame(Y)                                                # (N, k, 4, 3)
    R = lc_transport(np.repeat(X[:, None, :], k, 1), Y)               # (N, k, 4, 4)
    T = np.einsum("nai,nkab,nkbj->nkij", Ex, R, Ey)
    return dict(idx=owner[nb], T=T, kind="round", X=X, quotient=quotient)


# ----------------------------------------------------------------------------------------------
# Frame fields
# ----------------------------------------------------------------------------------------------

def polar_so3(M):
    U, s, Vt = np.linalg.svd(M)
    d = np.sign(np.linalg.det(U @ Vt))
    U[..., :, -1] *= d[..., None]
    return U @ Vt


def random_so3(N, rng):
    return polar_so3(rng.normal(size=(N, 3, 3)))


def neighbour_sum(g, G):
    idx, T = g["idx"], g["T"]
    ok = idx >= 0
    Gn = G[np.where(ok, idx, 0)]                                      # (N, K, 3, 3)
    TG = np.einsum("nkij,nkjl->nkil", T, Gn) * ok[..., None, None]
    return TG, ok


def edge_mismatch(g, G):
    """Squared mismatch |T G_nb - G|^2 on every directed link (nan where no link)."""
    TG, ok = neighbour_sum(g, G)
    m = ((TG - G[:, None]) ** 2).sum((-1, -2))
    return np.where(ok, m, np.nan)


def energy(g, G):
    return float(np.nansum(edge_mismatch(g, G)))


def relax(g, rng, G0=None, sweeps_anneal=300, sweeps_cold=300, sigma0=1.0, frac=0.5, pinned=None):
    N = g["idx"].shape[0]
    G = random_so3(N, rng) if G0 is None else G0.copy()
    deg = (g["idx"] >= 0).sum(1)[:, None, None]
    total = sweeps_anneal + sweeps_cold
    for t in range(total):
        sig = sigma0 * max(0.0, 1 - t / sweeps_anneal) if sweeps_anneal else 0.0
        TG, ok = neighbour_sum(g, G)
        M = TG.sum(1)
        if sig > 0:
            M = M + sig * deg * rng.normal(size=M.shape)
        pick = rng.random(N) < frac
        if pinned is not None:
            pick &= ~pinned
        G[pick] = polar_so3(M[pick])
    return G


def right_hopf_local(X):
    """Right Hopf frame written in the local (left) axes, with its handedness made proper."""
    A = np.einsum("nai,naj->nij", left_frame(X), right_frame(X))
    d = np.sign(np.linalg.det(A))
    A[:, :, -1] *= d[:, None]
    return A, d


def coherence(Gs):
    """|mean of rotations| / sqrt(3): 1 when all equal."""
    return float(np.linalg.norm(Gs.mean(0)) / np.sqrt(3))


# ----------------------------------------------------------------------------------------------
# Region graphs for Part A3 (which regions are next to which; no transport needed)
# ----------------------------------------------------------------------------------------------

def spread_points(n, rng, quotient=False, pool=20000):
    """Farthest-point sample of n well-spread points on S3, or on S3 / I* (distance to the nearest
    image of each chosen point)."""
    C = uniform_s3(pool, rng)
    imgs = binary_icosahedral() if quotient else np.array([[1.0, 0, 0, 0]])
    dmin = np.full(pool, np.inf)
    chosen = [0]
    for _ in range(n - 1):
        s = C[chosen[-1]]
        lift = qmul(imgs, s[None, :])                      # (G, 4)
        d = np.sqrt(np.clip(2 - 2 * (C @ lift.T), 0, None)).min(1)
        dmin = np.minimum(dmin, d)
        chosen.append(int(np.argmax(dmin)))
    return C[chosen]


def region_neighbours(shape, n=125, k=6, seed=7):
    """List of neighbour sets for n regions. Grids: 5^3 open (ball) or periodic (T3). Round:
    well-spread points, k nearest (made symmetric)."""
    if shape in ("ball", "T3"):
        m = round(n ** (1 / 3))
        g = cubic(m, shape)
        nb = [set(int(j) for j in row if j >= 0) for row in g["idx"]]
        return nb
    rng = np.random.default_rng(seed)
    q = shape == "poincare"
    X = spread_points(n, rng, quotient=q)
    if q:
        G = binary_icosahedral()
        lift = qmul(G[:, None, :], X[None, :, :]).reshape(-1, 4)
        owner = np.tile(np.arange(n), len(G))
    else:
        lift, owner = X, np.arange(n)
    _, idx = cKDTree(lift).query(X, k + 1)
    nb = [set() for _ in range(n)]
    for i in range(n):
        for j in owner[idx[i, 1:]]:
            if j != i:
                nb[i].add(int(j)); nb[int(j)].add(i)
    return nb
