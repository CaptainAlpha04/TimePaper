"""Shared measuring tools for Phase 8: how many dimensions does a grown network of blocks have?

Three independent rulers, all standard:
  * ball growth (Hausdorff dimension): blocks within r hops grow like r^dH
  * mean distance vs size: in d dimensions mean distance grows like N^(1/d); like log N means
    a 'small world' (effectively infinite dimension)
  * spectral dimension: a random walker returns home with probability ~ t^(-ds/2)
"""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

def to_csr(adj):
    rows, cols = [], []
    for i, nb in enumerate(adj):
        for j in nb:
            rows.append(i); cols.append(j)
    n = len(adj)
    return csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))

def bfs_profile(A, rng, sources=40):
    n = A.shape[0]
    src = rng.choice(n, size=min(sources, n), replace=False)
    D = shortest_path(A, unweighted=True, indices=src)
    D[np.isinf(D)] = np.nan
    return D

def mean_distance(A, rng, sources=40):
    return np.nanmean(bfs_profile(A, rng, sources))

def hausdorff(A, rng, sources=60):
    """Slope of log(blocks within r) vs log r, using sources near the centre (small eccentricity)."""
    D = bfs_profile(A, rng, sources*3)
    ecc = np.nanmax(D, axis=1)
    keep = np.argsort(ecc)[:sources]          # most central sources: least edge effect
    D = D[keep]
    rmax = int(np.nanmin(np.nanmax(D, axis=1)))
    rs = np.arange(1, max(rmax//2, 3) + 1)
    Nr = np.array([np.mean(np.sum(D <= r, axis=1)) for r in rs])
    if len(rs) < 3:
        return np.nan, rs, Nr
    lo, hi = max(1, len(rs)//4), len(rs)
    slope = np.polyfit(np.log(rs[lo-1:hi]), np.log(Nr[lo-1:hi]), 1)[0]
    return slope, rs, Nr

def spectral(A, rng, starts=200, tmax=200):
    """Lazy random walk; ds(t) = -2 dlogP/dlogt. Returns (ts, ds) at a few times."""
    n = A.shape[0]
    deg = np.asarray(A.sum(axis=1)).ravel()
    W = csr_matrix(A.multiply(1.0/deg[:, None]))  # row-stochastic
    src = rng.choice(n, size=min(starts, n), replace=False)
    P = np.zeros((n, len(src))); P[src, np.arange(len(src))] = 1.0
    WT = W.T.tocsr()
    ret = []
    for t in range(1, tmax + 1):
        P = 0.5*P + 0.5*(WT @ P)
        ret.append(P[src, np.arange(len(src))].mean())
    ret = np.array(ret); ts = np.arange(1, tmax + 1)
    out = []
    for a, b in [(4, 16), (16, 64), (64, 200)]:
        m = (ts >= a) & (ts <= b) & (ret > 3.0/n)
        if m.sum() >= 3:
            out.append(-2*np.polyfit(np.log(ts[m]), np.log(ret[m]), 1)[0])
        else:
            out.append(np.nan)
    return out

def size_scaling(snap_dists):
    """snap_dists: list of (N, mean distance). Return dimension from N^(1/d) fit, and whether log fits better."""
    N = np.array([s[0] for s in snap_dists], float); L = np.array([s[1] for s in snap_dists], float)
    slope, c = np.polyfit(np.log(N), np.log(L), 1)
    res_pow = np.sum((np.log(L) - (slope*np.log(N) + c))**2)
    a, b = np.polyfit(np.log(N), L, 1)
    res_log = np.sum((np.log(L) - np.log(np.maximum(a*np.log(N) + b, 1e-9)))**2)
    return 1/slope if slope > 0 else np.inf, res_log < res_pow
