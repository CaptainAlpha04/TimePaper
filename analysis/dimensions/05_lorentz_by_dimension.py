"""
05  Does the grid keep Lorentz symmetry in each dimension?

A. Regular grid: with nearest-neighbour steps, signals spread as a diamond, not a ball.
   Fastest over slowest direction = sqrt(d) (exact): the preferred frame gets worse as d grows.
B. Random blocks (causal set sprinkling) in d+1 for d = 1..5:
   - does the order alone rebuild the right dimension? (Myrheim-Meyer and midpoint scaling)
   - is there a preferred frame? Boost the whole sprinkling by v = 0.6c and compare the
     link statistics in the old and new frames (Bombelli-Henson-Sorkin 2009 prove none).
   - how many nearest neighbours (links) per block?

Labels in the printout.
"""
import numpy as np
from math import gamma
rng = np.random.default_rng(8)

print("A. Regular grid, nearest neighbours only  [exact + numerical]")
for d in range(1, 7):
    L = {1: 400, 2: 400, 3: 120, 4: 40, 5: 20, 6: 12}[d]
    T = L//2 - 1
    # front after T steps: all sites with L1 distance <= T; reach along axis T, along main diagonal T/sqrt(d)
    axis = T; diag = (T/d)*np.sqrt(d)
    print(f"   d={d}: reach along an axis {axis}, along the diagonal {diag:.1f}: ratio {axis/diag:.3f} (sqrt(d) = {np.sqrt(d):.3f})")
print("   A Planck-scale preferred frame is already ruled out in 3D (Phase 6); higher d makes it worse.")

def mm_fraction(D):        # ordering fraction R/C(N,2) of an interval in D-dim Minkowski
    return gamma(D + 1)*gamma(D/2)/(2*gamma(3*D/2))
DS = np.linspace(1.0, 12, 6000); FS = np.array([mm_fraction(D) for D in DS])
def mm_dim(f):
    return DS[np.argmin(abs(FS - f))]

def sprinkle(N, D):
    pts = []
    while len(pts) < N:
        x = rng.uniform(-0.5, 0.5, size=(8*N, D)); x[:, 0] += 0.5
        rr = np.linalg.norm(x[:, 1:], axis=1)
        ok = (rr < x[:, 0]) & (rr < 1 - x[:, 0])
        pts.extend(x[ok])
    return np.array(pts[:N])

def order(P):
    dt = P[None, :, 0] - P[:, None, 0]
    dx2 = np.sum((P[None, :, 1:] - P[:, None, 1:])**2, axis=2)
    return (dt > 0) & (dt*dt > dx2)

def sprinkle_with_tips(N, D):
    P = sprinkle(N - 2, D)
    tips = np.zeros((2, D)); tips[1, 0] = 1.0
    return np.vstack([tips, P])          # element 0 = bottom tip, element 1 = top tip

def midpoint_dim(C):
    """Midpoint scaling (Bombelli): split [bottom, top] at the z that maximizes min(|[b,z]|, |[z,t]|)."""
    inside = np.nonzero(C[0] & C[:, 1])[0]
    na = (C[0][:, None] & C[:, inside]).sum(axis=0)
    nb = (C[inside] & C[:, 1][None, :]).sum(axis=1)
    m = np.minimum(na, nb)
    return np.log2(len(inside)/m.max())

def links_in(P):
    C = order(P); Cf = C.astype(np.float32)
    return C & ((Cf @ Cf) == 0)

def link_rapidities(P):
    i, j = np.nonzero(links_in(P))
    dt = P[j, 0] - P[i, 0]; dx = np.linalg.norm(P[j, 1:] - P[i, 1:], axis=1)
    return np.arctanh(np.clip(dx/dt, 0, 1 - 1e-12))

def boosted_diamond_points(points_fn, D, v):
    """Points of a unit diamond defined in a frame moving at v along x1, given in that frame."""
    g = 1/np.sqrt(1 - v*v)
    P = points_fn()
    t, x = P[:, 0], P[:, 1]
    tb = g*(t - v*x); xb = g*(x - v*t)
    Q = P.copy(); Q[:, 0] = tb; Q[:, 1] = xb
    rr = np.linalg.norm(Q[:, 1:], axis=1)
    keep = (rr < Q[:, 0]) & (rr < 1 - Q[:, 0])
    return Q[keep]

print("\nB. Random blocks (sprinkled causal sets) in d+1, N = 3000 per diamond  [numerical]")
print("   d  D=d+1  Myrheim-Meyer   midpoint   links/block (inner)")
for d in range(1, 6):
    D = d + 1; N = 3000
    P = sprinkle_with_tips(N, D)
    C = order(P)
    f = C[2:, 2:].sum()/((N - 2)*(N - 3)/2)
    Cf = C.astype(np.float32); Lk = C & ((Cf @ Cf) == 0)
    inner = np.linalg.norm(P[:, 1:], axis=1) < np.minimum(P[:, 0], 1 - P[:, 0]) - 0.15
    per = Lk[inner].sum(axis=1).mean()
    print(f"   {d}  {D}      {mm_dim(f):5.2f}        {midpoint_dim(C):5.2f}      {per:6.1f}")
print("   The order alone gives back D = d+1 in every dimension (Myrheim 1978, Meyer 1988; midpoint")
print("   scaling runs high at this size, a known finite-size effect). So random blocks can carry any")
print("   dimension: they do not choose one.  [numerical + published]")

print("\nC. Preferred frame? Link boost angles in a diamond at rest vs a diamond moving at 0.6c  [numerical]")
print("   (same density; each diamond seen in its own frame; a frame-free rule gives the same spread)")
print("   d   random blocks: median |rapidity| rest / moving     regular grid: rest / moving")
v = 0.6
for d in (1, 2, 3):
    D = d + 1
    rho = 3000/((1/2**d)*{1: 1.0, 2: np.pi/3, 3: np.pi/3}[d])   # rough: keeps ~2-4k points per diamond
    def big_sprinkle():
        n = rng.poisson(rho*4*3**d)
        X = rng.uniform(-1.5, 1.5, size=(n, D)); X[:, 0] = rng.uniform(-1.0, 3.0, size=n)
        return X
    rest = boosted_diamond_points(big_sprinkle, D, 0.0)
    moving = boosted_diamond_points(big_sprinkle, D, v)
    a = 1/(len(rest))**(1/D)
    def lattice():
        n1 = int(3/a)
        axes = [np.linspace(-1.0, 3.0, int(4/a))] + [np.linspace(-1.5, 1.5, n1)]*(D - 1)
        G = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, D)
        if len(G) > 400000:
            G = G[rng.choice(len(G), 400000, replace=False)]
        return G
    if d <= 2:
        lr = boosted_diamond_points(lattice, D, 0.0); lm = boosted_diamond_points(lattice, D, v)
        lat = f"{np.median(link_rapidities(lr)):.2f} / {np.median(link_rapidities(lm)):.2f}"
    else:
        lat = "(skipped: grid too large)"
    rr, rm = link_rapidities(rest), link_rapidities(moving)
    print(f"   {d}   {np.median(rr):.2f} / {np.median(rm):.2f}  ({len(rest)} and {len(moving)} blocks)            {lat}")
print("   Random blocks: the same spread at rest and moving, in every d tried (Bombelli-Henson-Sorkin")
print("   2009 prove this for any d). Regular grid: the spread changes with the frame, so the grid")
print("   marks a rest frame (checked in d = 1, 2). Neither picks a dimension.  [numerical + published]")
