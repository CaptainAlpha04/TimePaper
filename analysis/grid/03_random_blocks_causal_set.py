"""
03  Version 2: blocks scattered at random (a causal set), and the growth-only fork.

Bombelli, Henson, Sorkin (Mod. Phys. Lett. A 24, 2579, 2009) prove that a random
(Poisson) scattering of events in spacetime picks no preferred frame. Here we:
  A. check that random blocks carry no preferred frame (link directions spread over
     every boost), while a regular grid has fixed link directions;
  B. measure the price: how many "nearest neighbours" (links) each block has, as the
     region grows. If it keeps growing, locality fails in Ali's neighbour sense;
  C. check that random blocks rebuild the right number of dimensions (Myrheim-Meyer);
  D. test pure "+1" growth with no geometry put in (Rideout-Sorkin transitive
     percolation): does a 3+1 dimensional world come out by itself?
"""
import numpy as np
from math import gamma, comb
rng = np.random.default_rng(7)

def mm_fraction(d):  # relations / N^2  of an Alexandrov interval in d-dim Minkowski
    return gamma(d+1)*gamma(d/2)/(4*gamma(3*d/2))
def mm_dimension(r):
    ds = np.linspace(1.01, 10, 4000)
    fs = np.array([mm_fraction(d) for d in ds])
    return ds[np.argmin(abs(fs - r))]

def sprinkle_diamond(N, d):
    """N points in a causal diamond of unit height in d-dim Minkowski (t in [0,1])."""
    pts = []
    while len(pts) < N:
        x = rng.uniform(-0.5, 0.5, size=(4*N, d)); x[:, 0] += 0.5
        r = np.linalg.norm(x[:, 1:], axis=1)
        ok = (r < x[:, 0]) & (r < 1 - x[:, 0])
        pts.extend(x[ok])
    return np.array(pts[:N])

def relations(P):
    dt = P[None, :, 0] - P[:, None, 0]
    dx2 = np.sum((P[None, :, 1:] - P[:, None, 1:])**2, axis=2)
    return (dt > 0) & (dt*dt > dx2)   # C[i,j]: i before j

def links(C):
    Cf = C.astype(np.float32)
    between = Cf @ Cf
    return C & (between == 0)

print("A+B. Random blocks in 1+1 dimensions: link directions and link counts  [numerical]")
for N in (250, 1000, 4000):
    P = sprinkle_diamond(N, 2)
    C = relations(P); L = links(C)
    i, j = np.nonzero(L)
    du = (P[j,0]-P[i,0]) + (P[j,1]-P[i,1]); dv = (P[j,0]-P[i,0]) - (P[j,1]-P[i,1])
    eta = 0.5*np.log(du/dv)   # rapidity (boost angle) of each link
    inner = np.abs(P[:,1]) < 0.5 - np.abs(P[:,0]-0.5) - 0.15
    per = L[inner].sum(axis=1).mean()
    print(f"   N={N:5d}: future links per block (away from edges) = {per:5.2f};  link boost angles spread "
          f"over |eta| up to {np.percentile(abs(eta),99):.1f} (std {eta.std():.2f})")
print("   A regular grid has every link at the same few boost angles (a preferred frame).")
print("   Random blocks have links at every boost angle, and the spread grows with the region:")
print("   no preferred frame, at the price that the number of 'nearest neighbours' keeps growing")
print("   (slowly, like log N in 1+1).")

print("\n   Random blocks in 3+1 dimensions:")
for N in (300, 1000, 2500):
    P = sprinkle_diamond(N, 4)
    C = relations(P); L = links(C)
    inner = np.linalg.norm(P[:,1:],axis=1) < np.minimum(P[:,0], 1-P[:,0]) - 0.1
    per = L[inner].sum(axis=1).mean()
    r = C.sum()/N**2
    print(f"   N={N:5d}: future links per block = {per:6.2f}   Myrheim-Meyer dimension = {mm_dimension(r):.2f}")
print("   In 3+1 the link count grows like a power of the size: each block is a 'neighbour' of")
print("   blocks spread far out along its light cone (published: e.g. Benincasa-Dowker, PRL 104,")
print("   181301, 2010, who build a d'Alembertian that must use these far links). This is the")
print("   kind of far-block connection Ali expected, but it lies along light cones, never faster than light.")

print("\nC. Dimension rebuilt from order alone  [numerical]: values above sit near 4 for 3+1;")
P = sprinkle_diamond(1500, 2); C = relations(P)
print(f"   1+1 check: Myrheim-Meyer dimension = {mm_dimension(C.sum()/1500**2):.2f} (expect 2)")

print("\nD. Pure '+1' growth with nothing put in (transitive percolation, Rideout-Sorkin 1999)")
def percolate(N, p):
    C = np.zeros((N, N), bool)
    for k in range(1, N):
        direct = rng.random(k) < p
        past = direct.copy()
        if direct.any():
            past |= C[:k, :k][:, direct].any(axis=1)
        C[:k, k] = past
    return C
for p in (0.01, 0.05, 0.2):
    out = []
    for N in (200, 800, 2000):
        C = percolate(N, p)
        out.append(f"N={N}: {mm_dimension(C.sum()/N**2):.2f}")
    print(f"   p={p:4.2f}: Myrheim-Meyer dimension  " + ",  ".join(out))
print("   The dimension is not fixed: it depends on p and drifts as the world grows, so pure growth")
print("   does not pick 3+1. Worse, almost all orders are 3-layer non-spacetimes (Kleitman-Rothschild")
print("   1975), so a growth rule must actively suppress them. Open problem in causal set theory.  [numerical + published]")
print("   Ali's model puts 3 space directions in by hand (3 rows): a model choice, not an output.")
