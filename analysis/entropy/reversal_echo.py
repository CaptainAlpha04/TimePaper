"""Entropy inside a flipped region: how fragile is a running-backward history?

Toy world: Arnold cat map on the unit torus (exactly reversible, chaotic,
stretch factor lam = (3+sqrt5)/2 per step). 200k points start in one coarse
cell (low entropy). Coarse-grained entropy S = Shannon entropy over a 32x32 grid.
Run forward n steps, then reverse (exact inverse map) after nudging every
point by eps, mimicking a tiny outside influence leaking across the seam.
"""
import numpy as np
rng = np.random.default_rng(1)
N, G, n = 200_000, 32, 12
lam = (3+5**0.5)/2
def S(p):
    h, _, _ = np.histogram2d(p[:,0], p[:,1], bins=G, range=[[0,1],[0,1]])
    q = h.ravel()/len(p); q = q[q>0]; return float(-(q*np.log(q)).sum())
fwd = lambda p: np.mod(np.stack([2*p[:,0]+p[:,1], p[:,0]+p[:,1]],1), 1.0)
inv = lambda p: np.mod(np.stack([p[:,0]-p[:,1], -p[:,0]+2*p[:,1]],1), 1.0)
p0 = rng.random((N,2))/G + 0.5
p = p0.copy(); traj=[S(p)]
for _ in range(n): p = fwd(p); traj.append(S(p))
print("forward entropy:", [round(x,2) for x in traj], " max possible", round(np.log(G*G),2))
for eps in [0.0, 1e-9, 1e-7, 3e-7, 1e-6, 1e-4]:
    q = np.mod(p + eps*rng.standard_normal(p.shape), 1.0)
    back=[S(q)]
    for _ in range(n): q = inv(q); back.append(S(q))
    print(f"reverse after nudge eps={eps:.0e}: entropy at end {back[-1]:.2f}"
          f"  (eps*lam^n = {eps*lam**n:.1e} vs cell 1/{G}={1/G:.3f})")
print(f"rule: reversal survives about ln(cell/eps)/ln(lam) steps; for eps=1e-30: {np.log((1/G)/1e-30)/np.log(lam):.0f} steps")
