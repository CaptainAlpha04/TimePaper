"""
07  Random blocks force a non-local update rule. Is the non-locality, or the "dimension
    at short distances", measurable?

Phase 6 found that on random blocks each block's nearest neighbours (links) keep growing in
number with the size of the region (9, 21, 38 for 300, 1000, 2500 blocks in 3+1). So Ali's
update next = F(now) - previous cannot use "the neighbours": there are unboundedly many, spread
along the light cone. The causal-set answer is a weighted sum over layers of the past
(Sorkin 2007; Benincasa and Dowker, PRL 104, 181301, 2010), which is non-local below a scale
l_k that may sit anywhere between the block size and laboratory scales.

  A. Measure how many past blocks a block "sees" within n layers, and how the count grows.  [numerical]
  B. Bounds on the non-locality scale l_k and what experiments could reach.  [published + estimate]
  C. Dimension at short distances (dimensional flow).  [published]
"""
import numpy as np
rng = np.random.default_rng(5)

print("A. Layers of the past of one block on random blocks (3+1)  [numerical]")
print("   Layer n = past blocks with exactly n-1 blocks between them and the chosen block.")
def sprinkle_past(rho, T, rng):
    """Blocks in the past light cone of the origin, back to time T, density rho."""
    V = np.pi*T**4/3                        # volume of a 4D cone of height T: (4pi/3) T^3 * T / 4
    n = rng.poisson(rho*V)
    t = -T*rng.random(n)**0.25              # volume grows like |t|^3 dt
    r = np.abs(t)*rng.random(n)**(1/3)
    u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    x = u*r[:, None]
    return t, x
for T in (4.0, 6.0, 8.0):
    t, x = sprinkle_past(1.0, T, rng)
    n = len(t)
    order = np.argsort(-t)                  # nearest in time first
    t, x = t[order], x[order]
    # number of blocks strictly between block i and the origin: those in J+(i) intersect J-(0)
    between = np.zeros(n, int)
    for i in range(n):
        tt = t[:i]; xx = x[:i]
        inter = (tt - t[i] > np.linalg.norm(xx - x[i], axis=1))   # j to the future of i (and in the past of 0)
        between[i] = inter.sum()
    layers = [int(np.sum(between == k)) for k in range(4)]
    print(f"   cone depth {T:3.0f} blocks ({n:5d} blocks): layer sizes 1-4 = {layers}")
print("   The first layers (the 'neighbours') keep growing as the cone deepens: each block has")
print("   an unbounded number of nearest neighbours, all near its past light cone. A local rule")
print("   is impossible; the update must weight whole layers (Sorkin's non-local d'Alembertian).")

print("\nB. How non-local, and can anyone see it?  [published + estimate]")
lP = 1.616e-35
bounds = [("LHC 8 TeV data (as quoted by Belenchia et al. 2016)", 1e-19),
          ("Optomechanical oscillator, Lecocq et al. 2015 data (Belenchia et al., PRL 116, 161303, 2016)", 2e-15)]
for name, l in bounds:
    print(f"   {name}: l_k < {l:.0e} m  = {l/lP:.0e} Planck lengths")
print("   Theory: l_k must exceed the block size for the non-local operator to have small fluctuations")
print("   (Sorkin 2007), but nothing fixes how much. If l_k = block size (Planck), nothing is measurable.")
print("   If l_k is mesoscopic (1e-30 to 1e-19 m) it shows up as tiny deviations of oscillator dynamics")
print("   and of high-energy scattering; proposed optomechanical tests aim to push toward the Planck scale.")
print("   Status: testable soon only for a mesoscopic l_k, which is a free choice, not a prediction.")
print("   Shared with causal sets; not unique to Ali's model.")

print("\nC. Dimension at short distances  [published]")
print("   * With the non-local d'Alembertian, the spectral dimension of 4D random blocks runs to 2 at")
print("     short scales (Belenchia, Benincasa, Marciano, Modesto, PRD 93, 044017, 2016), like many")
print("     quantum-gravity approaches (Carlip 2017 review).")
print("   * With plain random walks on the blocks it instead rises above 4 (Eichhorn and Mizera, CQG 31,")
print("     125007, 2014). So the answer depends on which operator is chosen: not a sharp prediction.")
print("   * Observable consequence proposed: a scale-invariant primordial spectrum from 2D behaviour in")
print("     the early universe (Amelino-Camelia, Arzano, Gubitosi, Magueijo, PRD 87, 123532, 2013).")
print("     That is a statement about inflation-era physics, already fit by inflation; no discriminating")
print("     number has been derived for this model. Out of reach as a clean test.")
