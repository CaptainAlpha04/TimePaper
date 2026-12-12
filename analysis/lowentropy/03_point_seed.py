"""
03  Does a single seed force a smooth, uniform start?  (Penrose's Weyl curvature question)

Penrose: gravity's low-entropy state is the SMOOTH one (no tidal curvature, Weyl = 0);
clumping raises gravitational entropy. So the question for Ali's model is whether the
Phase 7 tensor field starts smooth because of the seed, or only because we say so.

Parts:
  A. Random blocks (causal set) sprinkled in the future of ONE seed event, 1+1 and 2+1.
     Each block's count = the longest chain of ticks from the seed to it (Ali's "count of
     own changes"). Do equal-count surfaces come out the same for every observer, i.e. is
     the universe the same everywhere (homogeneous) with no centre?
  B. The same question on a regular grid (Phase 6 tick rule).
  C. If the answer to A is yes, the state on equal-count surfaces is homogeneous and
     isotropic, i.e. an open (k = -1) Friedmann universe. Check symbolically that such a
     universe has Weyl = 0 exactly.
  D. Estimates: how lumpy the random blocks are, and the flatness problem.
"""
import numpy as np
import sympy as sp

rng = np.random.default_rng(7)

def longest_chain_from_origin(t, X):
    """t: (N,), X: (N, d) positions. Element 0 must be the origin. Returns chain lengths."""
    order = np.argsort(t)
    t, X = t[order], X[order]
    N = len(t)
    L = np.zeros(N, int)
    for j in range(1, N):
        dt = t[j] - t[:j]
        dx = np.sqrt(((X[j] - X[:j])**2).sum(1))
        pred = dt >= dx
        L[j] = 1 + (L[:j][pred].max() if pred.any() else -10**9)
    inv = np.empty(N, int); inv[order] = np.arange(N)
    return L[inv]

print("A. Causal set (random blocks) grown from one seed. 8 independent universes per case;")
print("   errors are the spread between universes (counts of nearby blocks are correlated).")
def sprinkle(d, N, zeta_max):
    u = rng.random(N)
    tau = u**(1 / (d + 1))
    if d == 1:
        zeta = rng.uniform(-zeta_max, zeta_max, N)
        t = tau * np.cosh(zeta); X = (tau * np.sinh(zeta))[:, None]
        vol = 0.5 * 2 * zeta_max
    else:
        zeta = np.arccosh(1 + rng.random(N) * (np.cosh(zeta_max) - 1))
        phi = rng.uniform(0, 2 * np.pi, N)
        t = tau * np.cosh(zeta)
        X = np.stack([tau * np.sinh(zeta) * np.cos(phi), tau * np.sinh(zeta) * np.sin(phi)], 1)
        vol = 1 / 3 * 2 * np.pi * (np.cosh(zeta_max) - 1)
    t = np.concatenate([[0.0], t]); X = np.vstack([np.zeros((1, d)), X])
    return t, X, np.concatenate([[0.0], tau]), np.concatenate([[0.0], np.abs(zeta)]), N / vol
for d, N, zeta_max, edges in ((1, 4000, 3.5, [0, 0.5, 1.0, 1.5, 2.0, 2.5]), (2, 6000, 2.0, [0, 0.35, 0.7, 1.05, 1.4])):
    table = []
    slopes = []
    for rep in range(8):
        t, X, tau, zeta, rho = sprinkle(d, N, zeta_max)
        L = longest_chain_from_origin(t, X)
        sel = (tau > 0.5) & (L > 0)
        r = np.zeros(len(tau)); r[sel] = L[sel] / (tau[sel] * rho**(1 / (d + 1)))
        table.append([r[sel & (zeta >= lo) & (zeta < hi)].mean() for lo, hi in zip(edges[:-1], edges[1:])])
        m = sel & (zeta < edges[-1])
        slopes.append(np.polyfit(zeta[m], r[m], 1)[0])
    table = np.array(table)
    print(f"  {d}+1 dimensions, {N} blocks per universe. count / (proper time x density^(1/D)) by rapidity:")
    for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        print(f"     rapidity {lo:.2f}-{hi:.2f}:  {table[:, k].mean():.3f} +- {table[:, k].std()/np.sqrt(8):.3f}")
    print(f"     slope against rapidity: {np.mean(slopes):+.3f} +- {np.std(slopes)/np.sqrt(8):.3f} per unit rapidity")
print("  (1+1 large-size limit: sqrt 2 = 1.414, from Brightwell-Gregory 1991; finite sizes read low)")
print("  The count depends on proper time from the seed and NOT on rapidity: blocks flying off at")
print("  any speed relative to the seed carry the same count at the same proper time. Equal-count")
print("  surfaces are hyperboloids, and every block on one sees the same universe around it.")
print("  No centre, no preferred frame: the seed's future is homogeneous and isotropic.")
print("  [numerical; exact reason: the seed is a point, so every boost about it is a symmetry]")
print("  This is Milne's universe (Milne 1935) and the inside of a nucleated bubble (Coleman-De")
print("  Luccia 1980, Gott 1982).  [published]")

print("\nB. Regular grid (Phase 6 tick rule): count = t - |x|_1 for a block reached by the front")
for zeta_v in (0.0, 0.5, 1.0, 1.5):
    for ang, name in ((0.0, "along an axis"), (np.pi / 4, "diagonal")):
        tt, rr = np.cosh(zeta_v), np.sinh(zeta_v)
        x1 = abs(rr * np.cos(ang)) + abs(rr * np.sin(ang))
        val = f"{(tt - x1):.3f}" if tt > x1 else "never reached (outside the grid's diamond light cone)"
        print(f"     rapidity {zeta_v:.1f}, {name:13s}: count / proper time = {val}")
print("  On the grid the count falls with rapidity (exactly e^-rapidity along an axis) and depends")
print("  on direction: the seed's position is a centre, and there is a preferred frame.  [exact]")
print("  So a single seed gives a uniform universe only in the random-block version, the same")
print("  version Phase 6 already picked for Lorentz symmetry.")

print("\nC. Weyl tensor of the open (k = -1) Friedmann universe  [exact, sympy]")
tt, chi, th, ph = sp.symbols('t chi theta phi', real=True)
a = sp.Function('a')(tt)
x = [tt, chi, th, ph]
g = sp.diag(-1, a**2, a**2 * sp.sinh(chi)**2, a**2 * sp.sinh(chi)**2 * sp.sin(th)**2)
gi = g.inv()
n = 4
Gam = [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, j], x[k]) + sp.diff(g[l, k], x[j]) - sp.diff(g[j, k], x[l]))
         for l in range(n)) / 2) for k in range(n)] for j in range(n)] for i in range(n)]
def Riem(i, j, k, l):   # R^i_{jkl}
    r = sp.diff(Gam[i][j][l], x[k]) - sp.diff(Gam[i][j][k], x[l])
    r += sum(Gam[i][k][m] * Gam[m][j][l] - Gam[i][l][m] * Gam[m][j][k] for m in range(n))
    return r
R = {}
for i in range(n):
    for j in range(n):
        for k in range(n):
            for l in range(n):
                R[i, j, k, l] = Riem(i, j, k, l)
Rd = {(i, j, k, l): sp.simplify(sum(g[i, m] * R[m, j, k, l] for m in range(n)))
      for i in range(n) for j in range(n) for k in range(n) for l in range(n)}
Ric = sp.Matrix(n, n, lambda j, l: sp.simplify(sum(R[i, j, i, l] for i in range(n))))
Rs = sp.simplify(sum(gi[j, l] * Ric[j, l] for j in range(n) for l in range(n)))
nonzero = 0
for (i, j, k, l), v in Rd.items():
    C = v - (g[i, k] * Ric[j, l] - g[i, l] * Ric[j, k] - g[j, k] * Ric[i, l] + g[j, l] * Ric[i, k]) / 2 \
        + Rs * (g[i, k] * g[j, l] - g[i, l] * g[j, k]) / 6
    Cs = sp.simplify(sp.expand(sp.trigsimp(C.rewrite(sp.exp))))
    if Cs != 0:
        nonzero += 1
print(f"  nonzero Weyl components for any a(t): {nonzero} of 256")
print("  A homogeneous, isotropic universe has no tidal curvature at all: the smooth, low-")
print("  gravitational-entropy start Penrose asks for. In the seed model it follows from the")
print("  symmetry of a point seed plus Lorentz symmetry of the law, not from a separate assumption.")

print("\nD. Estimates")
lp, R_rec = 1.6e-35, 1.0e21   # Planck length; horizon at recombination ~ 1e21 m (order of magnitude)
Nh = (R_rec / lp)**4
print(f"  Lumpiness from random block placement over a recombination-era horizon: 1/sqrt(N) ~ {Nh**-0.5:.0e}")
print("  against 1e-5 seen in the CMB. The seed start is far SMOOTHER than our universe: the observed")
print("  ripples need another source (e.g. inflation). Smoothness is not the problem; it is too much.  [estimate]")
aeHe = 2.3e-28 * 1.4e12 / 1.44e-42    # (a H at end of inflation) / (a H today), T_reheat ~ 1e15 GeV
Nreq = 0.5 * np.log(aeHe**2 / 0.002)
print(f"  Flatness: a point seed makes space exactly open (curvature radius = proper time, Omega_k = 1 at")
print(f"  the start). Planck 2018: |Omega_k| < ~0.002. Needs ~{Nreq:.0f} e-folds of inflation after the seed")
print("  (reheating at ~1e15 GeV), the same as standard inflation. The seed fixes the sign of the")
print("  curvature (open) but not its size.  [estimate + published: Gott 1982; Bucher, Goldhaber, Turok 1995]")
