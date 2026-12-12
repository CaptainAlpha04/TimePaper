"""
02  Does relativity emerge from a regular grid of blocks?

Version 1 of the model: blocks on a regular 3D grid, each talks to a fixed set of
neighbours, one hop per tick (light speed). We test three things:
  A. Shape of the light cone: how far a signal gets in each direction.
  B. Waves made by Ali's update rule  x_new = F(x_now) - x_old  (here the wave
     rule F = 2x + s^2 * Laplacian): does the speed depend on direction or energy?
  C. What the data allow (LHAASO GRB 221009A) and the fine-tuning problem.
"""
import itertools, numpy as np
from scipy.spatial import ConvexHull

print("A. Light-cone shape on a cubic grid  [exact geometry, numerical]")
def neighbourhood(R):
    vs = [v for v in itertools.product(range(-R, R+1), repeat=3) if 0 < np.dot(v, v) <= R*R]
    return np.array(vs, float)
def radial_spread(P, ndir=4000, seed=0):
    hull = ConvexHull(P)
    A, b = hull.equations[:, :3], -hull.equations[:, 3]
    rng = np.random.default_rng(seed)
    d = rng.normal(size=(ndir, 3)); d /= np.linalg.norm(d, axis=1)[:, None]
    proj = d @ A.T
    rho = np.min(np.where(proj > 1e-12, b / proj, np.inf), axis=1)
    return rho.max() / rho.min() - 1
for name, P in [("6 face neighbours", np.array([v for v in itertools.product((-1,0,1), repeat=3) if sum(map(abs, v)) == 1], float)),
                ("26 neighbours (cube)", np.array([v for v in itertools.product((-1,0,1), repeat=3) if any(v)], float))]:
    print(f"   {name:24s}: fastest/slowest direction - 1 = {radial_spread(P):.3f}")
for R in (2, 3, 4, 6, 8):
    print(f"   all neighbours within radius {R}: fastest/slowest - 1 = {radial_spread(neighbourhood(R)):.4f}")
print("   No finite neighbour set gives a round light cone; the error shrinks only slowly with range.")
print("   Signals in the grid's own frame have a direction-dependent top speed.")

print("\nB. Waves from x_new = F(x_now) - x_old on the cubic grid  [exact dispersion relation]")
s = 0.5  # Courant number (stable for s^2 * 3 <= 1)
def omega(k):  # sin^2(w/2) = s^2 * sum sin^2(k_i/2)
    return 2*np.arcsin(s*np.sqrt(np.sum(np.sin(k/2)**2)))
for ka in (0.01, 0.1, 0.3, 1.0):
    vs = []
    for d in ([1,0,0], [1,1,0], [1,1,1]):
        d = np.array(d, float); d /= np.linalg.norm(d)
        vs.append(omega(ka*d)/(ka*s))
    vs = np.array(vs)
    print(f"   k*a = {ka:5.2f}: wave speed / c along axis, face diagonal, body diagonal = "
          f"{vs[0]:.8f} {vs[1]:.8f} {vs[2]:.8f}   spread {vs.max()-vs.min():.2e}")
print("   Speed falls with energy and depends on direction, both at order (k a)^2:")
print("   delta c / c ~ (k a)^2 / 24 along an axis. A frame-dependent effect: the grid is a preferred frame.")

print("\nC. What the data allow  [published bounds, estimate]")
lP = 1.616e-35
EQG2 = 6e-8   # in Planck energies, LHAASO GRB 221009A, PRL 133, 071501 (2024), quadratic case
a_max = np.sqrt(24) * lP / EQG2
print(f"   LHAASO: E_QG,2 > 6e-8 E_Planck (and E_QG,1 > 10 E_Planck for a linear effect).")
print(f"   Grid spacing allowed by the quadratic bound: a < {a_max:.1e} m  (Planck length {lP:.1e} m)")
print("   That alone leaves room. The real problem is the fine-tuning one:")
print("   Collins, Perez, Sudarsky, Urrutia, Vucetich, PRL 93, 191301 (2004): any Planck-scale preferred")
print("   frame leaks into low-energy physics through ordinary particle loops at about the percent")
print("   level, whatever the spacing, unless the theory's constants are tuned by hand.")
print("   Lab tests of the light-speed direction dependence reach ~1e-18 (rotating resonators, e.g.")
print("   Nagel et al., Nat. Commun. 6, 8174, 2015).")
print(f"   So a grid with a preferred frame needs its constants tuned to about 1 part in {1e-2/1e-18:.0e}.")
print("   VERDICT version 1 (regular grid): relativity does not emerge. Broken unless fine-tuned.  [published + estimate]")
