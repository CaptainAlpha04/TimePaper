"""
05  The entropy link: states on a horizon, black holes, and the neutron test.

Ali's chain: energy -> more possible states -> gravity. Scripts 03-04 fixed energy as the
source. Here entropy gets its proper job: counting states where information is hidden.

A. Random blocks (causal set) with a horizon: count the links that cross it.
   Does the count grow with the horizon's AREA (like black hole entropy) or its volume?
B. Black holes in the version that survived script 03 (N = exp(-U), A = 1/N) vs Einstein.
C. Kobakhidze's neutron objection to entropic gravity, and whether this model dodges it.
"""
import numpy as np

rng = np.random.default_rng(3)


def prec(P, Q):
    """P[i] comes before Q[j] (rows are t, x, y, z; light speed 1)."""
    dt = Q[None, :, 0] - P[:, None, 0]
    d2 = sum((Q[None, :, k] - P[:, None, k])**2 for k in (1, 2, 3))
    return (dt > 0) & (dt*dt >= d2)


def has_future(P, ALL, chunk=400):
    out = np.zeros(len(P), bool)
    for i in range(0, len(P), chunk):
        out[i:i+chunk] = prec(P[i:i+chunk], ALL).any(axis=1)
    return out


def molecules(L, T, seed):
    """Sprinkle blocks at density 1 in 3+1: t in [-T, 0], z in [-2T, 2T], x, y in a square of side
    L + 2T (a margin of T on each side; only crossings in the central L x L square are counted).
    Horizon: the light-like plane t = z (inside: t > z; nothing inside can ever reach outside).
    Slice Sigma: t = 0. Count horizon 'molecules' (after Dou and Sorkin, Found. Phys. 33, 279,
    2003; Barton et al., PRD 100, 126008, 2019): links p -> q with p outside, q inside, q with
    nothing above it before Sigma, p with no outside block above it."""
    r = np.random.default_rng(seed)
    m = T; W = L + 2*m; Z = 2*T
    n = r.poisson(T*2*Z*W*W)
    t = -T*r.random(n); z = Z*(2*r.random(n) - 1); x = W*r.random(n); y = W*r.random(n)
    P = np.stack([t, x, y, z], 1)
    inside = t > z
    central = (x > m) & (x < m + L) & (y > m) & (y < m + L)
    qi = np.where(inside & central)[0]
    qi = qi[~has_future(P[qi], P)]
    pi = np.where(~inside)[0]
    pi = pi[~has_future(P[pi], P[~inside])]
    Rpq = prec(P[pi], P[qi])
    keep = Rpq.any(axis=1); pi = pi[keep]; Rpq = Rpq[keep]
    Rp = np.zeros((len(pi), n), np.float32); Rq = np.zeros((n, len(qi)), np.float32)
    for i in range(0, len(pi), 400):
        Rp[i:i+400] = prec(P[pi[i:i+400]], P)
    for j in range(0, len(qi), 400):
        Rq[:, j:j+400] = prec(P, P[qi[j:j+400]])
    between = (Rp @ Rq) > 0
    return int((Rpq & ~between).sum()), n


print("A. Links crossing a horizon in random blocks (3+1, density 1 block per unit 4-volume)")
print("   depth T = 3 blocks below the slice unless stated; 4 random sprinklings each\n")
areas, means = [], []
for Lx in [4, 6, 8, 10]:
    c = [molecules(Lx, 3.0, 100*Lx + s)[0] for s in range(4)]
    areas.append(Lx*Lx); means.append(np.mean(c))
    print(f"   horizon area {Lx*Lx:4d}: {np.mean(c):7.1f} +- {np.std(c)/2:5.1f} links,"
          f" per unit area {np.mean(c)/(Lx*Lx):.2f}")
slope = np.polyfit(np.log(areas), np.log(means), 1)[0]
print(f"   at fixed depth, count ~ area^{slope:.2f}  [numerical]")
print("   Now make the region deeper (area 36):")
for T in [2.0, 3.0, 4.0, 5.0]:
    c = [molecules(6, T, 7000 + 10*int(T) + s) for s in range(3)]
    print(f"   depth {T:.0f}: blocks {np.mean([k[1] for k in c]):7.0f}, links across horizon "
          f"{np.mean([k[0] for k in c]):6.1f}")
print("   The count is proportional to the horizon's area, but it does NOT settle as the region")
print("   deepens: it keeps growing about linearly with depth. This is the random-blocks nonlocality")
print("   from Phase 6 (each block links far out along light rays), here along the horizon.")
print("   Barton et al. (2019) report that refined counts do settle; we have not reproduced that.")
print("   So 'entropy = states on the horizon, proportional to area' is half shown: area yes,")
print("   a finite number per unit area not yet.  [numerical + published; open]")
print("   If a finite count per area exists, density rho gives S ~ sqrt(rho) x area (dimensions), and")
print("   one block per Planck 4-volume gives S ~ area / (Planck length)^2. Bekenstein-Hawking's 1/4")
print("   would need the density matched once; it would not come out by itself.  [exact + estimate]")
print("   This is the way past the Phase 6 break (one free bit per block overshoots the holographic")
print("   bound by 1e61): states counted on horizons grow with area, not volume.")

print("\nB. Black holes")
print("   Script 03's survivor is N = exp(-GM/rc^2), A = 1/N: the 'exponential metric'. It matches")
print("   every weak-field test (gamma = beta = 1). But N never reaches zero: it has NO horizon.  [exact]")
b_exp = 2*np.e
b_gr = 3*np.sqrt(3)
print(f"   Light ring (shadow edge): exponential {b_exp:.3f} GM/c^2 vs Einstein {b_gr:.3f} GM/c^2,"
      f" {100*(b_exp/b_gr-1):.1f}% larger  [exact]")
print("   Event Horizon Telescope: M87* shadow matches Einstein within ~17% (ApJL 875, L6, 2019); Sgr A*")
print("   within ~10% (ApJL 930, L17, 2022). A 4.6% difference is not yet excluded.  [published]")
print("   But a horizonless version has no place for horizon entropy at all, so Ali's entropy link")
print("   and the exponential metric do not fit together.")
print("   Jacobson (PRL 75, 1260, 1995): if every local horizon carries entropy proportional to its area")
print("   (part A) and energy crossing it is heat (dQ = T dS), Einstein's full equations follow,")
print("   with horizons. So following Ali's chain all the way gives general relativity, not the")
print("   exponential metric. They agree to first order and part ways in strong fields.  [published]")

print("\nC. The neutron objection (Kobakhidze, PRD 83, 021502, 2011)")
hbar, mn, g = 1.0546e-34, 1.675e-27, 9.81
l0 = (hbar**2/(2*mn**2*g))**(1/3)
airy = [2.33811, 4.08795, 5.52056, 6.78671]
print(f"   Neutrons bouncing on a mirror have quantized heights; first level z1 = {airy[0]*l0*1e6:.1f} micrometres")
print("   (exact, Airy function). Seen by Nesvizhevsky et al. (Nature 415, 297, 2002) and qBounce")
print("   resonance spectroscopy (Jenke et al., Nature Phys. 7, 468, 2011).  [exact + published]")
# check on the grid: Schrodinger from the slow limit of content on slower clocks
zmax, n = 80e-6, 4000
z = np.linspace(0, zmax, n + 2)[1:-1]; dz = z[1] - z[0]
main = hbar**2/(mn*dz**2) + mn*g*z
off = -hbar**2/(2*mn*dz**2)*np.ones(n - 1)
from scipy.linalg import eigh_tridiagonal
E = eigh_tridiagonal(main, off, select="i", select_range=(0, 3))[0]
for k in range(4):
    print(f"   level {k+1}: grid {E[k]/(mn*g)*1e6:6.2f} um, exact {airy[k]*l0*1e6:6.2f} um  [numerical vs exact]")
print("   Kobakhidze's point: if gravity were a statistical (entropic) force, it would come with")
print("   entropy changes that wash out these quantum levels. In this model gravity is not a")
print("   statistical push: it is the clock rate N inside the content's own reversible rule, so")
print("   neutron states stay sharp (above). Entropy only counts horizon states. This version")
print("   dodges the objection, exactly as general relativity does.  [exact]")
