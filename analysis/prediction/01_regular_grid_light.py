"""
01  Variant: blocks on a regular grid. Does light of different energies arrive late?

Ali's update rule next = F(now) - previous, run as a wave rule on a cubic grid of spacing a,
gives the exact dispersion  sin^2(w dt/2) = s^2 * sum_i sin^2(k_i a/2),  s = c dt / a.
  A. Expand the speed of light in powers of (k a): which powers appear, and how it depends
     on direction.  [exact + numerical]
  B. Time-of-flight delays for real gamma-ray bursts, using the published bounds.  [published + estimate]
  C. The sky pattern a grid would print on the delays (its own fingerprint).  [exact]
  D. The loop leak (Collins et al. 2004) and the one escape (supersymmetry).  [published + estimate]
"""
import numpy as np
from scipy.integrate import quad

lP, EP_GeV = 1.616e-35, 1.221e19          # m, GeV
hbarc_GeVm = 1.973e-16                     # GeV m
H0 = 67.4e3/3.086e22                       # 1/s (Planck 2018)
Om, OL = 0.315, 0.685

print("A. Speed of a grid wave vs energy and direction  [exact dispersion, numerical expansion]")
def speed(ka, nhat, s):
    k = ka*np.asarray(nhat, float)/np.linalg.norm(nhat)
    w = 2*np.arcsin(s*np.sqrt(np.sum(np.sin(k/2)**2)))
    return w/(ka*s)                          # group-free phase speed / c
dirs = {"axis [100]": [1, 0, 0], "face diagonal [110]": [1, 1, 0], "body diagonal [111]": [1, 1, 1]}
for s in (0.5, 1/np.sqrt(3)):
    print(f"   Courant number s = {s:.3f}")
    for name, n in dirs.items():
        ka = np.array([1e-3, 2e-3, 4e-3, 8e-3])
        dv = 1 - np.array([speed(x, n, s) for x in ka])
        p, c = np.polyfit(np.log(ka), np.log(np.abs(dv) + 1e-300), 1)
        coeff = dv[0]/ka[0]**2
        if abs(coeff) < 1e-9:
            print(f"     {name:22s}: 1 - v/c = 0 at order (k a)^2 (magic direction)")
        else:
            print(f"     {name:22s}: 1 - v/c = {coeff:+.5f} (k a)^{p:.3f}")
    print()
print("   Exact series along an axis: 1 - v/c = (1 - s^2)(k a)^2 / 24 + O((k a)^4).")
print("   No term linear in (k a): the grid is mirror-symmetric, so the dispersion has only even")
print("   powers (Lean: `odd_moment_vanishes`). The leading effect is quadratic (n = 2) and")
print("   subluminal; it depends on direction, and vanishes on the body diagonal at the largest")
print("   stable step s = 1/sqrt 3 (a magic direction), so the grid is never isotropic.")

# direction average and spread at s = 0.5
rng = np.random.default_rng(1)
nh = rng.normal(size=(20000, 3)); nh /= np.linalg.norm(nh, axis=1)[:, None]
ka = 1e-3
C = np.array([(1 - speed(ka, n, 0.5))/ka**2 for n in nh])
print(f"   s = 0.5, all directions: coefficient C(n) in 1 - v/c = C (k a)^2: mean {C.mean():.5f}, min {C.min():.5f}, max {C.max():.5f}")

print("\nB. Arrival delays for gamma-ray bursts  [published bounds + estimate]")
def kappa(z, n):   # LHAASO convention: dt = s_n (1+n)/(2 H0) (E/EQG)^n int_0^z (1+z')^n / h(z') dz'
    return quad(lambda x: (1+x)**n/np.sqrt(Om*(1+x)**3 + OL), 0, z)[0]
C_axis = (1 - 0.25)/24                 # s = 0.5 axis value
# Match: v = c(1 - (n+1)/2 (E/EQG)^n) = c(1 - C (E a/hbar c)^2)  =>  EQG2 = sqrt(3/(2C)) hbar c / a
def EQG2(a): return np.sqrt(1.5/C_axis)*hbarc_GeVm/a
bound = 6e-8*EP_GeV                    # LHAASO GRB 221009A, PRL 133, 071501 (2024), 95% CL, quadratic
a_max = np.sqrt(1.5/C_axis)*hbarc_GeVm/bound
print(f"   LHAASO GRB 221009A (z = 0.151): E_QG,2 > 6e-8 E_Planck = {bound:.1e} GeV  [published]")
print(f"   Grid spacing allowed (axis coefficient, s = 0.5): a < {a_max:.1e} m = {a_max/lP:.1e} Planck lengths  [estimate]")
for label, a in [("Planck spacing a = l_P", lP), ("largest allowed a", a_max)]:
    E2 = EQG2(a)
    for grb, z, E in [("GRB 221009A, 13 TeV photon", 0.151, 13e3), ("GRB 090510, 31 GeV photon", 0.903, 31.0)]:
        dt = 1.5/H0*(E/E2)**2*kappa(z, 2)
        print(f"   {label:24s} {grb:28s}: delay {dt:.1e} s")
print("   Fermi GRB 090510 (Vasileiou et al., PRD 87, 122001, 2013) and LHAASO bound delays at the")
print("   ~0.1-1 s level. A Planck-spacing grid gives 1e-19 to 1e-15 s: fifteen or more orders below")
print("   anything measurable. Out of reach. A grid near the largest allowed spacing is testable soon")
print("   (CTA, LHAASO with more bursts), but see D.")

print("\nC. The grid's fingerprint on the sky  [exact]")
# decompose C(n) into isotropic part and the cubic l=4 harmonic K4 = x^4+y^4+z^4 - 3/5
K4 = (nh**4).sum(1) - 0.6
A = np.vstack([np.ones(len(nh)), K4]).T
coef, *_ = np.linalg.lstsq(A, C, rcond=None)
resid = C - A @ coef
print(f"   C(n) = {coef[0]:.5f} + ({coef[1]:+.5f}) x (n_x^4+n_y^4+n_z^4 - 3/5);  leftover rms {resid.std():.1e}")
print(f"   So delays would differ between sky directions by a fixed cubic pattern (max/min = {C.max()/C.min():.3f}).")
print("   That pattern (a 'hexadecapole', l = 4 with cubic symmetry) is unique to a regular grid;")
print("   random blocks give none. It is the same shape the SME catalogues for dimension-6 terms")
print("   (Kostelecky and Mewes, PRD 80, 015020, 2009). Its size is the delay size in B.")

print("\nD. The loop leak and its one escape  [published + estimate]")
alpha = 1/137.036
leak = alpha/np.pi
lab = 1e-18
print(f"   Collins, Perez, Sudarsky, Urrutia, Vucetich, PRL 93, 191301 (2004): a Planck-scale preferred")
print(f"   frame feeds back into ordinary particle speeds through loops at order alpha/pi ~ {leak:.1e},")
print(f"   independent of the spacing. Lab limits on such speed differences: ~{lab:.0e}")
print(f"   (rotating resonators, Nagel et al., Nat. Commun. 6, 8174, 2015). Tuning needed: 1 part in {leak/lab:.0e}.  Broken as it stands.")
for msusy in (2e3, 1e4):
    sup = (msusy/EP_GeV)**2
    print(f"   Escape: with supersymmetry broken at {msusy:.0e} GeV the leak is suppressed by (M_SUSY/M_Planck)^2 = {sup:.1e}")
print("   (Groot Nibbelink and Pospelov, PRL 94, 081601, 2005), comfortably under the lab limit.")
print("   But Ali's rule has no supersymmetry, and LHC has not seen any (searches exclude many")
print("   superpartners below ~1-2 TeV). With supersymmetry the grid survives and predicts the")
print("   sky pattern of C at the size in B: invisible at Planck spacing.")
print("\n   Verdict for the regular grid: either broken (loop leak) or, with an added symmetry,")
print("   consistent and unmeasurable. No testable prediction at Planck spacing.")
