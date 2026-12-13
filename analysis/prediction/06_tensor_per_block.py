"""
06  The tensor in each block: what the data say about its details.

Phase 7 found gravity works only if each block carries a full symmetric tensor (10 numbers
in 3+1). Fork: does the block-to-block rule respect the tensor's gauge symmetry (relabeling
of positions, i.e. general covariance), or not?

  A. Count the propagating modes in each case (Lean `extra_modes`, `gauge_removes`).  [Lean + exact]
  B. Without the gauge symmetry the extra modes give the graviton a mass and extra
     polarizations. Natural size vs gravitational-wave bounds.  [estimate + published]
  C. Light bending in the no-gauge case (van Dam-Veltman-Zakharov).  [exact + published]
  D. Regular vs random blocks.  [exact argument]
"""
import numpy as np

print("A. Modes of a tensor per block in D = 4 spacetime dimensions  [Lean + exact]")
D = 4
comp = D*(D+1)//2; mless = D*(D-3)//2; mive = (D+1)*(D-2)//2
print(f"   components of a symmetric tensor: {comp}")
print(f"   gauge-symmetric rule (general relativity): {mless} wave polarizations (plus and cross)")
print(f"   no gauge symmetry (massive spin-2, Fierz-Pauli 1939): {mive} polarizations, i.e. {mive-mless} extra")
print("   (two vector-like and one scalar-like). Generic rules without even the Fierz-Pauli tuning")
print("   also carry a sixth, negative-energy mode (Boulware-Deser ghost, PRD 6, 3368, 1972).")

print("\nB. Graviton mass: natural size vs data  [estimate + published]")
EP_eV = 1.221e28
mg_bound = 1.27e-23     # eV, LVK GWTC-3 tests of GR, arXiv:2112.06861 (90%)
for name, m in [("mass set by the block size (Planck)", EP_eV), ("mass set by blocks of 1e-27 m", 1.973e-7/1e-27)]:
    print(f"   {name:38s}: m_g ~ {m:.1e} eV vs bound {mg_bound:.2e} eV -> excluded by {np.log10(m/mg_bound):.0f} orders")
print("   Polarization: GW170814 (LVK, PRL 119, 141101, 2017) prefers pure tensor over pure vector by")
print("   ~200:1 and over pure scalar by ~1000:1; GWTC-3 polarization tests find no extra modes.")
print("   So any rule that breaks the gauge symmetry at the block scale is excluded by 43 to 51 orders.")

print("\nC. Light bending without the gauge symmetry  [exact + published]")
# massive spin-2 coupled to T: light bending / Newtonian = (1+gamma_eff)/2 with factor 3/4 vs GR
ratio = 0.75
print(f"   At fixed Newtonian pull, the extra scalar mode cuts light bending to {ratio:.2f} of GR at any small")
print("   mass (van Dam and Veltman, NPB 22, 397, 1970; Zakharov, JETP Lett. 12, 312, 1970).")
print(f"   Cassini: gamma - 1 = (2.1 +/- 2.3)e-5 (Bertotti et al., Nature 425, 374, 2003); a 25% deficit is")
print("   excluded unless a nonlinear screening (Vainshtein) hides it near the Sun.")

print("\nD. Regular grid vs random blocks  [exact argument]")
print("   On random blocks the only data are which block precedes which (no coordinates), so any rule")
print("   written in terms of the order is automatically blind to relabeling: the gauge symmetry comes")
print("   for free. On a regular grid the coordinates are built in and the symmetry must be imposed")
print("   by hand, and it is broken at the grid scale anyway (lattice gravity has no exact")
print("   diffeomorphism symmetry). This is a second reason, after Phase 6's Lorentz test, that the")
print("   random-block version is the one that survives.")
print("\n   Verdict: the per-block tensor must be exactly gauge symmetric. That is a constraint the")
print("   data impose, not a new prediction: with it, the grid gives general relativity's two")
print("   polarizations and massless gravitons, and nothing new to measure.")
