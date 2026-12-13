"""
03  Dark energy from the birth rule: which branches survive?  (part c)

Three branches, each with its own number check.

A. Everpresent Lambda (Phase 9b lead; Sorkin, Ahmed-Dodelson-Greene-Sorkin 2004).
   Lambda ~ (l_P / l)^2 / sqrt(V): the right size today if blocks are 10-30 Planck lengths.
   Published breaks found in this phase's literature check:
     * Barrow 2007 (gr-qc/0612128): Lambda that fluctuates independently in causally separate
       patches imprints CMB temperature differences ~ alpha. CMB isotropy needs alpha < ~1e-5.
     * Zuntz 2008 (arXiv:0711.2904): full CMB calculation, alpha < 1e-6 to 1e-7.
     * Late-time acceleration needs alpha ~ 1e-2.
     * Das, Nasiri, Yazdi 2023 (arXiv:2307.13743): Model 1 fits supernovae for a few seeds but not
       the CMB, even with Lambda suppressed at last scattering.
   So the simple lead fails by 3 to 5 orders of magnitude in alpha unless the fluctuation is shared
   by the whole universe at once, which needs a non-local birth rule.  [published]

B. One block size for both jobs. If births also seed the early ripples (04), CMB tensor limits need
   blocks larger than ~800-3000 Planck lengths. Sorkin's Lambda scales as x^-2, so today's Lambda
   comes out too small by (x / 20)^2.  [estimate]

C. Accumulated non-conservation (Josset, Perez, Sudarsky, PRL 118, 021102, 2017; Perez, Sudarsky,
   PRL 122, 221302, 2019). If births break energy conservation very slightly, unimodular gravity
   turns the total lost energy into a Lambda that is fixed once the universe cools. It is small
   early by construction (constant after it forms, while matter and radiation were far denser).
   Its size goes as T^(4+n) / M_P^n for a violation rate scaling with the n-th power of energy
   over Planck energy; we solve for the temperature where it must switch off.  [estimate; published]
   Tension with part (a): exact conservation protects the arrow; a violation of order
   rho_Lambda / rho_total at formation (~1e-30 or less) is far too small to matter for the arrow.
   [estimate]

D. Swerve-sourced Lambda (sideways kicks feed Lambda): energy has to come from matter, about
   3 GeV per proton over cosmic history, which would have heated gas visibly. Ruled out (Phase 9b
   numbers).  [estimate]
"""
import numpy as np

M_P_red = 2.435e18          # GeV, reduced Planck mass
rho_L = (2.24e-12) ** 4     # GeV^4, today's dark energy density (2.24 meV)^4

print("A. Everpresent Lambda vs CMB isotropy  [published]")
for name, lim in (("Barrow 2007", 1e-5), ("Zuntz 2008, zero velocity", 1e-6), ("Zuntz 2008, zero shear", 1e-7)):
    print(f"   {name:28s} alpha < {lim:.0e}; needed ~1e-2: short by {1e-2/lim:.0e}")

print("\nB. Block size from ripples vs block size from Lambda  [estimate]")
for x in (773, 2974):
    print(f"   blocks of {x} Planck lengths: Sorkin Lambda too small by (x/20)^2 = {(x/20)**2:.1e}"
          f"  (range {(x/30)**2:.1e} to {(x/10)**2:.1e})")

print("\nC. Accumulated non-conservation: switch-off temperature that gives today's Lambda  [estimate]")
for nexp in (2, 3, 4):
    T = (rho_L * M_P_red ** nexp) ** (1.0 / (4 + nexp))
    unit = "MeV" if T < 1 else ("GeV" if T < 1e3 else "TeV")
    val = T * 1e3 if T < 1 else (T if T < 1e3 else T / 1e3)
    frac = rho_L / (np.pi ** 2 / 30 * 100 * T ** 4)
    print(f"   n = {nexp}: T = {val:.3g} {unit}; Lambda / radiation at that time ~ {frac:.1e}")
print("   Sign: energy lost from matter makes Lambda grow (positive); energy gained makes it negative.")
print("   Whether births lose or gain energy is not fixed by anything in our model yet.  [model choice]")

print("\nD. Swerve-sourced Lambda  [estimate]")
nb = 0.25                                              # protons per m^3 today
rhoL_m3 = 0.685 * 8.5e-27 * (3e8) ** 2 / 1.602e-10     # GeV per m^3
print(f"   dark energy per proton today ~ {rhoL_m3/nb:.1f} GeV, vs proton rest energy 0.94 GeV: heating ruled out")
