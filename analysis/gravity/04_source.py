"""
04  What slows the count: energy, entropy, or just "stuff"?  (the source fork)

Three candidate sources for "this block counts slower", left free:
  E : all energy in the block (rest mass, motion, heat, binding)     <- Ali's rule
  S : the block's entropy (how many states it can be in)
  R : only the rest mass of the pieces (binding energy does not count)
plus a mixture: pull = energy x (1 + alpha * entropy per nucleon).

Then we ask real materials and real stars which source they obey.
Entropy per nucleon s is in units of Boltzmann's constant.
"""
import numpy as np

R = 8.314
# name, molar mass (g/mol), standard molar entropy at 298 K (J/mol/K), nuclear binding per nucleon (MeV)
mats = {
    "Be": (9.012, 9.50, 6.463),
    "Al": (26.98, 28.30, 8.332),
    "Ti": (47.87, 30.72, 8.723),
    "Cu": (63.55, 33.15, 8.752),
    "Pt": (195.08, 41.63, 7.926),
}
print("Material data: standard molar entropies (CRC/NIST tables), binding energies (AME2020).  [published]")
s = {k: v[1]/R/round(v[0]) for k, v in mats.items()}
for k, v in mats.items():
    print(f"   {k}: entropy {s[k]:.4f} k per nucleon, nuclear binding {v[2]:.3f} MeV per nucleon")

tests = [  # pair, measured eta, 1-sigma
    ("Ti", "Pt", -1.5e-15, 2.7e-15, "MICROSCOPE (Touboul et al., PRL 129, 121102, 2022)"),
    ("Be", "Ti", 0.3e-13, 1.8e-13, "Eot-Wash (Schlamminger et al., PRL 100, 041101, 2008)"),
]
print("\nA. Source = entropy alone (S)")
for a, b, eta, err, ref in tests:
    pred = abs(s[a] - s[b])/(0.5*(s[a] + s[b]))
    print(f"   {a} vs {b}: would fall differently by {pred:.0%}; measured {eta:.1e} +- {err:.1e} ({ref})")
print("   Also: at absolute zero entropy goes to zero (third law), so a cold body would not pull at all,")
print("   yet cold dense stars pull with their full mass (part D). Broken.  [exact + published]")

print("\nB. Mixture: pull = energy x (1 + alpha * s)")
for a, b, eta, err, ref in tests:
    lim = (abs(eta) + 2*err)/abs(s[a] - s[b])
    print(f"   {a} vs {b}: |alpha| < {lim:.0e}  (2 sigma)")
print("   Any entropy share in the source is below about one part in 1e13. Energy is the source.  [published + estimate]")

print("\nC. Source = rest mass only (binding energy does not slow the count)")
mN = 939.0
for a, b, eta, err, ref in tests:
    pred = abs(mats[a][2] - mats[b][2])/mN
    print(f"   {a} vs {b}: binding differs by {pred:.1e} of the mass, so they would fall apart at that level;"
          f" measured {abs(eta)+err:.0e}. Broken by ~{pred/(abs(eta)+2*err):.0e}.")
print("   Active side too: Al and Fe pull with the same strength per unit weight to 4e-12 (Bartlett and")
print("   van Buren, PRL 57, 21, 1986, from the Moon's orbit). Binding energy pulls and is pulled.  [published]")

print("\nD. Stars: a cold dense star vs a hot star")
print("   Sun: about 15-20 k of entropy per nucleon (mostly hot ionized gas). A cold neutron star: well")
print("   below 0.01 k per nucleon. If entropy were the source, neutron stars in binaries would pull")
print("   at least ~1000x weaker than their nucleon count says. The double pulsar's two masses")
print("   (1.338 and 1.249 suns) pass 7 independent relativistic timing tests together, to 1e-4")
print("   (Kramer et al., PRX 11, 041050, 2021). Broken for entropy; fine for energy.  [published + estimate]")

print("\nE. Gravity's own energy (the Nordtvedt test): does a planet's self-binding fall normally?")
print("   For the versions of script 03, eta_N = 4 beta - gamma - 3:")
for name, q, p in [("count only, plain average", 1, 0), ("count only, log average", 0, 0),
                   ("count + spacing, log average", 0, 1)]:
    beta, gamma = 1 - q/2, p
    print(f"     {name:30s}: eta_N = {4*beta - gamma - 3:+.2f}")
print("   Lunar laser ranging: eta_N = (-0.2 +- 1.1)e-4 (Hofmann and Mueller, CQG 35, 035015, 2018).")
print("   Only count + spacing with log averaging passes (eta_N = 0).  [exact + published]")

print("\nVerdict: energy, all of it, is the source; entropy is not, to 1 part in 1e13. This is what")
print("Ali's refined rule said. Entropy can only enter as bookkeeping of states (script 05).")
