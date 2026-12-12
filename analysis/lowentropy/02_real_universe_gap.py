"""
02  The gap in the real universe: three ways to count the maximum entropy.

The toy (script 01) counts the maximum as (number of blocks) x (states per block).
For the real universe the answer depends on what you allow to count:

  1. Volume law: one Planck-size block per Planck volume, ~1 nat each (Ali's grid
     taken literally, blocks of fixed physical size, new blocks born as space grows).
  2. Holographic (Frautschi 1982, Davies 1988, Bousso 1999): the most entropy that fits
     inside the Hubble horizon is its area in Planck units over 4.
  3. Penrose (1979, 1989): follow a FIXED patch of matter (the matter in today's Hubble
     sphere). Its most entropy is a black hole of that mass, which never changes.

Actual entropy: photons + neutrinos (s0 = 2891 per cm^3 today, scaling as (1+z)^3), plus
today's black holes (~3e104 in the observable universe, Egan and Lineweaver 2010).
Cosmology: flat LCDM, H0 = 67.7, Om = 0.31, Or = 9.1e-5, OL = 0.69.  Changes in the number
of particle species (g*) are ignored: they shift the early numbers by at most a factor ~5.
All numbers are estimates from published inputs.
"""
import numpy as np

c, G, hbar = 2.998e8, 6.674e-11, 1.055e-34
lp = np.sqrt(hbar * G / c**3)
H0 = 67.7e3 / 3.086e22
Om, Orad, OL = 0.31, 9.1e-5, 0.69
s0 = 2891.0e6            # per m^3 (photons + neutrinos), in units of k
T0 = 2.725               # K
TP = 1.417e32            # Planck temperature, K
rho_c = 3 * H0**2 / (8 * np.pi * G)

def H(z):
    return H0 * np.sqrt(Orad * (1 + z)**4 + Om * (1 + z)**3 + OL)

R0 = c / H0
V0 = 4 / 3 * np.pi * R0**3
M_patch = Om * rho_c * V0
S_penrose = 4 * np.pi * G * M_patch**2 / (hbar * c)

print("Fixed patch = the matter now inside today's Hubble sphere")
print(f"  its mass {M_patch:.2e} kg; black-hole entropy of that mass (Penrose's maximum) = {S_penrose:.1e}")
print(f"  its radiation entropy (fixed, expansion is adiabatic) = {s0*V0:.1e}")
print(f"  Penrose's ratio actual/max for this patch = {s0*V0/S_penrose:.0e} at every early time  [estimate]\n")

print("  T (K)      z          S in Hubble sphere   holographic max   ratio     | fixed patch: volume-law max   ratio")
for T in (1.4e32, 1e30, 1e27, 1e15, 1e10, 3000, 2.725):
    z = T / T0 - 1
    R = c / H(z)
    S_H = s0 * (1 + z)**3 * 4 / 3 * np.pi * R**3
    S_holo = np.pi * R**2 / lp**2
    a = 1 / (1 + z)
    S_vol = V0 * a**3 / lp**3       # one nat per Planck volume in the fixed patch
    print(f"  {T:9.2e}  {z:9.2e}   {S_H:12.2e}       {S_holo:12.2e}   {S_H/S_holo:8.1e}  |   {S_vol:12.2e}          {s0*V0/S_vol:8.1e}")

print("\nReadings  [estimate + published]")
print("  * Holographic count: at the Planck temperature the Hubble sphere is FULL (ratio ~1).")
print("    The ratio falls roughly like T / T_Planck: the room grew, the contents did not keep up.")
print("    This is exactly Ali's 'start small, the room grows' picture, and it is Frautschi 1982.")
print("  * Volume-law count of a fixed patch: also ~1 at the Planck temperature (one nat per Planck")
print("    volume), then the ratio falls as a^-3. Same message, but this count overshoots the")
print("    holographic bound by up to ~1e61 today, as Phase 6 found; it cannot be the true maximum.")
print("  * Penrose's count: the maximum is fixed by the patch's mass. The start was special by")
print("    ~1e-33 already at the Planck time. Growth of space does nothing to this ratio.")

# the de Sitter future
RL = c / (H0 * np.sqrt(OL))
print(f"\nFuture: the horizon stops growing. de Sitter horizon radius {RL:.2e} m, its entropy {np.pi*RL**2/lp**2:.1e}")
print(f"  (today's Hubble-sphere holographic max {np.pi*R0**2/lp**2:.1e}; black holes today ~3e104, Egan-Lineweaver 2010)")
print("  For any one observer the room stops growing, so the arrow is NOT renewed forever, as Phase 6 (e)")
print("  suggested; it runs down over the black-hole evaporation time (~1e100 years for the largest).")
print("  [estimate + published: Gibbons and Hawking 1977, Dyson-Kleban-Susskind 2002]")
