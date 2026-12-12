"""
05  If block clocks jitter, who could notice?  Sizes against clocks, matter waves and LIGO.

Input: results_clock_noise.json from 02 (fluctuation exponent chi of the block count).
A clock that has run for proper time tau has an intrinsic spread

        delta tau = A x t_e x (tau / t_e)^chi ,

where t_e is the time per counted block (about a Planck time) and A an O(1) amplitude.
Forks for chi:
   0.5   every block ticks on its own (independent Poisson clocks)          [Lean walks_mean_square]
   1/3   the 1+1 value (Baik-Deift-Johansson), also the 'holographic foam' scaling (Ng, van Dam 1994)
   0.18  the expected 3+1 value (directed polymers with 3 transverse directions, Monthus-Garel 2006)
   chi_4 what 02 measured in 3+1 (upper bound if the spread has not started to grow)

Observables (estimate):
  A. Optical atomic clocks: fractional instability ~1e-18 at 1e4 s (e.g. Oelker et al., Nat.
     Photon. 13, 714, 2019; BACON, Nature 591, 564, 2021).
  B. Matter-wave interferometers: two arms that do not share their blocks (02 B) pick up a random
     phase (m c^2 / hbar) x sqrt(2) delta tau, which washes out the fringes by exp(-phase^2/2).
       Kovachy et al., Nature 528, 530 (2015): Rb-87, 2.08 s, arms 54 cm apart.
       Pedalino et al., Nature (2026), arXiv:2507.21211: sodium clusters ~172 kDa, ~0.98 m between
       gratings at ~160 m/s (~12 ms), visibility as predicted by quantum mechanics.
  C. LIGO: mirror clocks jitter -> arm length noise c x delta tau over 1/f; LIGO reaches about
     4e-20 m/sqrt(Hz) near 100 Hz (Advanced LIGO design, CQG 32, 074001, 2015).
"""
import json, numpy as np, os
here = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(here, "results_clock_noise.json")))
tP = 5.391e-44
fit4 = R["fits"]["d4"]
chi4, err4 = fit4["chi"], fit4["chi_err"]
chi4_up = max(chi4, 0) + 2*err4
amu_rad_s = 931.494e6*1.602e-19/1.0546e-34      # m c^2 / hbar for 1 atomic mass unit

# time per counted block in 3+1: <L> = m_4 N^(1/4), N = (pi/24) (tau/l)^4 for a diamond of height tau
d4 = np.array(R["d4"], float)
m4 = d4[-1, 1]/d4[-1, 0]**0.25
t_e = tP/(m4*(np.pi/24)**0.25)
A = 1.0
print(f"From 02: 3+1 count spread ~ (mean)^chi with chi = {chi4:.3f} +/- {err4:.3f}  [numerical]")
print(f"   (2-sigma upper value {chi4_up:.2f}; Brightwell-Gregory constant at the largest size m_4 ~ {m4:.2f},")
print(f"   still rising, so one counted block ~ {t_e/tP:.2f} Planck times)  [numerical]")
forks = [("independent clocks, chi = 1/2", 0.5), ("1+1 / foam value, chi = 1/3", 1/3),
         (f"3+1 measured upper value, chi = {chi4_up:.2f}", chi4_up), ("3+1 expected, chi = 0.18", 0.18)]
def dtau(tau, chi): return A*t_e*(tau/t_e)**chi

print("\nA. Optical clocks: fractional spread after 1e4 s vs ~1e-18 measured  [estimate + published]")
for name, chi in forks:
    f = dtau(1e4, chi)/1e4
    print(f"   {name:40s}: {f:.1e}  -> {'visible' if f > 1e-18 else 'invisible'} ({np.log10(1e-18/f):+.0f} orders below)")

print("\nB. Matter-wave interferometers: random phase between arms  [estimate + published]")
exps = [("Kovachy 2015, Rb-87, 2.08 s", 86.909, 2.08), ("Pedalino 2026, Na cluster 172 kDa, ~12 ms", 172e3, 2*0.983/160)]
for ename, mass, tau in exps:
    w = mass*amu_rad_s
    print(f"   {ename}:  m c^2/hbar = {w:.1e} rad/s")
    for name, chi in forks:
        ph = w*np.sqrt(2)*dtau(tau, chi)
        vis = np.exp(-min(ph, 50)**2/2)
        tag = "RULED OUT (fringes would vanish)" if vis < 0.5 else ("marginal" if vis < 0.95 else "invisible")
        print(f"      {name:40s}: phase {ph:.1e} rad, fringe contrast x {vis:.2f}  -> {tag}")
print("   The heavy clusters are the most sensitive: the phase grows with mass, and only weakly")
print("   with time when chi < 1. Arms are far apart compared with the width of a block chain")
print("   (Ibrahim and Bombelli 2026, arXiv:2611.09056: width ~ tau^0.56 l^0.44, about 1e-11 m here),")
print("   so the two arms' counts are independent (checked in 02 B).")
# chi that the cluster experiment just excludes
w = 172e3*amu_rad_s; tau = 2*0.983/160
chis = np.linspace(0.1, 0.5, 4001)
ph = np.array([w*np.sqrt(2)*dtau(tau, c) for c in chis])
chi_star = chis[np.argmax(ph > np.sqrt(2*np.log(2)))]
print(f"   Clusters exclude chi > {chi_star:.3f} (contrast halved), for amplitude A = 1  [estimate]")

print("\nC. LIGO arm noise near 100 Hz  [estimate + published]")
ligo = 4e-20*np.sqrt(100)       # m rms over ~100 Hz band
for name, chi in forks:
    dl = 3e8*dtau(1/100, chi)
    print(f"   {name:40s}: c x delta tau = {dl:.1e} m vs ~{ligo:.0e} m -> {'RULED OUT' if dl > ligo else 'invisible'}")
print("   Independent clocks were also excluded this way by Amelino-Camelia (Nature 398, 216, 1999).")
print("   The Holometer (Chou et al., PRL 117, 111102, 2016) excluded Hogan's transverse 'holographic")
print("   jitter'; the grid's count noise is along time, not sideways, so that bound does not apply.")

print("\nSummary  [estimate]")
print("   * 'Every block ticks on its own' is ruled out by matter waves and LIGO by many orders.")
print("     Ali's light-speed rule (neighbours differ by at most one) is what forbids it.")
print("   * On random blocks in 3+1 the count spread grows so slowly (chi ~ 0.18 or less) that")
print("     every test misses by about six or more orders. The 1+1 value 1/3 would already be")
print("     at the edge of today's heaviest-molecule interferometers.")
print("   * This effect is specific to reading time as the block count. It becomes testable only if")
print("     chi in 3+1 were near 1/3, which neither 02 nor the polymer literature supports.")
json.dump(dict(chi_star=float(chi_star), chi4=chi4, chi4_err=err4), open(os.path.join(here, "results_clock_tests.json"), "w"), indent=1)
