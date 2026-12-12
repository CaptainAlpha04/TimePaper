"""
No big arrow, tie-in: what a 'time ripple' is when the arrow is local.

If the local arrow is the direction of entropy production, a ripple of the
arrow is a fluctuation of entropy production, and a brief backward ripple is a
stretch where entropy falls. The fluctuation theorem says exactly how often:
    P(Sigma = +A) / P(Sigma = -A) = exp(A)     (Sigma in units of k)
Test: a bead in a moving optical trap (the 2002 experiment of Wang, Sevick,
Mittag, Searles, Evans, PRL 89, 050601), overdamped Langevin, units kT = gamma
= trap stiffness = 1, trap speed v = 1, starting in equilibrium.
Sigma(t) = work done by the trap / kT.
Labels: numerical (simulation), exact (theorem, constants), published.
"""
import numpy as np
rng = np.random.default_rng(3)
n, dt, v = 200000, 0.002, 1.0
x = rng.standard_normal(n)          # equilibrium in trap at 0 (kT/k = 1)
W = np.zeros(n); t = 0.0
print("[numerical] fraction of runs whose arrow points backward (Sigma < 0), and the theorem check")
print("   time   mean Sigma   fraction Sigma<0   ln[P(+A)/P(-A)] / A  (theorem: 1.00)")
for target in [0.05, 0.2, 0.5, 1.0, 2.0, 4.0]:
    while t < target - 1e-12:
        F = -(x - v*t)              # trap force on bead
        W += F*v*dt                 # power delivered by the moving trap: dU/dt = v F
        x += F*dt + np.sqrt(2*dt)*rng.standard_normal(n)
        t += dt
    h, e = np.histogram(W, bins=81, range=(-2, 2))
    c = 0.5*(e[1:]+e[:-1]); ok = (c > 0.1) & (h > 200) & (h[::-1] > 200)
    slope = np.mean(np.log(h[ok]/h[::-1][ok])/c[ok]) if ok.any() else float('nan')
    print(f"  {t:5.2f}   {W.mean():9.3f}   {np.mean(W < 0):15.3f}   {slope:22.2f}")
print("  -> short times: backward ripples are common; long times: they die out as exp(-<Sigma>).")
print("     The theorem holds at every time [numerical check of an exact result].\n")

k = 1.380649e-23
print("[estimate] macroscopic backward ripples (probability ~ exp(-Sigma)):")
for name, S in [("one bead over a short run, as in the 2002 experiment", 1.0),
                ("1 mL of water cooling 1 K toward 299 K room (4.2 J of heat)", 4.2*(1/299-1/300)/k),
                ("a cracked egg (60 g, ~1 J/K made)", 1.0/k)]:
    print(f"   {name:62s} Sigma ~ {S:.1e} k  ->  P(backward) ~ exp(-{S:.1e})")
print()
h = 6.62607015e-34; m4 = 4.002602*1.66053906660e-27
print("[exact] quantized swirls of the local arrow: in a superfluid, matter's flow (its local arrow)")
print(f"        can only swirl in units of h/m. Helium-4: h/m = {h/m4:.3e} m^2/s (measured: Vinen 1961;")
print("        neutron-star superfluids carry ~1e17-1e18 such vortices; glitches are attributed to them).")
print("        These are swirls of matter, quantized by quantum mechanics, not by time itself.")
print()
print("[published] ripples of the clock rate itself = gravitational waves. A sea of them shows up as")
print("        correlated timing noise between pulsars: NANOGrav 15-yr, ApJL 951, L8 (2023), evidence")
print("        for a background with the Hellings-Downs pattern. One graviton alone is undetectable.")
