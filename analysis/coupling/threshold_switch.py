"""Where does a 'strong disturbance' switch turn on for a flipped bubble?

Model: bubble of radius R, wall thickness delta. Across the wall u^0 goes from
-1 (flipped, inside) to +1 (outside):  u0 = tanh((r-R)/delta),
u_r = sech((r-R)/delta)  (passes through spacelike at the wall, as the seam
theorem requires). Disturbance X = (du0/dr)^2 + (du_r/dr)^2, in units 1/delta^2.
Switch: matter couples to the arrow where X > X_th.
Even scalars of (u, grad u) are identical for u and -u (FlipBlindness.lean,
bilinear case on the pair (u, grad u)), so the deep interior has X = 0, same as outside.
"""
import numpy as np
R, delta = 1.0, 1e-3
r = np.linspace(0, 2*R, 2_000_001)
z = (r-R)/delta
u0, ur = np.tanh(z), 1/np.cosh(np.clip(z,-700,700))
du0 = np.gradient(u0, r); dur = np.gradient(ur, r)
X = (du0**2 + dur**2) * delta**2           # dimensionless
w = 4*np.pi*r**2
V_in = 4/3*np.pi*R**3
print("max X (units 1/delta^2):", X.max().round(4))
print("X at r=R/2 (interior):", X[np.searchsorted(r, R/2)])
for th in [0.01, 0.1, 0.5]:
    on = X > th
    V_on = np.trapezoid(w*on, r)
    print(f"threshold {th}: switched-on volume / bubble volume = {V_on/V_in:.3e}"
          f"  (analytic ~ 3*width/R)")

print("\n--- Critical size (exploratory) ---")
c = 299792458.0; J_per_MeV = 1.602176634e-13; fm = 1e-15
hbar_c = 197.3269804  # MeV fm
sig_nuc = 1.0*J_per_MeV/fm**2                    # ~1 MeV/fm^2
sig_1MeV = (1.0)**3 / hbar_c**2 * J_per_MeV/fm**2 # (1 MeV)^3 in natural units -> J/m^2
for name, sig in [("nuclear ~1 MeV/fm^2", sig_nuc), ("(1 MeV)^3", sig_1MeV)]:
    for rho_name, rho in [("water", 1000.0), ("nuclear matter", 2.3e17)]:
        Rstar = 3*sig/(rho*c**2)
        print(f"sigma {name} ({sig:.2e} J/m^2), {rho_name}: R* = {Rstar:.3e} m;"
              f" wall/rest energy at 1 m = {3*sig/(rho*c**2*1.0):.3e}")
G = 6.674e-11
print("wall avoids being a black hole while R <", f"{c**4/(8*np.pi*G*sig_nuc):.2e} m (nuclear sigma)")
