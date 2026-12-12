"""Ali's idea: the matter bonus is strong early and fades as the universe settles.
Make it track the time field's expansion K = div(u) (= 3H in the cosmic frame;
note K = -d ln s/dt, the rate at which entropy density thins out).

A: L = c * K * u_mu J_B^mu          -> mu_B = 3 c H       (c dimensionless; even in u)
B: L = (1/M*) d_mu K * J_B^mu       -> mu_B = 3 |Hdot|/M* = 6 H^2/M* in radiation (odd in u)
Gravitational baryogenesis (Davoudiasl et al. 2004): (1/M*^2) d_mu R J^mu,
R = 6(Hdot + 2H^2) = 0 in pure radiation, so it needs w != 1/3.
Same equilibrium formula as before: n_B/s = 0.0285 mu/T_D, need 8.66e-11.
"""
import math
gs, MPl = 106.75, 1.221e19                    # GeV
H = lambda T: 1.66*math.sqrt(gs)*T**2/MPl     # radiation era, GeV
need = 3.04e-9                                # mu/T_D
H0 = 2.133e-42*0.674                          # GeV
Mred = 2.435e18
print("A: c needed so mu = 3cH gives eta; today's bonus mu0 = 3 c H0")
for TD in [131.7, 1e12, 1e15, 1e16]:
    c = need*TD/(3*H(TD))
    print(f"  T_D={TD:.3g} GeV: c={c:.3g}, today mu0={3*c*H0*1e9:.2e} eV (bound 0.01 eV)")
print("B: M* needed so mu = 6H^2/M* gives eta")
for TD in [131.7, 1e12, 1e15, 1e16]:
    Ms = 6*H(TD)**2/(need*TD)
    print(f"  T_D={TD:.3g} GeV: M*={Ms:.3g} GeV = {Ms/Mred:.3g} x reduced Planck mass")
print(f"today, B: mu0 ~ 3 H0^2/M* = {3*H0**2/Mred*1e9:.1e} eV for M* = reduced Planck")
