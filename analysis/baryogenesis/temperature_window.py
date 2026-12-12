"""Was the early universe hot enough for the arrow-odd matter bonus (form B)?

Form B: L = (1/M*) d_mu(div u) J_B^mu, mu = 6H^2/M* in radiation era.
eta needs mu/T_D = 3.04e-9  ->  M* = 6 H(T_D)^2 / (3.04e-9 T_D)  (estimate).
Effective-theory consistency: M* > T_D (new scale above the temperature).
Ceiling: inflation energy V^(1/4) from r < 0.036 (BICEP/Keck 2021, 95%),
V = (3 pi^2 / 2) A_s r M_red^4, A_s = 2.1e-9; max reheat temperature if all of
V turns into radiation at once: T_max = (30 V / (pi^2 g*))^(1/4).
"""
import math
gs, MPl, Mred, As = 106.75, 1.221e19, 2.435e18, 2.1e-9
H = lambda T: 1.66*math.sqrt(gs)*T**2/MPl
need = 3.04e-9
V = 1.5*math.pi**2*As*0.036*Mred**4
Vq = V**0.25
Tmax = (30*V/(math.pi**2*gs))**0.25
Hinf = math.sqrt(V/3)/Mred
k = 6*(1.66*math.sqrt(gs)/MPl)**2/need          # M* = k T_D^3
Tmin = 1/math.sqrt(k)                            # M* = T_D
print(f"inflation scale V^1/4 < {Vq:.2e} GeV, H_inf < {Hinf:.2e} GeV, max reheat T < {Tmax:.2e} GeV")
print(f"form B: M* = {k:.3e} * T_D^3 ; consistency M* > T_D needs T_D > {Tmin:.2e} GeV")
print(f"allowed window for T_D: {Tmin:.1e} to {Tmax:.1e} GeV (factor {Tmax/Tmin:.0f})")
for TD in [Tmin, 1e14, 1e15, Tmax]:
    print(f"  T_D={TD:.2e}: M*={k*TD**3:.2e} GeV = {k*TD**3/Mred:.2e} M_red")
print("form A (mu = 3cH, c dimensionless): c = 7.2e8 GeV / T_D, works at any T_D;"
      " c <= 1 needs T_D >= 7.2e8 GeV, but it is even in u (blind to the arrow).")
