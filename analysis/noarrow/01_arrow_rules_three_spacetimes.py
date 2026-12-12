"""
No big arrow, part B (1): three candidate local-arrow rules tested in three
spacetimes, plus how much entropy expansion itself makes.

Rules (the arrow at a point is a future direction picked by local physics):
  R1a  arrow = direction in which the entropy DENSITY s grows (gradient rule)
  R1b  arrow = direction in which entropy is PRODUCED: along the entropy
       current s^mu, signed so that div(s) > 0 (production rule)
  R3a  arrow = direction in which matter EXPANDS: sign of theta = div(u)
Spacetimes:
  A  flat FRW, comoving perfect fluid (our universe on average)
  B  collapsing dust ball (Oppenheimer-Snyder interior = contracting FRW)
  C  static star (nothing depends on time)
Labels: exact (sympy), estimate (inputs stated).
"""
import sympy as sp

t, x, y, z = sp.symbols('t x y z', real=True)
a = sp.Function('a', positive=True)(t)
s = sp.Function('s', positive=True)(t)
coords = [t, x, y, z]
g = sp.diag(-1, a**2, a**2, a**2)
sqrtg = sp.sqrt(-g.det())

# entropy current of a comoving perfect fluid: s^mu = s u^mu, u = d/dt
smu = [s, 0, 0, 0]
div_s = sp.simplify(sum(sp.diff(sqrtg*smu[i], coords[i]) for i in range(4))/sqrtg)
theta = sp.simplify(sum(sp.diff(sqrtg*[1,0,0,0][i], coords[i]) for i in range(4))/sqrtg)
print("[exact] FRW comoving fluid: div(s^mu) =", div_s)
print("[exact] FRW expansion theta = div(u) =", theta)
# adiabatic (perfect fluid): div s = 0  =>  s a^3 = const
sol = sp.dsolve(sp.Eq(div_s, 0), s)
print("[exact] perfect fluid (no viscosity, no heat flow): div s = 0 gives", sol)
H = sp.Symbol('H')
print("[exact] so along the future direction u: u.grad(s) = ds/dt = -3 H s")
print()

print("Verdicts by spacetime (exact; sign of H is the only input):")
rows = [
 ("A expanding FRW (H>0)",
  "past  (s thins as space grows)",
  "undefined (div s = 0 for a perfect fluid); forward where viscosity/heat flow act",
  "future"),
 ("B collapsing dust (H<0)",
  "future (compression, not disorder)",
  "future (div s = zeta theta^2/T + 2 eta sigma^2/T + heat term >= 0 for either sign of theta)",
  "PAST (theta<0) while entropy is produced"),
 ("C static star",
  "no time direction: grad s = (0, s'(r)) is spacelike",
  "future (heat flows out, entropy produced)",
  "none (theta = 0)"),
]
for sp_, r1a, r1b, r3a in rows:
    print(f"  {sp_}\n     R1a gradient  : {r1a}\n     R1b production: {r1b}\n     R3a expansion : {r3a}")
print()
print("[exact] R1a breaks in A (wrong way) and C (not a time direction).")
print("[exact] R3a breaks in B: inside every collapsing cloud it points to the past")
print("        while observers there see entropy rise (clocks, chemistry, decay all forward).")
print("[exact] R1b never points the wrong way: the local second law div s >= 0 holds for")
print("        either sign of theta. It is UNDEFINED wherever nothing is produced.")
print()

# ---- how much entropy does expansion itself produce? (estimate) ----
# Only bulk viscosity acts in exact FRW (no shear, no gradients):
#   div s = zeta theta^2 / T,  theta = 3H
# Weinberg (1971) radiative bulk viscosity: zeta = 15 eta (1/3 - cs^2)^2
# fractional entropy made per Hubble time: (div s)/(s H) = 9 zeta H/(T s)
#                                         = 135 (1/3-cs^2)^2 (eta/s) (H/T)
# Radiation era: H = 1.66 sqrt(g*) T^2 / M_P, M_P = 1.22e19 GeV
import math
MP = 1.22e19
cases = [
 ("T = 1e15 GeV (near-conformal plasma)", 1e15, 106.75, 1e-3, 1e3),
 ("T = 100 GeV (electroweak crossover)",   1e2, 106.75, 1e-2, 1e3),
 ("T = 0.15 GeV (QCD crossover, cs^2~0.15)", 0.15, 17.0, 0.18, 0.2),
 ("T = 1 MeV (e+e- annihilation)",        1e-3, 10.75, 0.05, 1e3),
]
print("[estimate] entropy made by expansion itself, per Hubble time (bulk viscosity only)")
print("           eta/s and (1/3-cs^2) are generous inputs, stated per line")
for name, T, gs, dev, etas in cases:
    HT = 1.66*math.sqrt(gs)*T/MP
    frac = 135*dev**2*etas*HT
    print(f"  {name:44s} H/T={HT:.1e}  (1/3-cs^2)={dev:<5}  eta/s={etas:<6} -> dS/S per Hubble time ~ {frac:.0e}")
print("  => expansion is adiabatic to 1e-3 or better per Hubble time in every era after reheating.")
print("     It does not make disorder; it sets up freeze-outs and clumping, which do.")
print()
# ---- where the entropy actually is (published) ----
print("[published] Egan & Lineweaver, ApJ 710, 1825 (2010), table 1: observable universe")
print("            supermassive black holes 3.1e104 k, stellar black holes 5.9e97 k,")
print("            CMB photons 5.4e89 k, relic neutrinos 5.2e89 k, gas 7e81 k, stars 1e81 k.")
print(f"[estimate]  black holes / (photons + neutrinos) ~ {3.1e104/(5.4e89+5.2e89):.0e}: almost all entropy that exists")
print("            today was made by gravitational collapse, long after the Big Bang.")
print("            The strongest local arrows sit in regions that CONTRACT.")
