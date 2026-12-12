"""Ali's egg rewind as a Z-shaped worldline (new ideas, item 1).

Labels: [Lean] proven in proofs/lean/ZTurn.lean, [exact] algebra checked here,
[estimate] order of magnitude.
"""
import sympy as sp

print("== 1. Corner cost [exact, also Lean: corner_costs_two_masses] ==")
# Units c = 1, mass m = 1. Two future-pointing unit 4-velocities with rapidities a, b
# along x and relative angle th in the x-y plane.
a, b, th = sp.symbols('a b theta', real=True)
p = sp.Matrix([sp.cosh(a), sp.sinh(a), 0, 0])
q = sp.Matrix([sp.cosh(b), sp.sinh(b)*sp.cos(th), sp.sinh(b)*sp.sin(th), 0])
eta = sp.diag(-1, 1, 1, 1)
M2 = sp.simplify(-((p+q).T*eta*(p+q))[0])
print("invariant mass^2 of corner radiation / m^2 =", M2)
print("at a=b=0:", M2.subs({a: 0, b: 0}), " -> minimum 4, i.e. M >= 2 m")
# numeric scan for the minimum
import random
mn = min(float(M2.subs({a: random.uniform(-5, 5), b: random.uniform(-5, 5),
                        th: random.uniform(0, 6.3)})) for _ in range(2000))
print("min over 2000 random samples:", round(mn, 6))

print("\n== 2. What that costs for an egg [exact arithmetic] ==")
c = 2.998e8
m_egg = 0.060          # kg, a typical hen's egg
E = 2*m_egg*c**2
TNT_Mt = 4.184e15
print(f"2 m c^2 = {E:.3e} J = {E/TNT_Mt:.2f} Mt TNT (borrowed at the first corner,")
print("returned as gamma rays and pions at the second corner)")
for name, m in [("electron", 9.109e-31), ("proton", 1.673e-27)]:
    print(f"  {name}: 2 m c^2 = {2*m*c**2/1.602e-13:.3f} MeV  (routine in particle accelerators)")

print("\n== 3. Chance that the corner makes an intact egg, not a hot plasma [estimate] ==")
# The corner radiation has energy ~2 m c^2 packed into egg-sized volume:
V = 6e-5                # m^3
a_rad = 7.566e-16       # J m^-3 K^-4
T = (E/V/a_rad)**0.25
S_rad = (4/3)*E/T       # J/K, entropy of that radiation
S_egg = 233.0           # J/K, ~60 g of water near room temperature (70 J/mol/K x 3.3 mol)
kB = 1.381e-23
print(f"radiation temperature ~ {T:.2e} K; entropy ~ {S_rad:.2e} J/K")
print(f"egg + anti-egg entropy ~ {2*S_egg:.0f} J/K")
print(f"chance of ordered egg pair ~ exp(-{(S_rad-2*S_egg)/kB:.1e})")
print("(the second law, applied at the creation corner)")

print("\n== 4. A 'Z' measured against the time field u, not the metric [model] ==")
print("If the worldline stays future-pointing in the metric and only u flips across a")
print("seam, the egg's tag sign(-u.v) turns without any corner. Earlier result 3: only")
print("couplings odd in u can notice, bounded <= 1.5e-22 eV (Heckel et al. 2008).")
print("So this version of the Z is free but invisible: nothing about the egg changes.")
