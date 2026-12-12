"""Teleport and time travel as Ali defines them (new ideas, items 3 and 4).

Teleport: travel where the time arrow is zero (u . v = 0), covering distance in no time.
Time travel: time component negative (or zero) relative to the arrow.
"""
import sympy as sp

print("== T1. Where is u . v = 0 possible? [Lean, earlier: ThreeModes, CurvedSeam] ==")
print("For timelike u, every timelike or light-like v has u.v != 0. So the zero-time")
print("zone exists only where u is not timelike, i.e. inside the seam.")
print("  Jump version (the surviving model): u jumps u -> -u, never passes through a")
print("    non-timelike value, so the zone has zero thickness. Nothing fits inside.")
print("  Smooth version: the zone has thickness, but red-team 3 (FlipIllPosed.lean) shows")
print("    the field equations stop predicting a unique future there.")

print("\n== T2. Even inside such a zone, matter's speed limit is set by the metric [exact] ==")
t, x = sp.symbols('t x', real=True)
v = sp.Matrix([1, sp.Rational(1, 2)])          # matter moving at c/2, timelike in the metric
eta = sp.diag(-1, 1)
u_space = sp.Matrix([0, 1])                   # u spacelike inside a thick seam
print("metric norm of v:", (v.T*eta*v)[0], "(negative: still slower than light)")
print("u.v with spacelike u:", (u_space.T*eta*v)[0], "(nonzero here; zero for v at rest:)")
print("u.v for v at rest:", (u_space.T*eta*sp.Matrix([1, 0]))[0])
print("So 'zero time against u' happens for an object sitting still. It is a label,")
print("not a speed. Moving faster needs matter to feel a different light cone.")

print("\n== T3. If matter did feel a u-dependent light cone [model choice] ==")
s = sp.symbols('s', positive=True)            # local speed limit in units of c
geff = eta + (1 - s**2)*sp.Matrix([[1, 0], [0, 0]])   # u = (1,0) frame; g + (1-s^2) u u
w = sp.Matrix([1, s])
print("effective norm of a path at speed s:", sp.simplify((w.T*geff*w)[0]), "-> on the new cone")
print("'Time zero' = s -> infinity (instant travel). Bounds: a matter speed limit")
print("different from light is excluded to high precision in the bulk (Lorentz tests),")
print("so s != 1 only inside a seam, and the seam must already lie along the whole route.")
print("Building a seam tube from A to B outside goes no faster than light, so the first")
print("trip is not shortened (only later trips through the finished tube).")

print("\n== T4. Causality of faster-than-light travel in a preferred-time theory [exact logic] ==")
print("If every fast signal moves forward in one global field time T, no loop closes.")
print("Einstein-aether cones depend on u u (red-team 5: functions of U = u u), so a flip")
print("u -> -u leaves every cone unchanged: no paradox from flips (condition: the field")
print("has a global time, i.e. no twist; universal horizons, Barausse-Jacobson-Sotiriou 2011).")
print("But if fast travel followed the SIGNED arrow, a flipped region would send it to")
print("earlier T and, with ordinary fast travel outside, a closed loop forms. So a signed,")
print("arrow-following teleport and flips cannot both exist.")

print("\n== TT. Time travel [exact + published] ==")
print("Time component negative in the metric = a past-pointing worldline = the Z corners")
print("of result 1 (antimatter, >= 2 m c^2 per corner).")
print("Negative only against u = the flip label, which nothing feels (<= 1.5e-22 eV).")
print("Closed loops in time need the metric's light cones to tip over. u flips don't touch")
print("the cones (result 3). Hawking, PRD 46, 603 (1992): causality violation built from an")
print("ordinary (noncompact) start needs the averaged weak energy condition violated on the")
print("Cauchy horizon. The membrane obeys the energy conditions (red-team 7). So no time")
print("machine from this model, unless some new negative-energy matter is added.")
print("Forward time travel (clocks slowing by speed or gravity) is standard and allowed.")
