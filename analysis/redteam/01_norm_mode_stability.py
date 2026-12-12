"""
Red-team attack 1: is a time field whose length can change (needed for a flip) stable?

Field: vector u_mu, signature (-,+,+,+), background u^mu = (v,0,0,0) (timelike).
Lagrangian (Einstein-aether kinetic terms, potential instead of a unit constraint):
    L = -c1 d_mu u_nu d^mu u^nu - c2 (d.u)^2 - c3 d_mu u_nu d^nu u^mu - V(u.u)
    V = (lam/4) (u.u + v^2)^2      ->  mass term for the length mode, m^2 = 2 lam v^2
A flip u -> -u needs u.u to leave -v^2, so the length must be free: a unit constraint
(Lagrange multiplier) is not allowed (Lean: TimeFlip.unit_field_cannot_flip).
In flat space the c3 term equals the c2 term after integrating by parts, so c23 = c2 + c3.

We linearize, Fourier transform with d_mu -> i k_mu, k_mu = (-w, 0, 0, k), and read off
each sector's quadratic form a^dagger M a. A healthy mode has positive coefficient of w^2
(positive kinetic energy) and real w for all real k.
Label: exact derivation (symbolic), checked numerically below.
"""
import sympy as sp

w, k, c1, c23, m = sp.symbols('omega k c1 c23 m', real=True)

# Quadratic Lagrangian density in Fourier space, as a Hermitian form in (a0, az) and ax.
# c1 term: -c1 (k^mu k_mu) (a_nu a^nu*) with k^mu k_mu = k^2 - w^2, a.a* = -|a0|^2 + |ai|^2
# c23 term: -c23 |k^mu a_mu|^2 with k^mu a_mu = w a0 + k az
# potential: -(1/2) m^2 |a0|^2
M_long = sp.Matrix([
    [ c1*(k**2 - w**2) - c23*w**2 - m**2/2,  -c23*w*k ],
    [ -c23*w*k,                              -c1*(k**2 - w**2) - c23*k**2 ],
])
M_trans = -c1*(k**2 - w**2)

def report(name, c1v, c23v):
    sub = {c1: c1v, c23: c23v}
    Ml = M_long.subs(sub)
    det = sp.factor(sp.expand(Ml.det()))
    print(f"--- {name}: c1={c1v}, c23={c23v}")
    print("  transverse form:", sp.factor(M_trans.subs(sub)), " -> w^2 = k^2, kinetic sign",
          sp.sign(sp.diff(M_trans.subs(sub), w, 2)/2))
    print("  longitudinal det:", det)
    sols = sp.solve(sp.Eq(det, 0), w**2) if det.has(w) else []
    if not det.has(w):
        print("  det has no w: no propagating longitudinal mode (constraint)")
    for s in sols:
        s = sp.simplify(s)
        print("   w^2 =", s)
    return Ml, det, sols

half = sp.Rational(1, 2)
# Case A: sigma model (standard kinetic term), c1 = 1/2, c23 = 0
MlA, detA, solsA = report("A sigma model", half, 0)
# Kinetic energy of a0 alone (coefficient of w^2 in M[0,0]):
print("  a0 kinetic coefficient:", sp.diff(MlA[0, 0], w, 2)/2, " (negative = ghost)")
print("  length mode: w^2 = k^2 - m^2  -> tachyonic for k < m, and a ghost: tachyonic ghost")

# Case B: Maxwell kinetic term, -1/4 F^2: c1 = 1/2, c3 = -1/2 -> c23 = -1/2
MlB, detB, solsB = report("B Maxwell", half, -half)
print("  a0 kinetic coefficient:", sp.diff(MlB[0, 0], w, 2)/2, " (zero = a0 is not dynamical)")
# Integrate out a0 in the longitudinal sector: M00 a0 + M01 az = 0
a0, az = sp.symbols('a0 az')
L = (sp.Matrix([a0, az]).T * MlB * sp.Matrix([a0, az]))[0]
a0sol = sp.solve(sp.diff(L, a0), a0)[0]
Leff = sp.factor(sp.simplify(L.subs(a0, a0sol)))
print("  effective az Lagrangian after removing a0:", Leff)
coef = sp.factor(sp.simplify(Leff/az**2))
print("  coefficient:", coef)
print("  -> L_eff = w^2 m^2 k^2/... : only w^2 appears, so frequency is 0 (no oscillation),")
print("     and the kinetic sign is + for k < m, - for k > m (negative energy at short scales)")

# Case C: general Einstein-aether coefficients with a potential: scan
import itertools, math
print("--- C scan over (c1, c23) with m = 1, k in (0, 5]:")
bad = 0; total = 0
for c1v, c23v in itertools.product([0.1, 0.5, 1.0, 2.0], [-2.0, -1.0, -0.5, 0.0, 0.5, 1.0]):
    total += 1
    Ml = M_long.subs({c1: c1v, c23: c23v, m: 1})
    sick = []
    for kv in [0.05, 0.5, 0.9, 1.5, 5.0]:
        A = sp.Poly(sp.expand(Ml.det().subs(k, kv)), w)
        roots = sp.Poly(A.as_expr().subs(w, sp.sqrt(sp.Symbol('x'))), sp.Symbol('x')).nroots() if A.degree() > 0 else []
        for r in roots:
            if abs(sp.im(r)) > 1e-9 or sp.re(r) < -1e-12:
                sick.append(('tachyon/complex', kv)); break
        # ghost test: kinetic matrix (coefficient of w^2) must be positive semi-definite
        K = Ml.applyfunc(lambda e: sp.diff(e, w, 2)/2).subs(k, kv)
        ev = [complex(e).real for e in K.eigenvals(multiple=True)]
        if min(ev) < -1e-12:
            sick.append(('ghost', kv))
    if sick:
        bad += 1
    print(f"  c1={c1v:4}, c23={c23v:5}: {'SICK ' + str(sorted(set(s[0] for s in sick))) if sick else 'no ghost, no tachyon'}")
print(f"  {bad}/{total} coefficient choices are sick")
