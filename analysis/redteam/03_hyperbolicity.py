"""
Red-team 3: does the Maxwell-form time field predict a unique future (well-posed evolution)?

L = -(1/4) F^2 - V(A.A), signature (-,+,+,+). Field equations:
    d_mu F^{mu nu} = 2 V'(A.A) A^nu
Taking the divergence gives the constraint d_nu (V' A^nu) = 0, i.e.
    V' (d.A) + 2 V'' A^mu A^rho d_rho A_mu = 0.
Substituting d.A back makes the system second order in every component, with principal part
    box A^nu + d^nu [ (2V''/V') A^mu A^rho d_rho A_mu ].
We compute the characteristic determinant of that principal symbol with sympy, then test
when the characteristic cone is Lorentzian (hyperbolic: a unique future exists) or not
(elliptic: short-wavelength modes grow arbitrarily fast, no unique future).
Same pathology reported by Clough, Helfer, Witek, Berti, PRL 129, 151102 (2022) and
Coates, Ramazanoglu, PRL 129, 151103 (2022).
Label: exact (symbolic), quartic case evaluated numerically.
"""
import sympy as sp

xi = sp.symbols('xi0:4', real=True)
A = sp.symbols('A0:4', real=True)          # contravariant A^mu
c = sp.symbols('c', real=True)             # c = 2 V''/V'
eta = sp.diag(-1, 1, 1, 1)
xi_up = [sum(eta[m, n]*xi[n] for n in range(4)) for m in range(4)]
A_dn = [sum(eta[m, n]*A[n] for n in range(4)) for m in range(4)]
xi2 = sum(xi[m]*xi_up[m] for m in range(4))
Axi = sum(A[m]*xi[m] for m in range(4))     # A^mu xi_mu

# principal symbol acting on A_mu (lower): P^nu_mu = -xi^2 delta^nu_mu - c xi^nu A_mu (A.xi)
P = sp.Matrix(4, 4, lambda n, m: -xi2*(1 if n == m else 0) - c*xi_up[n]*A_dn[m]*Axi)
det = sp.factor(P.det())
print("characteristic determinant:", det)
print("-> cone: xi^2 + c (A.xi)^2 = 0, effective inverse metric g^{mu nu} + c A^mu A^nu")

# In the rest frame of A: A = (a0, 0, 0, 0). Effective metric diag(-1 + c a0^2, 1, 1, 1).
a0, lam, v = sp.symbols('a0 lam v', positive=True)
x = -a0**2
Vq = lam/4*(sp.Symbol('X') + v**2)**2
Vp = sp.diff(Vq, 'X'); Vpp = sp.diff(Vq, 'X', 2)
cq = sp.simplify((2*Vpp/Vp).subs('X', x))
g00 = sp.factor(sp.simplify(-1 + cq*a0**2))
print("quartic potential: c =", cq, " effective g^00 =", g00)
print("hyperbolic iff g^00 < 0, i.e. (v^2 - 3 a0^2)/(v^2 - a0^2) > 0: |a0| < v/sqrt(3) or |a0| > v")

# Same criterion written with W(a0) = V(-a0^2): Lorentzian iff W'(a0) * W''(a0) > 0  (a0 > 0)
W = Vq.subs('X', x)
Wp, Wpp = sp.diff(W, a0), sp.diff(W, a0, 2)
print("check: g^00 equals -a0 W''/W' :", sp.simplify(g00 - (-a0*Wpp/Wp)) == 0)

import numpy as np
f = sp.lambdify(a0, g00.subs({lam: 1, v: 1}))
print("\nquartic, v = 1: field length |a0| vs evolution type")
for val in [0.2, 0.5, 0.57, 0.58, 0.7, 0.9, 0.99, 1.01, 1.5]:
    print(f"  |a0| = {val:4.2f}: g^00 = {f(val):+9.3f} -> {'hyperbolic' if f(val) < 0 else 'ELLIPTIC (no unique future)'}")
print("elliptic band: v/sqrt(3) < |a0| < v = (0.5774, 1). A flip takes |a0| from v to 0, so it crosses it.")
print("At |a0| = v exactly V' = 0 and c is infinite: the vacuum sits on the edge of the band.")
