"""Spherical time-flip bubble with a thin membrane of tension sigma (units c = 1).

Action (Nambu-Goto, flat spacetime, equal vacuum energy on both sides because
the two sides differ only by the direction of time):
    S = -sigma * Integral 4 pi R^2 sqrt(1 - Rdot^2) dt
"""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import gamma

t, sig = sp.symbols('t sigma', positive=True)
R = sp.Function('R')(t)
Rd = R.diff(t)
L = -sig * 4 * sp.pi * R**2 * sp.sqrt(1 - Rd**2)

# Euler-Lagrange equation
EL = sp.simplify(sp.diff(L.diff(Rd), t) - L.diff(R))
Rdd = sp.solve(sp.Eq(EL, 0), R.diff(t, 2))[0]
print("EOM:  R'' =", sp.simplify(Rdd))

# Energy E = Rdot dL/dRdot - L, check it is conserved on the EOM
E = sp.simplify(Rd * L.diff(Rd) - L)
print("Energy E =", E)
dE = sp.simplify(E.diff(t).subs(R.diff(t, 2), Rdd))
print("dE/dt on EOM =", dE)

# Collapse from rest at R0 = 1: Rdot = -sqrt(1 - R^4)
tc_exact = quad(lambda x: 1/np.sqrt(1 - x**4), 0, 1)[0]
lemniscate_half = gamma(0.25)**2 / (4*np.sqrt(2*np.pi))
print(f"collapse time / R0 (integral)   = {tc_exact:.6f}")
print(f"Gamma(1/4)^2/(4 sqrt(2 pi))     = {lemniscate_half:.6f}")

f = sp.lambdify((R, Rd), Rdd.subs(sig, 1))
def rhs(_, y):
    r, v = y
    return [v, f(r, v)]
hit = lambda _, y: y[0] - 1e-4
hit.terminal = True
sol = solve_ivp(rhs, [0, 3], [1.0, 0.0], events=hit, rtol=1e-11, atol=1e-13)
tc_num = sol.t_events[0][0]
r_end, v_end = sol.y_events[0][0]
mask = np.abs(sol.y[1]) < 0.999      # stay away from v = c rounding
E_ratio = (sol.y[0][mask]**2 / np.sqrt(1 - sol.y[1][mask]**2))  # E/(4 pi sigma R0^2)
print(f"collapse time / R0 (ODE)        = {tc_num:.6f}")
print(f"speed at R = 1e-4 R0            = {abs(v_end):.10f} c")
print(f"energy / initial energy, min..max along path = {E_ratio.min():.8f} .. {E_ratio.max():.8f}")

# Unit conversion: tension of (1 MeV)^3 in J/m^2, and energy of a 1 m bubble
hbar_c = 3.16152677e-26     # J m
MeV = 1.602176634e-13       # J
sigma_SI = MeV**3 / hbar_c**2
E1m = 4*np.pi*sigma_SI
print(f"(1 MeV)^3 tension = {sigma_SI:.3e} J/m^2; 1 m bubble = {E1m:.3e} J "
      f"= {E1m/4.184e12:.1f} kt TNT")
