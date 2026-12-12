"""Red-team 7: can the membrane hold a flipped region open? (reversal model)

Model (red-team 5b, Ali kept reversal): line field in the bulk, arrow label eps,
membrane of tension sigma where eps changes. The bulk does not see eps, and
matter sees it only through odd couplings bounded near 1e-22 eV (result 3).

(i)   Nambu-Goto sphere, zero pressure difference: E = 4 pi sigma R^2 / sqrt(1-Rdot^2)
      conserved; from rest at R0, T_collapse = R0 * int_0^1 dx/sqrt(1-x^4).
(ii)  Constant pressure difference dP: static radius 2 sigma/dP; check stability.
(iii) Israel thin shell, flat inside, Schwarzschild outside:
      sqrt(1+Rdot^2) - sqrt(1-2GM/R+Rdot^2) = 4 pi G sigma R.
(iv)  Energy conditions of S_ab = -sigma h_ab.
(v)   Largest pressure matter can put on the membrane, vs what holding needs.
Run: python3 -P -E 08_membrane_stability.py
"""
import math
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp

c = 2.998e8
G = 6.674e-11
J_per_GeV3_m2 = (1 / 1.97327e-16) ** 2 * 1.602177e-10   # 1 GeV^3 as J/m^2
out = []
P = out.append
P("RED-TEAM 7: membrane stability in the reversal model")
P("")
I, _ = quad(lambda x: 1 / math.sqrt(1 - x ** 4), 0, 1)
P("(i) zero pressure difference [exact]: no static solution;")
P("    collapse time = %.4f R0/c (1 m: %.2f ns)" % (I, I / c * 1e9))
# numerical cross-check of the ODE R'' = -2(1-R'^2)/R
def rhs(t, y):
    R, V = y
    return [V, -2 * (1 - V * V) / R]
ev = lambda t, y: y[0] - 1e-4
ev.terminal = True
sol = solve_ivp(rhs, [0, 2], [1.0, 0.0], events=ev, rtol=1e-11, atol=1e-13)
P("    ODE check (R'' = -2(1-R'^2)/R): R reaches 1e-4 R0 at t = %.4f R0/c" % sol.t_events[0][0])
P("")
R, s, dP = sp.symbols('R sigma dP', positive=True)
U = 4 * sp.pi * s * R ** 2 - sp.Rational(4, 3) * sp.pi * dP * R ** 3
Rs = sp.solve(sp.diff(U, R), R)
curv = sp.simplify(sp.diff(U, R, 2).subs(R, Rs[0]))
P("(ii) constant pressure difference dP [exact]: static energy 4 pi sigma R^2 - (4/3) pi dP R^3")
P("     static radius R = %s, second derivative there = %s < 0" % (Rs[0], curv))
P("     -> a maximum: the bubble either collapses or runs away. Unstable.")
P("     Only a pressure that rises as the bubble shrinks (gas trapped inside)")
P("     could give a stable bubble, and that needs the membrane to hold matter in.")
P("")
sig_cap = 2.1e-9 * J_per_GeV3_m2      # CMB cap from red-team 6, J/m^2
M = 4 * math.pi * sig_cap * 1.0 ** 2 / c ** 2
P("(iii) gravity [exact equation, numbers estimate]: at the CMB cap sigma = %.1e J/m^2," % sig_cap)
P("      a 1 m bubble has 2GM/(R c^2) = %.1e, so the flat-space result holds;" % (2 * G * M / c ** 2))
P("      it becomes a black hole only above R = c^4/(8 pi G sigma) = %.1e m." % (c ** 4 / (8 * math.pi * G * sig_cap)))
P("")
P("(iv) energy conditions of S_ab = -sigma h_ab (surface energy sigma, surface")
P("     pressures -sigma) [exact]: weak sigma >= 0 holds, null sigma - sigma = 0 holds,")
P("     strong sigma + 2(-sigma) = -sigma fails. Same as every domain wall")
P("     (repulsive gravity, Vilenkin, Ipser-Sikivie); no exotic matter needed.")
P("")
n_water = 3.3e29         # electrons per m^3 in water (also ~ nucleons/2)
g_odd = 1e-22 * 1.602e-19 # J per particle, odd-coupling bound
P_max = n_water * g_odd
need = 2 * sig_cap / 1.0
P("(v) largest push matter can give the membrane [estimate]: n x (odd coupling)")
P("    = %.1e m^-3 x 1e-22 eV = %.1e Pa (water density)" % (n_water, P_max))
P("    holding a 1 m bubble at the CMB-cap tension needs 2 sigma/R = %.1e Pa" % need)
P("    gap: %.0f orders of magnitude" % math.log10(need / P_max))
sig_hold = P_max * 1.0 / 2
sig_hold_GeV3 = sig_hold / J_per_GeV3_m2
P("    tension that matter could hold: sigma <= %.1e J/m^2 = (%.1e eV)^3" % (sig_hold, sig_hold_GeV3 ** (1 / 3) * 1e9))
P("    that is below room temperature (0.025 eV), where such walls form by")
P("    themselves everywhere, so the arrow would be scrambled at room temperature.")
P("    And by (ii) the held bubble would still be unstable.")
P("")
P("VERDICT: the membrane is a consistent object (energy conditions as for any")
P("domain wall; gravity negligible at lab scale). But a flipped region cannot")
P("be held open: nothing in the model pushes back, so it collapses in about")
P("1.31 light-crossing times (4.4 ns for 1 m) and releases sigma x area as a")
P("burst. Reversal survives only as a brief event, unless a new force on the")
P("membrane is postulated.")
text = "\n".join(out)
print(text)
open(__file__.replace('.py', '_output.txt'), 'w').write(text + "\n")
