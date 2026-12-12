"""Red-team 8: does a flipped region reverse, and seal off, what is inside it?

Model: line field, arrow label eps, membrane (red-teams 5b-7). Matter sees eps
only through odd couplings bounded near 1e-22 eV (result 3).

(a) As built: phase picked up by matter inside a 1 m bubble during its life.
(b) Making contents run backward. Two ways:
    b1. matter's laws flip sign inside (evolve with -H): a negative-energy
        sector. Toy: oscillator with +H coupled to one with -H.
    b2. apply time reversal T to the contents once: T is anti-unitary.
(c) Even granting a one-time reversal: retrace window, chaos, moving mirror.
(d) Tightening red-team 6: is the membrane in contact with the hot plasma?
Run: python3 -P -E 09_reversal_contents.py
"""
import math
import numpy as np
from scipy.integrate import solve_ivp

out = []
P = out.append
hbar = 6.582e-16   # eV s
c = 2.998e8
P("RED-TEAM 8: does a flip reverse or isolate the contents?")
P("")
life = 1.311 / c
phase = 1e-22 * life / hbar
P("(a) as built [exact + bound]: matter's laws inside differ from outside only by")
P("    the odd coupling (<= 1e-22 eV). Over a 1 m bubble's life (%.2f ns) that is a" % (life * 1e9))
P("    phase of %.1e rad. Contents keep running forward; nothing is reversed," % phase)
P("    so there is nothing for the membrane to isolate.")
P("")
P("(b1) laws flipped inside (-H) [exact]: toy H = (p1^2+x1^2)/2 - (p2^2+x2^2)/2 + lam x1 x2")
P("     gives x1'' = -x1 - lam x2, x2'' = -x2 + lam x1, so omega^2 = 1 -/+ i lam:")
for lam in [1e-3, 1e-2, 1e-1]:
    w = np.sqrt(1 - 1j * lam)
    rate_exact = abs(w.imag)
    def f(t, y):
        x1, v1, x2, v2 = y
        return [v1, -x1 - lam * x2, v2, -x2 + lam * x1]
    T = 20 / lam
    s = solve_ivp(f, [0, T], [1e-6, 0, 0, 0], rtol=1e-10, atol=1e-16, dense_output=True)
    amp = lambda t: math.hypot(*s.sol(t)[[0, 2]])
    ts = np.linspace(0.5 * T, T, 400)
    a = np.array([max(abs(s.sol(t)[0]), abs(s.sol(t)[2])) for t in ts])
    # envelope growth rate from log of running max
    env = np.maximum.accumulate(a)
    rate_num = (math.log(env[-1]) - math.log(env[len(env)//2])) / (ts[-1] - ts[len(ts)//2])
    E = lambda y: 0.5*(y[1]**2+y[0]**2) - 0.5*(y[3]**2+y[2]**2) + lam*y[0]*y[2]
    P("     lam=%.0e: growth rate exact %.3e, numerical %.3e; total energy stays %.1e"
      % (lam, rate_exact, rate_num, E(s.y[:, -1])))
P("     Any coupling, however weak, makes both sides grow without limit while the")
P("     total energy stays fixed. Gravity couples to everything and cannot be")
P("     blocked, so a -H region decays the vacuum through gravitons (Cline, Jeon,")
P("     Moore 2004, hep-ph/0311312). BROKEN.")
P("")
P("(b2) one-time T on the contents [exact]: T is anti-unitary (T(i psi) = -i T psi).")
P("     Every physical process in quantum mechanics is unitary (or a mixture of")
P("     unitaries), so no interaction, membrane or field can apply T to an unknown")
P("     state (Wigner). Lab reversals such as spin echo work by flipping chosen")
P("     interactions in prepared systems, which is ordinary physics.")
P("")
lam_mfp, a_mol, v_th = 68e-9, 0.37e-9, 470.0
amp_coll = lam_mfp / a_mol
t_coll = lam_mfp / v_th
n_coll = math.log(1e30) / math.log(amp_coll)
P("(c) granting a one-time reversal anyway [estimate]:")
P("    retrace window = membrane life = 1.31 R/c = %.2f ns per meter (red-team 7)" % (life * 1e9))
P("    air: error grows ~%.0fx per collision, one collision per %.1e s;" % (amp_coll, t_coll))
P("    a 1e-30 relative error reaches order one after %.0f collisions = %.1f ns" % (n_coll, n_coll * t_coll * 1e9))
P("    if the membrane reflects the contents, it is a mirror closing at speed")
P("    v = sqrt(1-(R/R0)^4); each bounce multiplies energy by (1+v)/(1-v) [exact]:")
for r in [0.9, 0.5, 0.1]:
    v = math.sqrt(1 - r ** 4)
    P("      R = %.1f R0: v = %.5f c, factor %.3g" % (r, v, (1 + v) / (1 - v)))
P("    so the contents are crushed and heated, not retraced.")
P("")
H = 1.66 * math.sqrt(106.75) * 1e15 ** 2 / 1.221e19
Ms = 6 * H ** 2 / (3.04e-9 * 1e15)
P("(d) red-team 6 assumed the membrane is in contact with the hot plasma.")
P("    Through the matter bonus alone the wall couples with strength 6H/M* =")
P("    %.1e at T_D = 1e15 GeV, too weak for contact. But any coupling strong" % (6 * H / Ms))
P("    enough for a lab to create a membrane would also let the early plasma, with")
P("    vastly more energy density, create them. So red-team 6 stands, with this")
P("    as its stated condition [estimate].")
P("")
P("VERDICT: as built, a flip reverses nothing inside (BROKEN as a reversal).")
P("Making the contents run backward either creates a negative-energy sector that")
P("gravity destabilizes, or needs an operation quantum mechanics forbids. Even")
P("granted, the retrace lasts nanoseconds and the closing membrane crushes it.")
text = "\n".join(out)
print(text)
open(__file__.replace('.py', '_output.txt'), 'w').write(text + "\n")
