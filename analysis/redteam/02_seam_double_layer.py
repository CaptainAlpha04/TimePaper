"""
Red-team 2: can the seam be the time field's own wall?

Lean (proofs/lean/NoStaticWall.lean): for a static planar field the time component obeys
a'' = -V'(a), so (1/2) a'^2 + V(a) is constant. If the field is in vacuum somewhere
(a = v, a' = 0, V(v) = 0) and V(0) > 0, it never reaches 0 and cannot flip. So no
sourceless static wall exists, for every kinetic term in the family (c1 > 0).

Here: what source does a static seam need? Try two thin sheets carrying surface charge
+q and -q under the time field (a "double layer"). Between them the first integral is
(1/2) a'^2 + V(a) = (1/2) q^2, so the field crosses the barrier iff q^2 > 2 V(0).
Quartic V = (lam/4)(v^2 - a^2)^2: threshold q* = sqrt(lam/2) v^2.
Label: exact (first integral), checked by direct integration.
"""
import numpy as np
from scipy.integrate import solve_ivp, quad

lam, v = 1.0, 1.0
V  = lambda a: lam/4*(v**2 - a**2)**2
dV = lambda a: -lam*a*(v**2 - a**2)
qstar = np.sqrt(2*V(0.0))
print(f"threshold surface charge q* = sqrt(2 V(0)) = {qstar:.6f}  (formula sqrt(lam/2) v^2 = {np.sqrt(lam/2)*v**2:.6f})")

def run(q, zmax=40.0):
    # just inside sheet 1: a = v, a' = -q
    hit = lambda z, y: y[0] + v
    hit.terminal = True; hit.direction = -1
    sol = solve_ivp(lambda z, y: [y[1], -dV(y[0])], [0, zmax], [v, -q],
                    events=hit, rtol=1e-11, atol=1e-13, max_step=0.01)
    return sol

for q in [0.5*qstar, 0.99*qstar, 1.01*qstar, 1.5*qstar, 3*qstar]:
    s = run(q)
    if s.t_events[0].size:
        zf = s.t_events[0][0]; slope = s.y_events[0][0][1]
        thick = quad(lambda a: 1/np.sqrt(q**2 - 2*V(a)), -v, v)[0]
        print(f"q = {q/qstar:4.2f} q*: reaches -v at z = {zf:.5f} (formula {thick:.5f}), slope there {slope:.5f} = -q -> second sheet charge -q")
    else:
        print(f"q = {q/qstar:4.2f} q*: never reaches -v (min a = {s.y[0].min():+.4f}); turns back, no flip")
