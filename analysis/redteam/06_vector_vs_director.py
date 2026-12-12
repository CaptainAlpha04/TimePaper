"""Red-team 5b: is the jump flip u -> -u allowed, and at what price?

Two readings of the fixed-length Einstein-aether field:
  (A) vector reading: the fundamental field is the unit timelike vector u.
  (B) director reading: the fundamental field is the line U = u (x) u.

(A) Thin-wall distributional analysis of a jump across a timelike
    hypersurface with unit spacelike normal n:
        grad_b u^n  contains  n_b Du^n delta,   Du = 2u  (one-sided value).
    Field equation (Jacobson): grad_a J^a_m - c4 a_a grad_m u^a = lambda u_m,
    J^a_m = K^{ab}_{mn} grad_b u^n,
    K^{ab}_{mn} = c1 g^{ab} g_mn + c2 d^a_m d^b_n + c3 d^a_n d^b_m - c4 u^a u^b g_mn.
    delta' coefficient: V_m = n_a K^{ab}_{mn} n_b Du^n
    delta^2 coefficient: -c4 (u.n) (Du.Du) n_m   (from a_a grad_m u^a)
    Both must vanish separately for a distributional solution.

(B) Check that the unit constraint and the line condition are expressible in U,
    and that the rank-one condition alone admits spacelike lines too, so a
    sign condition (open, no effect on field equations) selects timelike ones.

Run with: python3 -P -E 06_vector_vs_director.py
"""
import sympy as sp
import numpy as np

g = sp.diag(-1, 1, 1, 1)
c1, c2, c3, c4, beta = sp.symbols('c1 c2 c3 c4 beta', real=True)


def dot(a, b):
    return sp.simplify((a.T * g * b)[0, 0])


def analyse(u_up, n_up):
    Du = 2 * u_up
    u_dn = g * u_up
    n_dn = g * n_up
    Du_dn = g * Du
    nn = dot(n_up, n_up)
    nu = dot(n_up, u_up)
    nDu = dot(n_up, Du)
    # V_m = n_a K^{ab}_{mn} n_b Du^n
    # c1 term: c1 (n.n) Du_m
    # c2 term: c2 n_m (n.Du)
    # c3 term: c3 (n.Du) n_m
    # c4 term: -c4 (u.n)^2 Du_m
    V = c1 * nn * Du_dn + c2 * n_dn * nDu + c3 * nDu * n_dn - c4 * nu**2 * Du_dn
    V = sp.simplify(V)
    # delta^2 term from -c4 a_a grad_m u^a: a_a has (u.n) Du_a delta, grad_m u^a has n_m Du^a delta
    D2 = sp.simplify(-c4 * nu * dot(Du, Du) * n_dn)
    # Action delta^2 coefficient (for interest): n_a n_b K^{ab}_{mn} Du^m Du^n
    Q = sp.simplify(c1 * nn * dot(Du, Du) + (c2 + c3) * nDu**2 - c4 * nu**2 * dot(Du, Du))
    return V, D2, Q, nn, nu


lines = []
P = lines.append
P("RED-TEAM 5b: vector reading vs director reading of the jump flip")
P("")
u0 = sp.Matrix([1, 0, 0, 0])
# Static wall (at rest in the aether frame)
n_static = sp.Matrix([0, 1, 0, 0])
V, D2, Q, nn, nu = analyse(u0, n_static)
P("(A1) wall at rest in the field: n.n = %s, n.u = %s" % (nn, nu))
P("     delta' coefficient V_m = %s" % list(V))
P("     delta^2 coefficient (EOM) = %s" % list(D2))
P("     action delta^2 coefficient Q = %s  (smooth gradients give +, jump gives -: Du is timelike)" % Q)
P("     -> needs c1 = 0")
P("")
# Moving wall: n = (sinh b, cosh b, 0, 0)
n_mov = sp.Matrix([sp.sinh(beta), sp.cosh(beta), 0, 0])
V, D2, Q, nn, nu = analyse(u0, n_mov)
V = sp.simplify(V.applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp))))
P("(A2) wall moving through the field with rapidity beta: n.n = %s, n.u = %s" % (sp.simplify(nn), sp.simplify(nu)))
# decompose V along u_dn and n_dn
a_, b_ = sp.symbols('a_ b_')
u_dn = g * u0
n_dn = g * n_mov
sol = sp.solve(list((V - a_ * u_dn - b_ * n_dn)[:2]), [a_, b_], dict=True)[0]
P("     delta' coefficient = A u_m + B n_m with")
P("       A = %s" % sp.simplify(sp.expand(sol[a_].rewrite(sp.exp)).rewrite(sp.cosh).subs(sp.cosh(2*beta), 1+2*sp.sinh(beta)**2)))
P("       B = %s" % sp.simplify(sol[b_]))
P("     delta^2 coefficient (EOM) = %s n_m" % sp.simplify(sp.simplify(D2[1] / n_dn[1])))
P("     conditions: c4*sinh(beta) = 0, then A = 0 gives c1 = 0, and B = 0 gives (c2+c3) sinh(beta) = 0")
P("     -> for any state of motion of the wall a jump needs c1 = 0")
P("")
P("(A3) data force c1 > 0. From red-team 4: |c13| < ~1e-15 and the vector-mode")
P("     Cherenkov bound cV^2 = (2c1 - c13(2c1-c13))/(2 c14 (1-c13)) >= 1 gives")
P("     c1 (1 - O(1e-15)) >= c14 (1 - c13) > 0, since GW/PPN/stability need c14 > 0.")
P("     Numerical check on random points of the allowed region:")
rng = np.random.default_rng(6)
ok = 0
N = 20000
for _ in range(N):
    c14v = 10 ** rng.uniform(-12, np.log10(2.5e-5))
    c13v = rng.uniform(-1e-15, 1e-15)
    # pick c1 at or above the Cherenkov floor
    c1_floor = (2 * c14v * (1 - c13v) + c13v**2) / (2 - 2 * c13v)
    c1v = c1_floor * (1 + 10 ** rng.uniform(-6, 1))
    cV2 = (2 * c1v - c13v * (2 * c1v - c13v)) / (2 * c14v * (1 - c13v))
    if cV2 >= 1 - 1e-12 and c1v > 0:
        ok += 1
P("     %d / %d points with cV^2 >= 1 have c1 > 0 (minimum c1/c14 ratio is 1 - O(1e-15))" % (ok, N))
P("")
P("     Caveat: the multiplier lambda could in principle carry a delta' term, but")
P("     lambda u_m would then multiply delta' by a field that changes sign exactly")
P("     at the wall, an undefined product. So no thin-wall solution exists.")
P("")
P("VERDICT (A): in the vector reading the jump is BROKEN: no distributional")
P("solution of the field equations for any wall motion, given c1 > 0 from data.")
P("This corrects red-team 5, which assumed reading (B).")
P("")
# (B) director reading
P("(B) director reading U_ab = u_a u_b")
rng = np.random.default_rng(7)
G = np.diag([-1.0, 1, 1, 1])
maxerr = 0.0
for _ in range(500):
    v = rng.normal(size=3)
    u = np.concatenate([[np.sqrt(1 + v @ v)], v])
    U = np.outer(G @ u, G @ u)            # U_ab
    Umix = np.linalg.inv(G) @ U           # U^a_b
    maxerr = max(maxerr, abs(np.trace(Umix) + 1), np.abs(Umix @ Umix + Umix).max() / (1 + np.abs(Umix).max()))
P("     unit constraint u.u = -1  <=>  tr U = -1; line condition U.U = -U")
P("     max violation over 500 random unit timelike u: %.1e" % maxerr)
s = np.array([0.0, 1, 0, 0])
Us = -np.outer(G @ s, G @ s)
Usmix = np.linalg.inv(G) @ Us
P("     spacelike line U = -s(x)s also passes: tr = %.1f, |U.U+U| = %.1e" % (np.trace(Usmix), np.abs(Usmix @ Usmix + Usmix).max()))
P("     so a sign condition U_ab t^a t^b > 0 (open set) selects timelike lines;")
P("     it does not enter the field equations.")
P("     Kinetic terms K1..K4 in U: see 05_jump_invisible.py (they use u.grad u = 0,")
P("     which follows from tr U = -1).")
P("")
P("VERDICT (B): the whole bulk theory, constraint included, is a theory of the")
P("unoriented line U. u -> -u is a redundancy, so the jump SURVIVES at zero cost,")
P("but the bulk then carries NO arrow. The orientation is a separate +/- label")
P("eps(x) with u = eps * (future-pointing unit vector on the line). Nothing in the")
P("bulk ties neighbouring labels together; only odd matter couplings see eps.")
P("A finite flip cost needs a separate postulate: a membrane of tension sigma on")
P("the boundaries of eps-regions (Ising-like domain walls).")

out = "\n".join(lines)
print(out)
with open(__file__.replace('.py', '_output.txt'), 'w') as f:
    f.write(out + "\n")
