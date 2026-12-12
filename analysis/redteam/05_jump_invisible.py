"""
Red-team 5: what does the jump u -> -u at the membrane cost, and who can see it?

Claim: for a unit timelike u (u.u = -1, so u^b D_a u_b = 0) every Einstein-aether term is a
function of the director U_ab = u_a u_b and its derivatives:
  K1 = D_a u_b D^a u^b         = -(1/2) D_a U_bc D^a U^bc
  K4 = (u^a D_a u_b)^2         = -(1/2) U^ac D_a U_bd D_c U^bd
  K3 = D_a u_b D^b u^a         = K4 - D_a U_bc D^b U^ac
  K2 = (D_a u^a)^2             = K4 - D_a U^ab D^c U_cb
and the unit constraint is U^a_a = -1. U is unchanged by u -> -u, so a jump of u across a
surface is a smooth configuration of U: no delta functions, no junction condition, no energy,
no gravitational signature from the bulk. Only couplings odd in u can see the membrane.
Check: random u and random gradient tensor (projected so u^b D_a u_b = 0), at a point in flat
space (curvature does not enter these algebraic identities). Label: exact identity, verified
numerically to round-off.
"""
import numpy as np
rng = np.random.default_rng(7)
eta = np.diag([-1.0, 1, 1, 1])

def check():
    # random unit timelike u (boost of the rest frame)
    vel = rng.normal(size=3); vel *= rng.uniform(0, 0.95)/np.linalg.norm(vel)
    g = 1/np.sqrt(1 - vel@vel)
    u = np.array([g, *(g*vel)])                     # u^a
    ul = eta @ u                                    # u_a
    assert abs(u @ ul + 1) < 1e-12
    G = rng.normal(size=(4, 4))                     # G[a,b] = D_a u_b (lower, lower)
    P = np.eye(4) + np.outer(u, ul)                 # projector P^c_b = delta + u^c u_b
    G = G @ P                                        # enforce u^b D_a u_b = 0
    assert np.allclose(G @ u, 0)
    # D_a U_bc = G_ab u_c + u_b G_ac
    DU = np.einsum('ab,c->abc', G, ul) + np.einsum('b,ac->abc', ul, G)
    DUup = np.einsum('ad,be,cf,def->abc', eta, eta, eta, DU)   # all indices raised
    Gup = eta @ G @ eta
    K1 = np.einsum('ab,ab->', G, Gup)
    K3 = np.einsum('ab,ba->', G, Gup)
    div = np.einsum('ab,ab->', eta, G)               # D_a u^a = g^ab G_ab
    acc = np.einsum('a,ab->b', u, G)                 # a_b = u^a D_a u_b
    K4 = acc @ eta @ acc
    Uup = np.outer(u, u)
    rhs1 = -0.5*np.einsum('abc,abc->', DU, DUup)
    rhs4 = -0.5*np.einsum('ac,abd,cbd->', Uup, DU, np.einsum('bx,dy,cxy->cbd', eta, eta, DU))
    rhs3 = K4 - np.einsum('abc,bac->', DU, DUup)
    divU = np.einsum('ac,cab->b', eta, DU)           # D^a U_ab = g^ac D_c U_ab
    rhs2 = K4 - divU @ eta @ divU
    return [abs(K1-rhs1), abs(K4-rhs4), abs(K3-rhs3), abs(div**2-rhs2)], (K1, K2 := div**2, K3, K4)

worst = np.zeros(4)
for _ in range(2000):
    err, _ = check(); worst = np.maximum(worst, err)
print("max |difference| over 2000 random points for K1, K4, K3, K2:", ["%.1e" % e for e in worst])
print("flip check: every right-hand side is built from U = u u and D U only; u -> -u leaves both unchanged.")
