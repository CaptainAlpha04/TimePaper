"""Can one coupling lam * u_mu J_B^mu make the matter excess AND pass lab tests?

In the cosmic rest frame u = (1,0,0,0), so the term is lam * n_B: a chemical
potential mu_B = lam for baryon number. While baryon-number-violating reactions
are in equilibrium, a relativistic plasma settles at
  n_B = sum_i g_i B_i (B_i mu) T^2 / 6      (mu << T)
and the excess freezes when those reactions stop at T_D (spontaneous
baryogenesis, Cohen-Kaplan type; CPT-odd, so no departure from equilibrium needed).
Order-of-magnitude only: sphaleron/B-L bookkeeping changes O(1) factors.
"""
import math
g_star = 106.75
sum_gB2 = 6 * 12 * (1/3)**2          # 6 quark flavours, 12 dof each, B = 1/3
coef = (sum_gB2/6) / (2*math.pi**2/45 * g_star)   # n_B/s = coef * lam/T
nB_over_s = 6.1e-10 / 7.04            # eta = n_B/n_gamma ~ 6.1e-10, s/n_gamma ~ 7.04
ratio = nB_over_s / coef
print(f"n_B/s = {coef:.4f} * lam/T_D ; need n_B/s = {nB_over_s:.2e} -> lam/T_D = {ratio:.2e}")
for name, TD in [("electroweak sphaleron freeze-out", 131.7), ("GUT scale", 1e15)]:
    lam = ratio*TD
    print(f"  T_D = {TD:.3g} GeV ({name}): lam = {lam:.2e} GeV = {lam*1e9:.3g} eV")
bound = 1e-11  # GeV, gravity bound on alpha*(a_eff)_T for neutron and p+e (Kostelecky-Tasson, review 1612.09264)
lam_ew = ratio*131.7
print(f"gravity bound on alpha*lam ~ {bound*1e9:.2g} eV -> need alpha < {bound/lam_ew:.2e} for the electroweak case")
print(f"or T_D < {bound/ratio*1e3:.2g} MeV if alpha ~ 1")
