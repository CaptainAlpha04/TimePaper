"""Red-team RT9 (plus form A check, section H): the matter-excess branch.

Branch choice: one arrow everywhere, never flipped, with the expansion bonus
L_int = (eps/M*) d_mu(div u) J^mu  (result 9), where J is a charge current.

Checks, each labelled:
  A [exact]    the bonus is well defined on the line field plus a constant sign
  B [exact]    chemical potential in radiation era, and the term is a total
               derivative once J is conserved (no effect today, no PPN change)
  C [exact]    a constant arrow needs no wall; a free label would make domains
  D [estimate] washout: coupling to B alone is erased; B-L survives sphalerons
  E [estimate] decoupling temperature needed vs M*, and the reheating ceiling
  F [estimate] Weinberg-operator route (T_D ~ 5e12 GeV) and EFT check
  G [estimate] isocurvature suppression on CMB scales
"""
import sympy as sp
import math

print("=== A. Bonus on the line field [exact] ===")
eps, Mst = sp.symbols('epsilon M_star', nonzero=True)
t = sp.symbols('t', positive=True)
a = sp.Function('a')(t)
# FRW, comoving future-pointing unit vector u_+ = (1,0,0,0); arrow u = eps*u_+
divu_plus = 3*sp.diff(a, t)/a          # div u_+ = 3H
divu = eps*divu_plus
# J^0 = n (charge density). L_int = (1/M*) d_mu(div u) J^mu with u = eps u_+
n = sp.symbols('n')
L_int = sp.diff(divu, t)*n/Mst
print("L_int =", sp.simplify(L_int))
print("eps enters once, as a constant overall sign: well defined if eps is constant.")
print("The line field U = u (x) u is unchanged by eps -> -eps, so eps must be")
print("supplied separately; a time-orientable spacetime supplies it globally.")

print("\n=== B. Chemical potential and total derivative [exact] ===")
H = sp.Function('H')(t)
# radiation era: H = 1/(2t)
Hrad = 1/(2*t)
Hdot = sp.diff(Hrad, t)
print("radiation era: Hdot + 2 H^2 =", sp.simplify(Hdot + 2*Hrad**2))
mu = -3*Hdot/Mst     # L = -mu n convention, L_int = 3 Hdot n / M*
print("mu = -3 Hdot/M* =", sp.simplify(mu), "= 6 H^2/M* :", sp.simplify(mu - 6*Hrad**2/Mst) == 0)
# total derivative: (1/M*) d_mu(f) J^mu = d_mu(f J^mu)/M* - f d_mu J^mu / M*
f = sp.Function('f')(t)
nf = sp.Function('n')(t)
lhs = sp.diff(f, t)*nf
rhs = sp.diff(f*nf, t) - f*sp.diff(nf, t)
print("identity check:", sp.simplify(lhs - rhs) == 0)
print("With covariant divergence nabla_mu J^mu = 0 the bonus is a boundary term:")
print("no force, no field-equation change, no PPN or GW change, whatever M* is.")

print("\n=== C. Does a never-flipping arrow need a wall? [exact] ===")
print("Wall cost needs a gradient energy for eps. eps has no stiffness (RT5b).")
print("If eps is a fixed global sign (time orientation): no domains, no walls,")
print("no wall-tension bound at all. Reversal is impossible by construction.")
print("If eps were a free local label: no energy cost -> random signs on every")
print("scale at baryogenesis -> antimatter domains -> excluded (RT6, CDG 1998).")

print("\n=== D. Washout and sphalerons [estimate] ===")
# SM with nu_R: sum over Weyl dof of g_i q_i^2 for B-L
q_quark = sp.Rational(1, 3); q_lep = -1
per_gen = 12*q_quark**2 + 4*q_lep**2
print("sum g q^2 for B-L per generation =", per_gen, "; three generations =", 3*per_gen)
gstar = 106.75
coef = float(3*per_gen)*45/(6*2*math.pi**2*gstar)   # n/s = coef * mu/T
print(f"n_(B-L)/s = {coef:.4f} * mu/T")
eta_B = 8.7e-11      # n_B/s observed (Planck + BBN)
conv = 28/79         # sphaleron conversion B = (28/79)(B-L), SM one Higgs
nBL_needed = eta_B/conv
muT_needed = nBL_needed/coef
print(f"needed n_(B-L)/s = {nBL_needed:.3e}  -> mu/T at decoupling = {muT_needed:.3e}")
print("Coupling to B alone with only B+L-violating sphalerons: asymmetry is set when")
print("sphalerons freeze (~130 GeV), where mu/T is computed below -> erased.")

MPl = 1.221e19     # GeV
MPl_red = 2.435e18
def muT(T, Ms):
    Hc = 1.66*math.sqrt(gstar)*T**2/MPl
    return 6*Hc**2/(Ms*T)
print(f"mu/T at 130 GeV with M* = M_Pl: {muT(130, MPl):.2e}  (needed {muT_needed:.1e})")

print("\n=== E. Decoupling temperature vs M*, reheating ceiling [estimate] ===")
def TD_for(Ms):
    # mu/T = 6 (1.66 sqrt g*)^2 T^3/(MPl^2 Ms)
    k = 6*(1.66*math.sqrt(gstar))**2/MPl**2
    return (muT_needed*Ms/k)**(1/3)
for name, Ms in [("M* = M_Pl", MPl), ("M* = reduced M_Pl", MPl_red)]:
    print(f"{name}: T_D = {TD_for(Ms):.2e} GeV")
# reheating ceiling from r < 0.036 (BICEP/Keck 2021), instant reheating
As = 2.1e-9; r = 0.036
V14 = (1.5*math.pi**2*As*r)**0.25*MPl_red
Tmax = V14/(math.pi**2*gstar/30)**0.25
print(f"V^(1/4) < {V14:.2e} GeV -> T_RH < {Tmax:.2e} GeV (instant reheating)")
TD1 = TD_for(MPl_red)
Vmin = (math.pi**2*gstar/30)**0.25*TD1
r_min = r*(Vmin/V14)**4
print(f"T_RH >= T_D = {TD1:.2e} needs V^(1/4) >= {Vmin:.2e} GeV, r >= {r_min:.1e}")
print("(too small for planned r searches, so no sharp prediction)")
# B-L violation that freezes at ~1e15 GeV: Gamma = T^5/MX^4 = H
TD = 1e15
MX = (TD**3*MPl/(1.66*math.sqrt(gstar)))**0.25
print(f"a T^5/M_X^4 interaction freezing at 1e15 GeV needs M_X ~ {MX:.1e} GeV (GUT scale)")
print("SM dimension-6 operators keep B-L, so this needs new heavy states (model choice).")

print("\n=== F. Weinberg-operator route [estimate] ===")
v = 174.0
for mnu in [0.05, 0.1]:
    Lam = v**2/(mnu*1e-9)
    c = 3/math.pi**3
    TL = 1.66*math.sqrt(gstar)*Lam**2/(c*MPl)
    k = 6*(1.66*math.sqrt(gstar))**2/MPl**2
    Ms = k*TL**3/muT_needed
    # EFT: aether fluctuation pi ~ sqrt(c14) MPl_red u; operator ~ dd pi J /(sqrt(c) MPl M*)
    Lstrong = math.sqrt(math.sqrt(2.5e-5)*MPl_red*Ms)
    print(f"m_nu={mnu} eV: Lambda={Lam:.1e}, T_L={TL:.1e} GeV, needed M*={Ms:.1e} GeV, "
          f"operator scale ~{Lstrong:.1e} GeV vs T_L (EFT ok: {Lstrong > TL})")
print("Asymmetry scales as T_D^3/M*, so the needed M* falls steeply with lower T_D.")
print("Here M* < T_D: fails the conservative EFT test (M* > T_D, result 10, which")
print("puts the floor at T_D ~ 1.6e13 GeV). Passes only the aether-normalised test")
print("above. Verdict for this route: marginal, not relied on.")

print("\n=== G. Isocurvature on CMB scales [estimate] ===")
TD = 1e15
# scale k = 0.05/Mpc enters horizon at T_enter
H0 = 2.27e-4   # 1/Mpc  (h=0.68)
Omr = 9.1e-5
zent = (0.05/H0)/math.sqrt(Omr)
Tent = 2.35e-13*zent   # GeV  (T0 = 2.35e-13 GeV)
ratio = Tent/TD
print(f"k=0.05/Mpc enters at T ~ {Tent*1e9:.1f} eV; k/aH at T_D=1e15 GeV ~ {ratio:.1e}")
print("On uniform-temperature slices H(T_D) is the same everywhere -> adiabatic.")
print("Aether tilt changes div u only by ~ (k/aH) v_tilt -> isocurvature ~1e-23 or less.")
print("Planck bound on baryon isocurvature fraction is percent level: passes.")

print("\n=== H. Untaken fork: form A, c K (u.J), K = div u [estimate] ===")
print("Even in u: a flip changes both K and u.J, so the product is flip-blind (exact).")
def TD_formA(c):
    # mu = 3 c H ; mu/T = 3c*1.66 sqrt(g*) T/MPl
    return muT_needed*MPl/(3*c*1.66*math.sqrt(gstar))
print(f"c = 1: T_D = {TD_formA(1):.2e} GeV")
TL = 5.3e12
c_needed = muT_needed*MPl/(3*1.66*math.sqrt(gstar)*TL)
print(f"with SM Majorana-neutrino freeze-out T_D = {TL:.1e} GeV: c = {c_needed:.1e}")
H0 = 1.44e-42   # GeV
print(f"today: mu = 3 c H0 = {3*c_needed*H0*1e9:.1e} eV vs gravity cap 1e-2 eV (result 8): passes")
print("Dimension-4 coupling, c dimensionless: no low cutoff. Isocurvature as in G.")
print("Flip-blind: no antimatter domains from flips, so it coexists with flips (RT6")
print("exclusivity does not apply). But the arrow plays no part in the matter excess.")
