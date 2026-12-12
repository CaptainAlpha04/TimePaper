"""
02  The full tensor rule in 1, 2, 3, 4, 5 space dimensions: is there any gravity at all?

Phase 7 found that gravity on the grid works only with a full tensor per block, and that
this is general relativity at low energy (Weinberg 1964, Deser 1970, Lovelock 1971).
Lovelock's theorem holds in any dimension, so in d space dimensions the full rule is GR
in d+1 spacetime dimensions. Here we check, with symbolic algebra, what that leaves:

A. 1+1: the Einstein tensor vanishes for every metric (no field equation, no gravity).
B. 2+1: the Weyl tensor (the part of curvature that lives in empty space) vanishes for
   every metric, so empty space is flat: a mass pulls nothing (it makes a cone).
C. 3+1: Weyl is nonzero outside a mass (tides, waves).
D. Newton's constant inside GR in d space dimensions: the pull of a mass carries a
   factor (d-2)/(d-1), which is zero in 2 space dimensions.
E. Count of gravitational wave polarizations: D(D-3)/2 with D = d+1.

Labels in the printout.
"""
import sympy as sp

def curvature(g, X):
    n = len(X)
    gi = sp.simplify(g.inv())
    Gam = [[[sp.simplify(sum(gi[a, e]*(sp.diff(g[e, b], X[c]) + sp.diff(g[e, c], X[b]) - sp.diff(g[b, c], X[e]))
                             for e in range(n))/2) for c in range(n)] for b in range(n)] for a in range(n)]
    def Riem(a, b, c, d_):   # R^a_{bcd}
        return (sp.diff(Gam[a][b][d_], X[c]) - sp.diff(Gam[a][b][c], X[d_])
                + sum(Gam[a][c][e]*Gam[e][b][d_] - Gam[a][d_][e]*Gam[e][b][c] for e in range(n)))
    R = [[[[Riem(a, b, c, d_) for d_ in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]
    Rl = [[[[sp.expand(sum(g[a, e]*R[e][b][c][d_] for e in range(n))) for d_ in range(n)] for c in range(n)]
           for b in range(n)] for a in range(n)]
    Ric = sp.Matrix(n, n, lambda b, d_: sp.simplify(sum(R[a][b][a][d_] for a in range(n))))
    Rs = sp.simplify(sum(gi[a, b]*Ric[a, b] for a in range(n) for b in range(n)))
    return gi, Rl, Ric, Rs

def weyl_max(g, gi, Rl, Ric, Rs, n):
    """Return the list of Weyl components that are not identically zero."""
    bad = []
    for a in range(n):
        for b in range(a+1, n):
            for c in range(n):
                for d_ in range(c+1, n):
                    P = (g[a, c]*Ric[b, d_] - g[a, d_]*Ric[b, c] - g[b, c]*Ric[a, d_] + g[b, d_]*Ric[a, c])/(n-2) \
                        - Rs*(g[a, c]*g[b, d_] - g[a, d_]*g[b, c])/((n-1)*(n-2))
                    C = sp.simplify(Rl[a][b][c][d_] - P)
                    if C != 0:
                        bad.append(((a, b, c, d_), C))
    return bad

t, x, y, z, r, th = sp.symbols("t x y z r theta")

print("A. 1+1 spacetime, completely general metric (three free functions of t and x)  [exact, symbolic]")
A_, B_, C_ = [sp.Function(nm)(t, x) for nm in ("A", "B", "C")]
g2 = sp.Matrix([[A_, B_], [B_, C_]])
gi, Rl, Ric, Rs = curvature(g2, [t, x])
G2 = sp.simplify(Ric - Rs*g2/2)
print(f"   Einstein tensor = {list(G2)}  -> zero for every metric")
print("   So Einstein's equation says 0 = 8 pi G T: no gravity can be sourced. (Published: in 2D the")
print("   Einstein-Hilbert action is a topological number, Gauss-Bonnet.)")

print("\nB. 2+1 spacetime, metric with three free functions of all three coordinates  [exact, symbolic]")
P_, Q_, S_ = [sp.Function(nm)(t, x, y) for nm in ("P", "Q", "S")]
g3 = sp.diag(-sp.exp(2*P_), sp.exp(2*Q_), sp.exp(2*S_))
gi, Rl, Ric, Rs = curvature(g3, [t, x, y])
bad = weyl_max(g3, gi, Rl, Ric, Rs, 3)
print(f"   Weyl components not identically zero: {len(bad)}  -> curvature is fixed entirely by local matter")
print("   (General proof by counting: in 3 dimensions Riemann and Ricci both have 6 components, so Weyl")
print("   has 0. Lean: weyl_identity, weyl_zero_iff in proofs/lean/Dimensions.lean.)")
m, G = sp.symbols("m G", positive=True)
gcone = sp.diag(-1, 1, (1 - 4*G*m)**2*r**2)
_, Rlc, Ricc, Rsc = curvature(gcone, [t, r, th])
nz = [Rlc[a][b][c][d_] for a in range(3) for b in range(3) for c in range(3) for d_ in range(3) if sp.simplify(Rlc[a][b][c][d_]) != 0]
print(f"   Point mass in 2+1 (cone with deficit angle 8 pi G m): nonzero Riemann components away from it = {len(nz)}")
print("   A body at rest stays at rest: no pull at all. A mass only makes double images by cutting a")
print("   wedge out of space (Staruszkiewicz 1963; Deser, Jackiw, 't Hooft 1984).  [exact + published]")

print("\nC. 3+1 spacetime, outside a mass (Schwarzschild)  [exact, symbolic]")
M = sp.symbols("M", positive=True)
f = 1 - 2*M/r
g4 = sp.diag(-f, 1/f, r**2, r**2*sp.sin(th)**2)
ph = sp.symbols("phi")
gi, Rl, Ric, Rs = curvature(g4, [t, r, th, ph])
print(f"   Ricci (empty space) = {sp.simplify(Ric) == sp.zeros(4, 4) and 0}; Riemann R_trtr = {sp.simplify(Rl[0][1][0][1])}")
print("   Empty space is curved: tides, light bending, gravitational waves.")

print("\nD. Newton's pull inside GR in d space dimensions (static weak field)  [exact]")
d = sp.symbols("d", positive=True, integer=True)
D = d + 1
rho = sp.symbols("rho", positive=True)
# T_mu nu = diag(rho, 0, ..., 0); T = -rho; R_00 = 8 pi G (T_00 - T g_00/(D-2)) and R_00 = Laplacian(Phi)
R00 = 8*sp.pi*G*(rho - (-rho)*(-1)/(D - 2))
coef = sp.simplify(R00/(8*sp.pi*G*rho))
print(f"   Laplacian(Phi) = 8 pi G rho x {coef}")
for dv in range(1, 7):
    if dv == 1:
        print("   d=1: undefined (D-2 = 0): no Einstein equation with matter at all")
        continue
    print(f"   d={dv}: factor {coef.subs(d, dv)}")
print("   In d=2 the factor is exactly 0: the count-only (Newtonian) picture says masses attract like")
print("   1/r, but the full tensor rule that Phase 7 needed says they do not attract at all.")

print("\nE. Polarizations of gravitational waves, D(D-3)/2  [exact; Lean: polarizations_pos_iff]")
for dv in range(1, 7):
    Dv = dv + 1
    print(f"   d={dv} (D={Dv}): {Dv*(Dv-3)//2 if Dv >= 3 else 0} polarizations")
print("   d=3 gives the 2 seen by LIGO/Virgo (GW170814 favours pure tensor). d<=2: none, no waves.")

print("\nVerdict: with the full tensor rule, gravity exists only for d >= 3. Combined with 01 (stable")
print("orbits only for d <= 3), d = 3 is the only dimension with planets that orbit. This reproduces")
print("Ehrenfest (1917) and Tegmark (1997); nothing here is new except that it is checked on our rule.")
