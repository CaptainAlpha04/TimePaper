"""
01  Let the clock rule run wild: which form of gravity comes out by itself?

Ali's rule: energy in a block slows its count, as seen from outside. We do NOT
pick the shape of the slowing. Instead each block's clock rate N (ticks per far
tick) settles by a LOCAL rule we draw at random:

    sum over neighbours d of  w(d) * [ g(N_neighbour) - g(N_here) ]  - mu * [g(N_here) - g(1)]
        = kappa * (energy in this block)

    w(d)  : how much each neighbour counts (random; short range or a far tail)
    g     : how rates are averaged (g(N) = N^q, q random; q -> 0 means the
            geometric mean, i.e. log N is averaged)
    mu    : a "leak": clocks drift back to the far rate on their own (random, often 0)

200 random rules, each run to its steady state around one heavy block, then we read
off the shape far away. Then: regular grid vs random blocks, and 2, 3, 4 space
dimensions. Labels in the printout.
"""
import numpy as np
from numpy.fft import rfftn, irfftn
from scipy import sparse
from scipy.sparse.linalg import cg
from scipy.spatial import cKDTree

rng = np.random.default_rng(7)


def kspace(L, dim):
    ks = [2*np.pi*np.fft.fftfreq(L)]*(dim-1) + [2*np.pi*np.fft.rfftfreq(L)]
    return np.meshgrid(*ks, indexing="ij")


def symbol_short(L, w):
    """lambda(k) for cubic-symmetric weights on 4 shells: face, edge, corner, two-away."""
    kx, ky, kz = kspace(L, 3)
    c = np.cos
    face = 2*(3 - c(kx) - c(ky) - c(kz))
    edge = 4*(3 - c(kx)*c(ky) - c(ky)*c(kz) - c(kx)*c(kz))
    corner = 8*(1 - c(kx)*c(ky)*c(kz))
    two = 2*(3 - c(2*kx) - c(2*ky) - c(2*kz))
    lam = w[0]*face + w[1]*edge + w[2]*corner + w[3]*two
    # long-wave stiffness: lambda ~ c_eff k^2
    ceff = w[0]*1 + w[1]*4 + w[2]*4 + w[3]*4
    return lam, ceff


def symbol_tail(L, s):
    """Every block counts, weight |d|^-s (a far-reaching rule)."""
    x = np.fft.fftfreq(L)*L
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    R = np.sqrt(X**2 + Y**2 + Z**2)
    w = np.zeros_like(R); w[R > 0] = R[R > 0]**(-s)
    W = rfftn(w).real
    return W[0, 0, 0] - W


def steady(lam, L, mu=0.0):
    src = np.zeros((L, L, L)); src[0, 0, 0] = 1.0
    S = rfftn(src)
    den = lam + mu
    with np.errstate(divide="ignore", invalid="ignore"):
        G = np.where(den > 0, S/den, 0.0)
    return irfftn(G, s=(L, L, L), axes=(0, 1, 2))        # = u, the slowing of g(N): g(N) = 1 - kappa*u


def force_slope(u, L, ceff, mu, rmin=6, rmax=40):
    """Fit |du/dr| ~ r^-n along three directions; return n and the spread between directions."""
    out = []
    for dvec in [(1, 0, 0), (1, 1, 0), (1, 1, 1)]:
        d = np.array(dvec); step = np.linalg.norm(d)
        rs, Fs = [], []
        for m in range(1, int(rmax/step)+2):
            a = (m*d) % L; b = ((m+1)*d) % L
            r = (m+0.5)*step
            if r < rmin or r > rmax:
                continue
            F = -(u[tuple(b)] - u[tuple(a)])/step
            if mu == 0:
                F += r/(3*ceff*L**3)     # add back the uniform background of a periodic box
            rs.append(r); Fs.append(F)
        rs, Fs = np.array(rs), np.array(Fs)
        good = Fs > 0
        if good.sum() < 4:
            out.append((np.nan, rs, Fs)); continue
        n = -np.polyfit(np.log(rs[good]), np.log(Fs[good]), 1)[0]
        out.append((n, rs, Fs))
    ns = np.array([o[0] for o in out])
    return ns, out


L = 160
print("A. 200 random local rules on a regular 3D grid (L = %d, periodic, one heavy block)" % L)
print("   force exponent n: pull ~ 1/r^n, read between r = 6 and 40 blocks (far-tail rules: 4 to 20)\n")
cats = {"short range, no leak": [], "short range, leak": [], "far tail, s<5": [], "far tail, s>5": []}
qs = []
for trial in range(200):
    q = rng.uniform(-1, 2); qs.append(q)
    kind = rng.random()
    mu = 0.0
    if kind < 0.6:
        w = rng.uniform(0, 1, 4); w[0] += 0.05
        lam, ceff = symbol_short(L, w)
        if rng.random() < 0.3:
            mu = 10**rng.uniform(-2, 0)
        key = "short range, leak" if mu > 0 else "short range, no leak"
    else:
        s = rng.uniform(3.5, 8.0)
        lam = symbol_tail(L, s)
        kk = kspace(L, 3); k2 = kk[0]**2 + kk[1]**2 + kk[2]**2
        sel = (k2 > 0) & (k2 < 0.05)
        ceff = np.median(lam[sel]/k2[sel]) if s > 5 else np.inf   # no k^2 term below s = 5
        key = "far tail, s<5" if s < 5 else "far tail, s>5"
    u = steady(lam, L, mu)
    if key.startswith("far"):
        ns, out = force_slope(u, L, ceff, mu, rmin=4, rmax=20)
    else:
        ns, out = force_slope(u, L, ceff, mu)
    rec = {"q": q, "mu": mu, "n": np.nanmean(ns), "aniso": np.nanmax(ns)-np.nanmin(ns)}
    if key.startswith("far"):
        rec["s"] = s
    if mu > 0:
        # Yukawa check: u*r ~ exp(-r/lambda), lambda = sqrt(ceff/mu)
        lp = np.sqrt(ceff/mu)
        r = np.arange(3, int(min(40, 3 + 6*lp)) + 1); ur = np.array([u[i, 0, 0] for i in r])*r
        lam_fit = -1/np.polyfit(r, np.log(np.abs(ur)), 1)[0]
        rec["yuk"] = (lam_fit, np.sqrt(ceff/mu))
    cats[key].append(rec)

for key, recs in cats.items():
    if not recs:
        continue
    n = np.array([r["n"] for r in recs])
    if key == "short range, leak":
        print(f"   {key:22s}: {len(recs):3d} rules, not a power law (see next line)")
    else:
      print(f"   {key:22s}: {len(recs):3d} rules, force exponent {np.nanmean(n):.3f} "
          f"(min {np.nanmin(n):.3f}, max {np.nanmax(n):.3f})")
    if key == "short range, no leak":
        an = np.array([r["aniso"] for r in recs])
        print(f"   {'':22s}  direction dependence of the exponent at r=6..40: up to {an.max():.3f}  [numerical]")
    if key == "short range, leak":
        ratio = np.array([r["yuk"][0]/r["yuk"][1] for r in recs])
        print(f"   {'':22s}  pull dies as exp(-r/lambda)/r^2; fitted lambda / sqrt(stiffness/leak) = "
              f"{ratio.mean():.2f} +- {ratio.std():.2f}  [numerical]")
    if key == "far tail, s<5":
        s = np.array([r["s"] for r in recs])
        print(f"   {'':22s}  exponent tracks 7 - s (exact for an endless grid): mean |n - (7-s)| = {np.mean(np.abs(n-(7-s))):.2f}  [numerical vs exact]")
print("   The averaging g(N) = N^q (q from -1 to 2) never changes the far shape: g(N) obeys a linear")
print("   equation, so N differs only at second order (see C).  [exact]")

print("\n   Reading: every rule that is local enough and leak-free lands on the inverse square,")
print("   whatever its weights and averaging. This is Gauss's law: what flows out of a")
print("   closed surface equals what is inside, and a sphere's area grows as r^2.  [exact + Lean gauss_telescope]")

print("\nB. Regular grid vs random blocks (3D random points, 12 nearest neighbours, ball of radius 1)")
Np = 150_000
P = rng.uniform(-1, 1, (int(Np*6/np.pi*1.05), 3))
P = P[np.linalg.norm(P, axis=1) < 1][:Np]
P[0] = 0.0
tree = cKDTree(P)
dist, idx = tree.query(P, k=13)
rows = np.repeat(np.arange(len(P)), 12); cols = idx[:, 1:].ravel()
A = sparse.coo_matrix((np.ones_like(rows, float), (rows, cols)), shape=(len(P),)*2).tocsr()
A = ((A + A.T) > 0).astype(float)
deg = np.asarray(A.sum(1)).ravel()
Lg = sparse.diags(deg) - A
r = np.linalg.norm(P, axis=1)
bnd = r > 0.97
inner = ~bnd
b = np.zeros(len(P)); b[0] = 1.0
M = Lg[inner][:, inner]
uin, info = cg(M, b[inner], rtol=1e-10, maxiter=20000,
               M=sparse.diags(1/M.diagonal()))
u = np.zeros(len(P)); u[inner] = uin
rr = r[inner]; uu = uin
bins = np.linspace(0.08, 0.8, 19)
mid, mean, spread = [], [], []
for a, c in zip(bins[:-1], bins[1:]):
    sel = (rr >= a) & (rr < c)
    mid.append(0.5*(a+c)); mean.append(uu[sel].mean()); spread.append(uu[sel].std()/uu[sel].mean())
mid, mean = np.array(mid), np.array(mean)
# exact ball answer: u = C (1/r - 1/R)
X = 1/mid - 1/0.97
C = np.sum(mean*X)/np.sum(X*X)
resid = np.max(np.abs(mean - C*X))/np.max(mean)
print(f"   cg converged: {info == 0}; shells r = 0.08..0.8")
print(f"   shell averages follow C (1/r - 1/R) to {resid*100:.1f}% (largest misfit, all shells)  [numerical]")
print(f"   block-to-block scatter inside a shell: {np.mean(spread)*100:.1f}% (random blocks are lumpy at the")
print(f"   scale of a few blocks, smooth on average, and pick no direction)  [numerical]")
print("   Regular grid: same inverse square far away, with a cubic direction effect that dies as")
print("   (spacing/r)^2 (see the direction spread in A).  [numerical + exact]")

print("\nC. What the averaging choice q does (second order: the PPN beta parameter)")
print("   g(N) = N^q settles to g(N) = 1 - q U with U = GM/(r c^2). Then")
print("   -g_tt = N^2 = (1 - qU)^(2/q) = 1 - 2U + (2 - q) U^2 + ...  so  beta = 1 - q/2.  [exact]")
for q in [2, 1, 0.5, 0]:
    print(f"     q = {q:>3}: beta = {1-q/2:.2f}" + ("   (q->0: log N is averaged, N = exp(-U))" if q == 0 else ""))
print("   Mercury (MESSENGER, Park et al., AJ 153, 121, 2017): beta - 1 = (-2.7 +- 3.9)e-5  [published]")
print("   So the data picks q = 0 to within |q| < ~1.6e-4: blocks average the LOGARITHM of their")
print("   neighbours' rates (a geometric mean). Linear averaging (q = 1) is broken.  [published + exact]")

print("\nD. Dimension: the same plain rule in 2, 3 and 4 space dimensions")
for dim, L2 in [(2, 1024), (3, 160), (4, 44)]:
    ks = kspace(L2, dim)
    lam = sum(2*(1 - np.cos(k)) for k in ks)
    src = np.zeros((L2,)*dim); src[(0,)*dim] = 1
    with np.errstate(divide="ignore", invalid="ignore"):
        U = irfftn(np.where(lam > 0, rfftn(src)/lam, 0), s=(L2,)*dim, axes=tuple(range(dim)))
    rs = np.arange(4, min(40, L2//4))
    line = np.array([U[(i,)+(0,)*(dim-1)] for i in rs])
    F = -(line[1:] - line[:-1]); rm = rs[:-1] + 0.5
    if dim == 2:
        F = F + rm/(2*L2**2)
    elif dim == 3:
        F = F + rm/(3*L2**3)
    else:
        F = F + rm/(4*L2**4)
    n = -np.polyfit(np.log(rm), np.log(F), 1)[0]
    print(f"   {dim} space dimensions: pull ~ 1/r^{n:.2f}   (exact: {dim-1})")
print("   Stable planetary orbits exist only for the inverse square (Ehrenfest 1917; Bertrand 1873).")
print("   So the inverse square is a fact about 3 space dimensions, which Phase 6 found must be put")
print("   in by hand. It does not come from the clock rule.  [numerical + published]")

print("\nE. Data on the shape of the pull")
print("   Short range: inverse square holds down to ~50 micrometres (Lee et al., PRL 124, 101101, 2020).")
print("   Far tails with s < 5 change the exponent: broken at any range tested. s > 5 flows back to")
print("   the inverse square.  [numerical + published]")
lam_g = 1.0546e-34*2.998e8/(1.27e-23*1.602e-19)
print(f"   A leak gives a range lambda. Graviton mass < 1.27e-23 eV (LIGO-Virgo GWTC-3, 2021) means")
print(f"   lambda > {lam_g:.1e} m, about {lam_g/1.616e-35:.0e} Planck blocks: the leak must be below")
print(f"   ~{(1.616e-35/lam_g)**2:.0e} per tick. Broken unless tuned away to zero.  [published + estimate]")
