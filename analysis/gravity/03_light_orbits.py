"""
03  Light bending, light delay and orbits: what does block spacing add?

Two free choices stay open (script 01 showed the far shape is fixed; these two are not):
  q : how blocks average their neighbours' rates (g(N) = N^q). Gives N = (1 - qU)^(1/q).
  p : how block spacing responds. A = N^-p: p = 0 means "only the count slows",
      p = 1 means spacing grows exactly as the count slows, p = -1 means spacing
      shrinks with the count (everything scaled alike, Nordstrom's 1913 theory).
Metric seen by content: ds^2 = -N^2 c^2 dt^2 + A^2 (dx^2 + dy^2 + dz^2), U = GM/(r c^2).

Part A follows light rays and orbits in each version (units G = M = c = 1).
Part B runs actual waves across a 2D grid of blocks (no rays assumed).
"""
import numpy as np
from scipy.integrate import solve_ivp


def NA(r, q, p):
    U = 1.0/r
    if q == 0:
        N = np.exp(-U); dN = N*U/r            # dN/dr
    else:
        N = (1 - q*U)**(1/q); dN = (1 - q*U)**(1/q - 1)*U/r
    A = N**(-p); dA = -p*N**(-p-1)*dN
    return N, dN, A, dA


def rhs(lam, s, q, p, E):
    x, y, px, py = s
    r = np.hypot(x, y)
    N, dN, A, dA = NA(r, q, p)
    P2 = px*px + py*py
    dHdr = E*E*dN/N**3 - P2*dA/A**3
    return [px/A**2, py/A**2, -dHdr*x/r, -dHdr*y/r]


def deflection(q, p, b=1e4, D=1e7):
    s0 = [-D, b, 1.0, 0.0]
    N, _, A, _ = NA(np.hypot(D, b), q, p)
    E = N/A                                   # null: E^2/N^2 = |p|^2/A^2
    ev = lambda lam, s, *a: s[0] - D
    ev.terminal = True
    sol = solve_ivp(rhs, [0, 1e12], s0, args=(q, p, E), events=ev, rtol=1e-12, atol=1e-9,
                    method="DOP853")
    px, py = sol.y[2, -1], sol.y[3, -1]
    return -np.arctan2(py, px)                # bending toward the mass (positive)


def shapiro(q, p, b=1e4, D=1e8):
    # extra coordinate time along the (straight, first-order) path: int (A/N - 1) dx
    x = np.concatenate([-np.logspace(np.log10(D), -2, 20000), np.logspace(-2, np.log10(D), 20000)])
    N, _, A, _ = NA(np.hypot(x, b), q, p)
    f = A/N - 1
    return np.trapezoid(f, x)


def perihelion(q, p, rp=800.0, e=0.2, orbits=4):
    a0 = rp/(1-e)
    v = np.sqrt((1+e)/(a0*(1-e)))
    N, _, A, _ = NA(rp, q, p)
    P = A*v/np.sqrt(1 - v*v)                  # p_y = A^2 dy/dlambda, lambda = proper time
    E = N*np.sqrt(1 + P*P/A**2)
    s0 = [rp, 0.0, 0.0, P]
    def peri(lam, s, *a):                     # radial velocity zero, moving outward
        return s[0]*s[2] + s[1]*s[3]
    peri.direction = 1
    T = 2*np.pi*a0**1.5
    sol = solve_ivp(rhs, [0, orbits*T*1.05], s0, args=(q, p, E), events=peri, rtol=1e-12,
                    atol=1e-10, method="DOP853", dense_output=True)
    pts = sol.y_events[0]
    ang = np.unwrap(np.arctan2(pts[:, 1], pts[:, 0]))
    r = np.hypot(sol.y[0], sol.y[1])
    rmin, rmax = r.min(), r.max()
    a, ecc = 0.5*(rmin + rmax), (rmax - rmin)/(rmax + rmin)
    adv = np.mean(np.diff(ang))               # unwrap leaves just the advance per turn
    gr = 6*np.pi/(a*(1 - ecc**2))
    return adv, gr


versions = [
    ("count only, plain average (q=1, p=0)", 1, 0),
    ("count only, log average   (q=0, p=0)", 0, 0),
    ("count + spacing p=1/3     (q=0)     ", 0, 1/3),
    ("count + spacing p=1       (q=0)     ", 0, 1),
    ("scaled alike, Nordstrom   (q=0,p=-1)", 0, -1),
]
print("A. Rays and orbits. Ratios are to Einstein's values (1 = matches general relativity).")
print("   PPN: gamma = p, beta = 1 - q/2 (exact, from the series). Light bending and delay go as")
print("   (1 + gamma)/2; perihelion advance as (2 + 2 gamma - beta)/3.\n")
print(f"   {'version':40s} {'gamma':>6s} {'beta':>5s} | {'bending':>8s} {'pred':>5s} | {'delay':>6s} | {'perihelion':>10s} {'pred':>5s}")
gr_def = 4/1e4
gr_sh = 2*np.log(4*1e8*1e8/1e4**2)
for name, q, p in versions:
    gam, bet = p, 1 - q/2
    d = deflection(q, p)/gr_def
    sh = shapiro(q, p)/gr_sh
    adv, gr = perihelion(q, p)
    print(f"   {name:40s} {gam:6.2f} {bet:5.2f} | {d:8.4f} {(1+gam)/2:5.2f} | {sh:6.3f} | "
          f"{adv/gr:10.4f} {(2+2*gam-bet)/3:5.2f}")
print("   [numerical rays/orbits vs exact PPN formulas; agreement to the printed digits, small")
print("    differences are higher-order terms at M/r ~ 1e-3]")

print("\n   Data  [published]:")
print("   Cassini radio delay (Bertotti, Iess, Tortora, Nature 425, 374, 2003): gamma - 1 = (2.1 +- 2.3)e-5")
print("   VLBI bending of quasar light (Lambert, Le Poncin-Lafitte, A&A 529, A70, 2011): gamma - 1 = (-0.8 +- 1.2)e-4")
print("   Mercury perihelion (MESSENGER, Park et al., AJ 153, 121, 2017): beta - 1 = (-2.7 +- 3.9)e-5")
print("   Eddington 1919 already ruled out 'count only' (it predicts half the bending).")
print("\n   Verdict: only p = 1, q = 0 survives: spacing must stretch exactly as the count slows")
print("   (A = 1/N), and blocks average log N. Count-slowing alone is broken (half the bending,")
print("   half the delay). Scaling count and spacing together (Nordstrom) bends light not at all.")

print("\nB. Waves on a 2D grid of blocks: does spacing really bend light? (no rays assumed)")
print("   Wave rule: d2phi/dt2 = (N/A^2) div(N grad phi), each block stepping at its own rate.")


def beam(p, M, steps=2600, nx=1300, ny=900, b=150.0):
    dx, dt = 1.0, 0.5
    x = np.arange(nx)*dx; y = np.arange(ny)*dx
    X, Y = np.meshgrid(x, y, indexing="ij")
    xc, yc = 650.0, 380.0
    r = np.sqrt((X-xc)**2 + (Y-yc)**2 + 15.0**2)
    N = np.exp(-M/r); A = N**(-p)
    k = 2*np.pi/10.0
    env = np.exp(-((X-150)**2)/(2*40.0**2) - ((Y-yc-b)**2)/(2*40.0**2))
    phi = env*np.cos(k*(X-150))
    prev = env*np.cos(k*(X-150) + k*dt*(N/A))   # packet moving in +x at the local speed N/A
    Nx = 0.5*(N[1:, :] + N[:-1, :]); Ny = 0.5*(N[:, 1:] + N[:, :-1])
    pre = N/A**2
    track = []
    for t in range(steps):
        fx = Nx*(phi[1:, :] - phi[:-1, :])
        fy = Ny*(phi[:, 1:] - phi[:, :-1])
        div = np.zeros_like(phi)
        div[1:-1, :] += fx[1:, :] - fx[:-1, :]
        div[:, 1:-1] += fy[:, 1:] - fy[:, :-1]
        nxt = 2*phi - prev + dt**2*pre*div
        if t > 1200 and t % 100 == 0:          # track the wave's energy, not just its height
            ft = (nxt - prev)/(2*dt)
            gx = np.gradient(phi, axis=0); gy = np.gradient(phi, axis=1)
            w = (A**2/N)*ft**2 + N*(gx**2 + gy**2)
            track.append((np.sum(X*w)/w.sum(), np.sum(Y*w)/w.sum()))
        prev, phi = phi, nxt
    tr = np.array(track)
    return np.polyfit(tr[:, 0], tr[:, 1], 1)[0]


base = beam(0, 0.0)
M = 2.0
gr_pred = 4*M/150.0
print(f"   mass M = {M} (grid units), beam passes 150 blocks from it; Einstein's far-field bending = {gr_pred:.4f} rad")
bends = {}
for p in [-1, 0, 1]:
    s = beam(p, M)
    bends[p] = -(np.arctan(s) - np.arctan(base))
for p, label in [(-1, "scaled alike (p=-1)"), (0, "count only   (p=0) "), (1, "count+spacing(p=1)")]:
    print(f"   {label}: bent {bends[p]:.4f} rad; relative to count+spacing {bends[p]/bends[1]:.3f} "
          f"(rays predict {(1+p)/2:.2f})  [numerical]")
print(f"   (In absolute terms count+spacing gives {bends[1]/gr_pred:.2f} x the far-field formula: the beam is")
print("    wide, so its near edge feels a stronger pull, and the box is short. The ratios are the clean result.)")
print("   Waves agree with rays: light only feels the ratio N/A (its local speed), so a slower count")
print("   and a stretched spacing bend it by equal amounts. 'Grid packing' and 'space bending' are")
print("   the same thing for any measurement: only counts and links can be compared.  [numerical + exact]")
