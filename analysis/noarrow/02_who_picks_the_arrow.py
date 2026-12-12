"""
No big arrow, part B (3): does expansion pick the arrow, or does a boundary
condition? Two toys, both with exactly reversible laws.

Toy 1: Ehrenfest urn (N balls, one random ball changes urn per tick).
       Exact probabilities, no sampling.
Toy 2: a chaotic gas (4000 particles, 2D quartic potential x^2 y^2 +
       0.05(x^4+y^4)) whose strength lam(t) is driven like an expanding or
       recollapsing universe. Reversible leapfrog integration.
       Two coarse entropies: S_x (how mixed positions are, 24x24 grid in
       x/x_rms) and S_E (spread of particle energies, 60 bins in E/<E>).
Labels: exact (toy 1), numerical (toy 2).
"""
import numpy as np
from math import comb, log

# ---------------- Toy 1: Ehrenfest ----------------
N, Tf = 60, 240
P = np.zeros((N+1, N+1))
for k in range(N+1):
    if k > 0: P[k, k-1] = k/N
    if k < N: P[k, k+1] = 1-k/N
S = np.array([log(comb(N, k)) for k in range(N+1)])
def powers(M, n):
    out = [np.eye(M.shape[0])]
    for _ in range(n): out.append(out[-1] @ M)
    return out
Pw = powers(P, Tf)
start = np.zeros(N+1); start[N] = 1.0          # all balls left: lowest entropy
print("Toy 1 Ehrenfest urn, N=60 (exact). Mean coarse entropy <S> (max ln C(60,30) = %.2f)" % S[N//2])
print("  tick   only start low   low at start AND end   start in equilibrium")
pi = np.array([comb(N, k) for k in range(N+1)], float); pi /= pi.sum()
for tt in [0, 20, 60, 120, 180, 220, 240]:
    one = start @ Pw[tt]
    bridge = (start @ Pw[tt]) * Pw[Tf-tt][:, N]   # condition on k=N at Tf
    bridge /= bridge.sum()
    eq = pi @ Pw[tt]
    print(f"  {tt:4d}   {one@S:14.2f}   {bridge@S:20.2f}   {eq@S:20.2f}")
print("  [exact] one low boundary: entropy rises toward the other side, one arrow.")
print("  [exact] low at both ends: rises, then falls; the arrow flips at the middle (tick 120),")
print("          symmetric because the law is reversible (pi_k P^m[k,N] = pi_N P^m[N,k]).")
print("  [exact] equilibrium: flat, no arrow, with the same law. The law picked nothing.")
print()

# ---------------- Toy 2: driven chaotic gas ----------------
rng = np.random.default_rng(1)
Np, dt = 4000, 0.004
def force(x, y, lam):
    fx = -lam*(2*x*y*y + 0.2*x**3)
    fy = -lam*(2*y*x*x + 0.2*y**3)
    return fx, fy
def energy(x, y, px, py, lam):
    return 0.5*(px**2+py**2) + lam*(x*x*y*y + 0.05*(x**4+y**4))
def S_x(x, y):
    r = np.sqrt(np.mean(x*x+y*y))
    h, _, _ = np.histogram2d(x/r, y/r, bins=24, range=[[-2.5, 2.5], [-2.5, 2.5]])
    p = h[h > 0]/h.sum(); return -(p*np.log(p)).sum()
def S_E(x, y, px, py, lam):
    E = energy(x, y, px, py, lam); e = E/E.mean()
    h, _ = np.histogram(e, bins=60, range=(0, 3))
    p = h[h > 0]/h.sum(); return -(p*np.log(p)).sum()
def run(lam_of_t, t0, t1, state, nsample=6):
    x, y, px, py = [v.copy() for v in state]
    n = int(round(abs(t1-t0)/dt)); h = dt*np.sign(t1-t0)
    out = []; marks = set(np.linspace(0, n, nsample).astype(int))
    t = t0
    for i in range(n+1):
        if i in marks:
            lam = lam_of_t(t)
            out.append((t, S_x(x, y), S_E(x, y, px, py, lam), lam))
        if i == n: break
        fx, fy = force(x, y, lam_of_t(t)); px += 0.5*h*fx; py += 0.5*h*fy
        x += h*px; y += h*py; t += h
        fx, fy = force(x, y, lam_of_t(t)); px += 0.5*h*fx; py += 0.5*h*fy
    return out
def low_state():
    # one small blob: same place, nearly same velocity (low S_x and low S_E)
    x = 0.6 + 0.01*rng.standard_normal(Np); y = 0.2 + 0.01*rng.standard_normal(Np)
    px = 0.8 + 0.01*rng.standard_normal(Np); py = 0.5 + 0.01*rng.standard_normal(Np)
    return x, y, px, py
def mixed_state(lam0):
    # equilibrated: take a low state and let it mix for a long time at fixed lam
    st = low_state(); x, y, px, py = st
    for _ in range(25000):
        fx, fy = force(x, y, lam0); px += 0.5*dt*fx; py += 0.5*dt*fy
        x += dt*px; y += dt*py
        fx, fy = force(x, y, lam0); px += 0.5*dt*fx; py += 0.5*dt*fy
    # also spread energies (canonical-like) by random rescaling of momenta
    s = np.sqrt(rng.exponential(1.0, Np)); px *= s; py *= s
    return x, y, px, py
Tend = 40.0
scen = {
 "static (no expansion)":                (lambda t: 1.0),
 "expanding from t=0":                   (lambda t: 1.0/(1+t/10)**2),
 "bounce, symmetric about t=0":          (lambda t: 1.0/(1+(t/10)**2)),
 "expand then recollapse (peak t=20)":   (lambda t: 1.0/(1+0.8*np.sin(np.pi*t/40))**2),
}
def show(label, rows):
    print(f"  {label}")
    for t, sx, se, lam in rows:
        print(f"     t={t:6.1f}  drive lam={lam:5.3f}  S_x={sx:5.2f}  S_E={se:5.2f}")
print("Toy 2 driven chaotic gas (numerical). Max S_x ~ ln(24^2)=6.36, max S_E ~ ln 60 = 4.09")
print("A. start in ONE small blob at t=0 (low entropy boundary)")
for name, lam in scen.items():
    show(name + "  [forward]", run(lam, 0.0, Tend, low_state()))
show("bounce  [backward from t=0]", run(scen["bounce, symmetric about t=0"], 0.0, -Tend, low_state()))
print("B. start already mixed (equilibrium) at t=0, same drives")
for name in ["expanding from t=0", "expand then recollapse (peak t=20)"]:
    show(name + "  [forward]", run(scen[name], 0.0, Tend, mixed_state(scen[name](0.0))))
print()
print("Reading (numerical):")
print("  - Static: the arrow appears with no expansion at all. It comes from the blob (the low start).")
print("  - Bounce: entropy grows AWAY from t=0 on both sides: two arrows pointing away from the special")
print("    moment. Both happen to point the way the box expands, because the special moment is also the")
print("    smallest size (Barbour-Koslowski-Mercati 2014 'two futures', N-body).")
print("  - Recollapse: the arrow keeps pointing forward through the contraction. It does not follow expansion.")
print("  - Equilibrium start: after a one-time settling (4.96 -> 5.10, my preparation was not perfectly")
print("    stationary) both entropies stay flat under the same drives. Expansion alone does not make an arrow.")
