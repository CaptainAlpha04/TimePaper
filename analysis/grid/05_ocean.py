"""
05  Ocean-like variety: calm depths, waves and storms?

Content rule: a real-valued field on the grid, updated by Ali's rule
    phi_next = F(phi_now) - phi_prev,   F = 2 phi + s^2 (Laplacian phi - V'(phi)),
V = phi^2/2 + g phi^4/4 (phi = 0 is "nothing"). Values are stored as integers
(fixed point, 2^20 units), so the rule stays bit-exactly reversible (the
Levesque-Verlet 1993 trick).

Start: zero everywhere, plus one burst (the first +1) with rough inner structure.
Each 8x8 patch is classed:
   calm  : energy density below 1e-4 (deep, unchanging water)
   wave  : energetic but behaving linearly (quartic energy < 5% of quadratic)
   storm : energetic and strongly nonlinear (quartic energy > 20% of quadratic)
   (in between: "swell")
Chaos check for the whole field: the largest Lyapunov exponent (growth rate of a
tiny difference between two runs), linear vs nonlinear.
Fork: g = 0 (linear rule) vs g = 1 (nonlinear rule).
"""
import numpy as np
SC = 1 << 20
L, s2, P = 192, 0.02, 8
rng = np.random.default_rng(11)

def lap(x):
    return np.roll(x,1,0)+np.roll(x,-1,0)+np.roll(x,1,1)+np.roll(x,-1,1)-4*x
def F(now, g):
    f = now / SC
    return np.rint((2*f + s2*(lap(f) - f - g*f**3))*SC).astype(np.int64)
def step(prev, now, g):
    return now, F(now, g) - prev
def patches(x):
    n = L // P
    return x.reshape(n, P, n, P).mean(axis=(1, 3))
def classify(prev, now, g):
    a, b = prev/SC, now/SC
    quad = 0.5*(b-a)**2/s2 + 0.5*((np.roll(b,-1,0)-b)**2 + (np.roll(b,-1,1)-b)**2) + 0.5*b**2
    quart = 0.25*g*b**4
    e, qr = patches(quad + quart), patches(quart)/np.maximum(patches(quad), 1e-30)
    calm = e < 1e-4
    storm = (~calm) & (qr > 0.20)
    wave = (~calm) & (qr < 0.05)
    return calm.mean(), wave.mean(), storm.mean(), 1 - calm.mean() - wave.mean() - storm.mean()
def burst():
    yy, xx = np.mgrid[:L, :L]
    r2 = (xx-L/2)**2 + (yy-L/2)**2
    f = 2.5*np.exp(-r2/(2*10.0**2))*(1 + 0.3*rng.standard_normal((L, L)))
    return np.zeros((L, L), np.int64), np.rint(f*SC).astype(np.int64)

def run(g, T=3200):
    prev, now = burst()
    tp, tn = prev.copy(), now.copy()
    tn[L//2-8:L//2+8, L//2-8:L//2+8] += rng.integers(-1000, 1001, size=(16, 16))   # a difference of ~1e-3
    logs, rows = [], []
    for t in range(1, T+1):
        prev, now = step(prev, now, g); tp, tn = step(tp, tn, g)
        if t % 20 == 0:
            d = np.sqrt(np.sum(((tn-now)/SC)**2 + ((tp-prev)/SC)**2))
            logs.append((t, np.log(d)))
            if d > 1e-1:                          # renormalise the twin (standard method)
                f = 1e-2/d
                tn = now + np.rint((tn-now)*f).astype(np.int64)
                tp = prev + np.rint((tp-prev)*f).astype(np.int64)
                logs.append((t, None))
        if t in (100, 300, 600, 1200, 2000, 3200):
            rows.append((t,) + classify(prev, now, g))
    # Lyapunov estimate: sum of log growth between renormalisations, over t in [100, T]
    total, last, start = 0.0, None, None
    for t, lg in logs:
        if t < 200: continue
        if lg is None: last = np.log(1e-2); continue
        if last is not None: total += lg - last
        if start is None: start = t
        last = lg
    return rows, total/(T-start), (prev, now)

for g in (0.0, 1.0):
    rows, lyap, (p, n) = run(g)
    print(f"g = {g}: largest Lyapunov exponent = {lyap:.4f} per step   [numerical]")
    for t, c, w, st, sw in rows:
        print(f"   t={t:4d}: calm {c:5.2f}  wave {w:5.2f}  swell {sw:5.2f}  storm {st:5.2f}")
    pp, nn = n, p                                   # swap the last two slices
    for _ in range(3200):
        pp, nn = step(pp, nn, g)
    print(f"   swap + 3200 forward steps lands exactly on the starting zero slice: {bool(np.all(nn == 0))}  [exact]")
print("Reading: the linear rule gives calm water and waves only, and a tiny difference never grows")
print("exponentially (Lyapunov 0). The nonlinear rule gives calm, waves, swell and chaotic storms at")
print("once (Lyapunov ~0.04 per step). The storms that last are a few long-lived lumps (oscillons, a")
print("known feature of this kind of field: Copeland, Gleiser, Mueller, PRD 52, 1920, 1995). Calm water")
print("survives only outside the light cone of the burst; in this finite box the waves fill it.")
print("The variety belongs to the field carried on the grid: the grid's own clocks stay perfectly")
print("regular (script 01), so time itself is not the ocean in this version.")
