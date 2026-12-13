"""
04  Selection by stability: do only dimensions with lasting structures survive, and is that
    a dynamical process or only an anthropic filter?

Phase 8 showed (published, Ehrenfest/Tegmark) that only 3 space dimensions has stable orbits
and atoms. That is a filter: it says which worlds could hold observers, not why ours is one.
A filter becomes a mechanism only if the instability feeds back into how space grows.
Ali's model has one such feedback built in: blocks spawn new blocks when they count, and
gravity slows counting (lapse). Where matter collapses to a horizon, clocks stop, so
growth stops there. This script tests whether that feedback alone selects 3.

Part A. Small star clusters (64 bodies, equal masses) in d = 2..6 space dimensions, started in
virial balance, with the full-tensor Newtonian factor (d-2)/(d-1) from Phase 8 (so 2D has no
pull at all). Bodies closer than r_c merge (a horizon forms). Run 20 crossing times. Measure
the mass that ends in merged lumps (collapsed), the mass that escapes, and the mass still in
a bound cluster. Also a scalar-gravity run (factor 1) to show what 2D would do if gravity were
not the full tensor. 4 random clusters per case.

Part B. Feed this into growth (estimate, model choice). Several patches of space, one per
dimension, start with equal volume. Four growth laws:
  (i)  Ali's counting law: a patch grows at a rate set by how many of its clocks still run,
       1 - (collapsed fraction); collapse freezes clocks (lapse -> 0 at a horizon).
  (ii) Structure law: a patch grows at a rate set by the mass in lasting bound structures.
       This rewards structure directly. It is put in by hand.
  (iii) Directions x clocks: each block spawns along each of its 2d directions (free growth
       prefers more directions: Phase 8 found unchecked growth climbs to high dimension), at a
       rate set by the share of matter whose clocks still run, 1 - (collapsed fraction).
       Two model choices: growth is driven by matter's clocks, and births scale with directions.
  (iv) Directions x bound: as (iii), but only matter in lasting bound structures drives births.
Report volume shares after 50 growth steps.

Labels: numerical (A), estimate + model choice (B). Virial theorem for potential ~ r^-(d-2):
2K = (d-2)|W|, so E = 0 in d = 4 and E > 0 in d >= 5 (exact): balanced clusters cannot be bound.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s3tools import Tee

def acc(x, m, d, factor, eps=0.005):
    dx = x[None, :, :] - x[:, None, :]
    r2 = (dx**2).sum(-1) + eps**2
    np.fill_diagonal(r2, np.inf)
    inv = r2**(-d/2.0)                           # force ~ 1/r^(d-1): dx / r^d
    return factor*(dx*(m[None, :]*inv)[:, :, None]).sum(1)

def potential_energy(x, m, d, factor, eps=0.005):
    dx = x[None, :, :] - x[:, None, :]
    r = np.sqrt((dx**2).sum(-1) + eps**2); np.fill_diagonal(r, np.inf)
    if d == 2:
        pair = np.log(r); np.fill_diagonal(pair, 0.0)
    else:
        pair = -1.0/((d - 2)*r**(d - 2))
    return 0.5*factor*(m[:, None]*m[None, :]*pair).sum()

def cluster(job):
    d, factor, seed, rc = job
    rng = np.random.default_rng(seed)
    n = 64
    x = rng.normal(size=(n, d)); x *= rng.random(n)[:, None]**(1/d)/np.linalg.norm(x, axis=1)[:, None]
    m = np.full(n, 1.0/n)
    v = rng.normal(size=(n, d))
    x -= (m[:, None]*x).sum(0); v -= (m[:, None]*v).sum(0)
    if factor > 0:
        W = potential_energy(x, m, d, factor)
        K = 0.5*(m[:, None]*v**2).sum()
        target = 0.5*(d - 2)*abs(W) if d > 2 else 0.5*abs(W)  # log potential: 2K = sum m r.F
        if d == 2:
            target = 0.25*factor*(1.0 - (m**2).sum())        # log pair: r.F = factor m_i m_j
        v *= np.sqrt(target/K)
        tcross = 1.0/np.sqrt(2*target/1.0)
    else:
        v *= np.sqrt(0.25/(0.5*(m[:, None]*v**2).sum()))
        tcross = 1.0
    alive = np.ones(n, bool); merged_mass = np.zeros(n)
    dt0 = 2e-3*tcross; T = 20*tcross; t = 0.0; steps = 0
    while t < T and steps < 400000:
        idx = np.nonzero(alive)[0]
        dx = x[idx][None] - x[idx][:, None]; r = np.sqrt((dx**2).sum(-1)); np.fill_diagonal(r, np.inf)
        if factor > 0:
            i, j = np.unravel_index(np.argmin(r), r.shape)
            while len(idx) > 1 and r[i, j] < rc:
                p, q = idx[i], idx[j]
                mt = m[p] + m[q]
                v[p] = (m[p]*v[p] + m[q]*v[q])/mt; x[p] = (m[p]*x[p] + m[q]*x[q])/mt
                merged_mass[p] = mt; m[p] = mt; alive[q] = False; m[q] = 0.0
                idx = np.nonzero(alive)[0]
                dx = x[idx][None] - x[idx][:, None]; r = np.sqrt((dx**2).sum(-1)); np.fill_diagonal(r, np.inf)
                i, j = np.unravel_index(np.argmin(r), r.shape)
        vmax = np.abs(v[idx]).max() + 1e-9
        dt = min(dt0, 0.05*r.min()/vmax) if len(idx) > 1 else dt0
        a = acc(x, m*alive, d, factor, eps=rc/5)
        v += 0.5*dt*a; x += dt*v
        a = acc(x, m*alive, d, factor, eps=rc/5); v += 0.5*dt*a
        t += dt; steps += 1
    idx = np.nonzero(alive)[0]
    com = (m[idx, None]*x[idx]).sum(0)/m[idx].sum()
    far = np.linalg.norm(x[idx] - com, axis=1) > 4.0
    collapsed = merged_mass[idx].sum()
    escaped = m[idx][far & (merged_mass[idx] == 0)].sum()
    bound = 1.0 - collapsed - escaped
    return d, factor, rc, collapsed, escaped, bound

if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "04_stability_selection_output.txt"))
    out("A. 64-body clusters, 20 crossing times; bodies closer than r_c merge (a horizon)  [numerical]")
    out("   A real horizon is tiny next to a cluster, so the test is what happens as r_c -> 0.")
    out("   d  gravity                 r_c     collapsed  escaped  still bound   (mean of 4 clusters)")
    RCS = (0.02, 0.005, 0.001)
    jobs = []
    for d in (2, 3, 4, 5, 6):
        f = (d - 2)/(d - 1)
        for rc in RCS:
            jobs += [(d, f, 100*d + 10*RCS.index(rc) + s, rc) for s in range(4)]
    jobs += [(2, 1.0, 900 + s, 0.001) for s in range(4)]      # scalar gravity in 2D, for contrast
    with Pool(4) as pool:
        res = pool.map(cluster, jobs)
    table = {}
    for d, f, rc, c, e, b in res:
        table.setdefault((d, f, rc), []).append((c, e, b))
    shares = {}
    for (d, f, rc), rows in sorted(table.items(), key=lambda kv: (kv[0][0], kv[0][1], -kv[0][2])):
        c, e, b = np.mean(rows, axis=0)
        lab = "full tensor" if f < 1 else "scalar (not Phase 7)"
        if d == 2 and f == 0: lab = "full tensor (no pull)"
        out(f"   {d}  {lab:22s}  {rc:6.3f}   {c:8.2f}  {e:8.2f}  {b:10.2f}")
        if rc == RCS[-1] and not (d == 2 and f == 1.0):
            shares[d] = (c, e, b)
    shares[1] = (0.0, 1.0, 0.0)
    out("   1  full tensor (none)       any        0.00      1.00        0.00   (Phase 8: no gravity in 1+1, exact)")
    out("")
    out("B. Feeding stability back into growth: volume share after 50 steps (r_c = 0.001 row)  [estimate + model choice]")
    out("   d   (i) clocks running   (ii) bound mass   (iii) directions x clocks   (iv) directions x bound")
    laws = {"i": lambda d, c, e, b: 1 - c, "ii": lambda d, c, e, b: b,
            "iii": lambda d, c, e, b: (2*d/6.0)*(1 - c), "iv": lambda d, c, e, b: (2*d/6.0)*b}
    vol = {k: {d: 1.0 for d in shares} for k in laws}
    for _ in range(50):
        for d, (c, e, b) in shares.items():
            for k, f in laws.items():
                vol[k][d] *= 1 + 0.1*f(d, c, e, b)
    tot = {k: sum(v.values()) for k, v in vol.items()}
    for d in sorted(shares):
        out(f"   {d}        {vol['i'][d]/tot['i']:6.3f}            {vol['ii'][d]/tot['ii']:6.3f}              "
            f"{vol['iii'][d]/tot['iii']:6.3f}                    {vol['iv'][d]/tot['iv']:6.3f}")
    win = {k: max(v, key=v.get) for k, v in vol.items()}
    out("   largest share: " + ", ".join(f"({k}) {win[k]}D" for k in laws))
    out("")
    out("Reading:")
    out("   As the horizon size shrinks, collapse in 3D fades (it needs a near-miss), while in 4D and up")
    out("   a finite share still falls in at every r_c: in a 1/r^(d-2) potential with d >= 4, low angular")
    out("   momentum falls to the centre whatever the horizon size, and balanced clusters have E >= 0")
    out("   (2K = (d-2)|W|), so in 5D and 6D most of what does not fall in escapes.")
    out("   Collapse freezing clocks is a real feedback inside Ali's rule, and it penalizes 4D and up.")
    out("   Alone it does not pick 3. (i) 1D and 2D have nothing to collapse, so they grow fastest.")
    out("   (iii) If each direction spawns blocks and escaped matter keeps its clocks running, high")
    out("   dimensions can win, because what does not collapse escapes. 3D wins only when growth follows")
    out("   matter held in lasting bound structures, (ii) and (iv): that rewards structure by hand.")
    out("   Red team: a horizon freezes very little volume; 4 clusters per case, so rows are noisy")
    out("   (the 6D collapse share moves from 0.79 to 0.55 between r_c rows).")
