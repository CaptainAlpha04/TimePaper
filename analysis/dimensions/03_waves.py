"""
03  Do waves stay sharp? Ali's reversible rule (next = F(now) - previous) in 1 to 7 dimensions.

With F(u) = 2u + (c dt)^2 * (sum of neighbours - 2d u), Ali's Phase 6 rule is the wave
equation. Huygens' principle (a clap is heard as a clap, with silence after) holds
exactly only in odd space dimensions of 3 or more (Hadamard 1923). In even dimensions a
wave leaves a ringing tail behind it; in 1D a kick leaves a permanent step.

A. Isotropic version (shells of blocks, d is just a number in the area factor r^(d-1)):
   d = 1..7, two kinds of start: a displacement and a kick (velocity). Record the signal at
   distance R and measure how much arrives after the front has passed.
B. Regular-grid version, d = 1, 2, 3: the same rule on actual square/cubic grids.

Labels in the printout.
"""
import numpy as np

def radial_run(d, kind, R=200.0, w=3.0, dr=0.25):
    M = int(3*R/dr)
    r = (np.arange(M) + 0.5)*dr                     # cell centres, no cell at r = 0
    rp = r + dr/2; rm = r - dr/2
    ap = rp**(d-1); am = rm**(d-1); am[0] = 0.0; vol = r**(d-1)   # closed (mirror) at the centre
    lam_max = np.max(2*(ap + am)/vol)/dr**2                          # Gershgorin bound on the rule
    dt = min(0.4*dr, 1.8/np.sqrt(lam_max))                           # stable step in every d
    bump = np.exp(-(r/w)**2)
    def lap(u):
        up = np.append(u[1:], 0.0); um = np.insert(u[:-1], 0, 0.0)
        return (ap*(up - u) - am*(u - um))/(vol*dr*dr)
    if kind == "displacement":
        u0 = bump.copy(); u1 = u0 + 0.5*dt*dt*lap(u0)
    else:
        u0 = np.zeros(M); u1 = dt*bump
    i = int(R/dr)
    steps = int((R + 6*R/4)/dt)
    rec = np.zeros(steps); tt = np.arange(steps)*dt
    prev, now = u0, u1
    for k in range(steps):
        rec[k] = now[i]
        nxt = 2*now - prev + dt*dt*lap(now)         # Ali's rule: next = F(now) - previous
        prev, now = now, nxt
    front = (tt > R - 4*w) & (tt < R + 4*w)
    tail = (tt > R + 8*w) & (tt < R + 6*R/4 - 10)
    e_front = np.sum(rec[front]**2); e_tail = np.sum(rec[tail]**2)
    late = rec[tail][-50:]
    return e_tail/e_front, np.abs(late).max()/np.abs(rec[front]).max()

print("A. Isotropic grid (shells), signal at R = 200, pulse width 3  [numerical]")
print("   d   start          energy after the front / in the front   late tail / peak")
for d in range(1, 8):
    for kind in ("displacement", "kick"):
        ratio, late = radial_run(d, kind)
        print(f"   {d}   {kind:13s}  {ratio:12.2e}                         {late:9.2e}")
print("   Odd d >= 3: nothing after the front (residue = discretization error, falls with finer grids).")
print("   Even d: a ringing tail that fades slowly. d = 1: a kick leaves a permanent step (late tail")
print("   stays at the same level), only a pure displacement passes cleanly.  [numerical + exact + published]")

print("\nB. Regular grid, same rule, kick at the centre, listen at distance R along an axis  [numerical]")
def lattice_run(d, L, R, w=3.0, c=0.5):
    shape = (L,)*d
    idx = np.indices(shape) - L//2
    rr = np.sqrt(np.sum(idx**2, axis=0))
    bump = np.exp(-(rr/w)**2)
    prev = np.zeros(shape); now = c*bump              # kick
    probe = tuple([L//2 + R] + [L//2]*(d-1))
    steps = int((R + 0.9*(L//2 - R))/c)
    rec = []
    for k in range(steps):
        rec.append(now[probe])
        lap = -2*d*now
        for ax in range(d):
            lap = lap + np.roll(now, 1, ax) + np.roll(now, -1, ax)
        prev, now = now, 2*now - prev + c*c*lap
    rec = np.array(rec); tt = np.arange(steps)*c
    front = (tt > R - 4*w) & (tt < R + 4*w); tail = (tt > R + 8*w)
    return np.sum(rec[tail]**2)/np.sum(rec[front]**2)
for d, L, R in [(1, 4000, 300), (2, 700, 150), (3, 240, 60)]:
    print(f"   d={d}: energy after the front / in the front = {lattice_run(d, L, R):.2e}")
print("   The regular grid adds its own small smear (grid dispersion, Phase 6), but the pattern holds:")
print("   in 3D a clap is a clap; in 2D it rings; in 1D a kick leaves a step.")
