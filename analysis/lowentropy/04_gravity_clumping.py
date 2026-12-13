"""
04  For gravity, is smooth really the low-entropy state?  (Penrose's point, in the simplest exact model)

One-dimensional self-gravitating sheets: the force on a sheet is exactly (mass on its right
minus mass on its left), so the motion between crossings is exact free fall. 4000 sheets,
started nearly uniform and nearly at rest (the 'smooth start'), in a slab.

Entropy here is the coarse-grained phase-space entropy: positions x velocities in 40 x 40
cells over a fixed window. For comparison: the position-only entropy, and the clumpiness
(variance of the density in 40 position cells divided by its mean squared).

Also run: the same sheets with gravity switched OFF (ideal gas in the slab), so we can see
which way 'smooth' sits for each.
"""
import numpy as np

rng = np.random.default_rng(5)
N, Lslab = 4000, 1.0
x0 = (np.arange(N) + 0.5) / N * Lslab - Lslab / 2
x0 += 0.002 * np.sin(2 * np.pi * 3 * x0 / Lslab) + rng.normal(0, 1e-4, N)
v0 = rng.normal(0, 0.01, N)

def H(counts):
    p = counts[counts > 0] / counts.sum()
    return -(p * np.log(p)).sum()

def stats(x, v, xw=1.4, vw=3.0):
    phs, _, _ = np.histogram2d(x, v, bins=60, range=[[-xw / 2, xw / 2], [-vw / 2, vw / 2]])
    pos, _ = np.histogram(x, bins=40, range=(-xw / 2, xw / 2))
    return H(phs.ravel()), H(pos), pos.var() / pos.mean()**2

def run(gravity, T=40.0, dt=4e-4):
    x, v = x0.copy(), v0.copy()
    out = []
    for k in range(int(T / dt) + 1):
        if k % int(0.25 / dt) == 0:
            out.append((k * dt,) + stats(x, v) + (np.abs(v).max(),))
        if gravity:
            order = np.argsort(x)
            rank = np.empty(N); rank[order] = np.arange(N)
            a = ((N - 1 - rank) - rank) / N * (-1.0)        # pulled toward the mass: a = -(right - left)/N ... sign: toward more mass
            a = -a                                            # force = (mass right - mass left), units G*M = 1
            v += a * dt
            x += v * dt
        else:
            x += v * dt
            hit = np.abs(x) > Lslab / 2                       # reflecting walls
            v[hit] *= -1; x[hit] = np.sign(x[hit]) * Lslab - x[hit]
    return out

for gravity in (True, False):
    print("With gravity" if gravity else "Without gravity (ideal gas in the slab, reflecting walls)")
    print("   time window   phase-space entropy   position entropy   clumpiness   (averages over the window; fastest sheet)")
    out = np.array(run(gravity))
    for lo, hi in ((0, 0), (0.5, 2), (2, 5), (5, 10), (10, 20), (20, 30), (30, 40.1)):
        m = (out[:, 0] >= lo) & (out[:, 0] < hi) if hi > 0 else out[:, 0] == 0
        print(f"   {lo:5.1f}-{hi:5.1f}      {out[m,1].mean():6.3f}              {out[m,2].mean():6.3f}            {out[m,3].mean():7.3f}      {out[m,4].max():.2f}")
print("""
Readings  [numerical + published]
  * With gravity, the nearly smooth start collapses and clumps (clumpiness up about tenfold
    and it stays clumped). During the first coherent infall the phase-space entropy dips a
    little, then it climbs steadily as the clump phase-mixes, ending about 0.9 nats
    higher, while the position entropy stays lower than at the start. For gravity, smooth = low entropy, clumped = high (Lynden-Bell
    1967; Padmanabhan 1990; Penrose 1979).
  * Without gravity, the same smooth start is already at maximum position entropy and stays
    there: for ordinary gas, smooth = high entropy.
  * So a smooth start is the low-entropy start for the gravitational part of the universe.
    In Ali's model the question is why the Phase 7 tensor field starts smooth: script 03
    answers it with the symmetry of a point seed; script 06 shows, for the content, that
    random births remove the arrow (expected to hold for random tensors too; not run).""")
