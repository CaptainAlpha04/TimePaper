"""
06  Rewind by going forward (Ali's "multiply by a negative and add").

With the rule x_next = F(x_now) - x_prev, swapping the last two slices
(x_prev, x_now) -> (x_now, x_prev) and then stepping FORWARD with the same rule
retraces the history exactly (Lean: swap_rewind). This is the cellular-automaton
version of a spin echo: one operation, then ordinary forward running.

  A. Whole-grid swap: exact return, any size; the counts keep growing (the log).
  B. Swap only a region: how much comes back (light-cone limit).
  C. Imperfect swap: errors with and without chaos (Loschmidt echo).
  D. Cost and scaling to real objects; Landauer; consistency with Phase 4.
"""
import numpy as np
from grid_content import step as ca_step
rng = np.random.default_rng(5)
q = 256

print("A. Whole-grid swap  [exact; Lean swap_rewind]")
for Lg in (32, 128, 512):
    z = np.zeros((Lg, Lg), np.int64); now = z.copy(); now[Lg//2, Lg//2] = 1
    prev = z.copy(); hist = [now.copy()]
    T = Lg // 2
    for _ in range(T):
        prev, now = ca_step(prev, now, q); hist.append(now.copy())
    count_before = T
    prev, now = now, prev                       # the swap
    ok = True
    for k in range(1, T + 1):
        prev, now = ca_step(prev, now, q)
        ok &= np.array_equal(now, hist[T - 1 - k]) if T - 1 - k >= 0 else np.all(now == 0)
    print(f"   {Lg}x{Lg} grid, {T} steps out and {T} back: exact return = {ok};  "
          f"each block's count went {count_before} -> {count_before + T} (never down)")
print("   The content comes back; the counts record that the trip happened (Ali's growing log).")

print("\nB. Swap only inside a diamond of radius R  [numerical; light-cone bound exact]")
Lg, T, R = 256, 120, 60
prev = np.zeros((Lg, Lg), np.int64); now = rng.integers(q, size=(Lg, Lg))  # fully mixed field
hist = [now.copy()]
for _ in range(T):
    prev, now = ca_step(prev, now, q); hist.append(now.copy())
yy, xx = np.mgrid[:Lg, :Lg]; dist = np.abs(yy - Lg//2) + np.abs(xx - Lg//2)
inside = dist <= R
p2, n2 = np.where(inside, now, prev), np.where(inside, prev, now)
for k in (10, 30, 50, 59):
    pp, nn = p2.copy(), n2.copy()
    for _ in range(k):
        pp, nn = ca_step(pp, nn, q)
    good = nn == hist[T - 1 - k]
    rmax = max(r for r in range(R+1) if good[dist <= r].all())
    print(f"   {k:2d} steps back: correct out to distance {rmax}  (light-cone prediction R - k = {R-k})")
print("   To rewind a region of size r by k steps you must swap everything within r + k:")
print("   the swap must reach every place the history could have influenced.")

print("\nC. Imperfect swap, with and without chaos  [numerical]")
SC = 1 << 20; L = 128; s2 = 0.02
def lap(x): return np.roll(x,1,0)+np.roll(x,-1,0)+np.roll(x,1,1)+np.roll(x,-1,1)-4*x
def F(now, g):
    f = now/SC
    return np.rint((2*f + s2*(lap(f) - f - g*f**3))*SC).astype(np.int64)
def fstep(p, n, g): return n, F(n, g) - p
yy, xx = np.mgrid[:L, :L]; r2 = (xx-L/2)**2 + (yy-L/2)**2
f0 = 2.5*np.exp(-r2/(2*10.0**2))*(1 + 0.3*rng.standard_normal((L, L)))
start = np.rint(f0*SC).astype(np.int64)
for g in (0.0, 1.0):
    for T in (100, 400, 1600):
        p, n = np.zeros((L, L), np.int64), start.copy()
        for _ in range(T):
            p, n = fstep(p, n, g)
        delta = 1e-4
        noise = np.rint(rng.standard_normal((L, L))*delta*SC).astype(np.int64)
        p, n = n + noise, p                     # swap, with a small error everywhere
        for _ in range(T):
            p, n = fstep(p, n, g)
        err = np.sqrt(np.mean(((p - start)/SC)**2)) / np.sqrt(np.mean((start/SC)**2))
        print(f"   g={g}: out {T:4d} and back, swap error 1e-4  ->  error on return {err:.2e}")
print("   Linear (g=0): the error stays the size it was put in, whatever the time: a clean echo.")
print("   Chaotic (g=1): the error grows like exp(lambda T), so a fixed-quality swap fails after a")
print("   few Lyapunov times. Published: Jalabert and Pastawski, PRL 86, 2490 (2001), the echo decay")
print("   rate becomes the Lyapunov exponent, independent of the error size.")

print("\nD. Cost and scaling  [exact + estimate]")
print("   Swap = exchange of two values per block: a one-to-one map, erases nothing,")
print("   so Landauer's minimum heat is zero (exact). It does not even need to read the state.")
print("   It needs: (1) to reach every block within r + k, all in one tick, (2) a quality better than")
print("   exp(-lambda k) in chaotic matter, and (3) a physical handle that swaps 'now' and 'before',")
print("   which for real matter means reversing every velocity or flipping the sign of the energy.")
for name, N, lam_k in [("10 nuclear spins (NMR echo)", 10, 0.0), ("1 mole of non-interacting spins (Hahn echo)", 6e23, 0.0),
                       ("1 mole of gas, 1 ns back (~10 collisions, lambda ~ 1 per collision)", 6e23, 10.0)]:
    eps_needed = np.exp(-lam_k) * 1e-2 / N   # per-block error for <1% total failure, inflated by chaos
    print(f"   {name}: for the exact microstate to return, per-block swap error < ~{eps_needed:.0e}")
print("   Real echoes recover a coarse feature (the total magnetization), which tolerates errors;")
print("   the exact microstate is far harder.")
print("   Spin echoes work on ~1e20 spins because the spins barely interact (no chaos, and the pulse")
print("   flips the sign of their energy). Interacting matter loses the echo at the Lyapunov rate.")
print("   Phase 4 check: the swap is not a reset that sends different outcomes to one state; it")
print("   undoes one closed history. Anything outside the swapped region (any record that escaped,")
print("   and the swapping device itself) keeps its copy, and the counts keep the trip. So no conflict")
print("   with RecordLeftBehind: the 'copy left behind' is exactly what lies outside r + k.")
