"""
01  The growing grid, written precisely, and its first forks.

Model (choices marked):
  * Blocks sit on a grid (here 1D and 2D; 3D behaves the same). Block i keeps an
    integer count n_i >= 0, its own clock. Start: every n_i = 0 (no time).
  * Only +1: an event is n_i -> n_i + 1. Nothing ever decreases.
  * Comes alive through neighbours: a block at 0 may tick only if a neighbour
    is alive (n >= 1), except one seed block (the first +1).
  * Light speed: block i may tick from n to n+1 only if no neighbour has a count
    below n. This keeps |n_i - n_j| <= 1 for neighbours at all times.
  * No global clock: ticks happen in any order (synchronous, random order, or
    blocks with very different "eagerness").

Checks:
  A. the neighbour bound holds in every run, whatever the order;
  B. long-run tick rates are forced equal, even when blocks try at very different
     rates (so a fixed grid cannot show clock-rate differences, i.e. no
     gravitational time dilation);
  C. in "wall-clock" order the count surface is rough (KPZ class), but that
     roughness lives only in the wall clock, which the model does not have;
  D. expansion fork: a new block inserted inside at count 0, vs born with its
     neighbours' count, vs added at the edge.
"""
import numpy as np
rng = np.random.default_rng(1)

def neighbours_1d(N):
    return [[j for j in (i-1, i+1) if 0 <= j < N] for i in range(N)]

def can_tick(n, i, nb, seed):
    if n[i] == 0 and i != seed and not any(n[j] >= 1 for j in nb[i]):
        return False
    return all(n[j] >= n[i] for j in nb[i])

def run(N, steps, order, rates=None, seed=None):
    nb = neighbours_1d(N)
    seed = N // 2 if seed is None else seed
    n = np.zeros(N, dtype=np.int64)
    maxgap = 0
    for t in range(steps):
        if order == "sync":
            ok = [i for i in range(N) if can_tick(n, i, nb, seed)]
            for i in ok:
                n[i] += 1
        else:  # asynchronous: N random attempts per wall step
            for _ in range(N):
                if rates is None:
                    i = rng.integers(N)
                else:
                    i = rng.choice(N, p=rates)
                if can_tick(n, i, nb, seed):
                    n[i] += 1
        maxgap = max(maxgap, int(np.max(np.abs(np.diff(n)))))
    return n, maxgap

print("A. Neighbour bound |n_i - n_j| <= 1 under every tick order  [exact rule, numerical check]")
for order in ("sync", "random"):
    n, g = run(201, 300, order)
    print(f"   order={order:7s} max neighbour gap ever = {g}   counts: seed {n[100]}, edge {n[0]}")
N = 201
r = np.ones(N); r[:N//2] *= 10.0; r /= r.sum()
n, g = run(N, 300, "biased", rates=r)
print(f"   order=biased  (left half tries 10x more often) max gap = {g}")
print(f"   (early on, from the seed: left mean {n[:N//2].mean():.1f}, right {n[N//2+1:].mean():.1f}; the gap is capped by distance)")
# long run on a small grid, all blocks alive, left half 10x more eager
M = 21; nbm = neighbours_1d(M); m = np.ones(M, dtype=np.int64)
p = np.ones(M); p[:M//2] *= 10.0; p /= p.sum()
for i in rng.choice(M, size=400000, p=p):
    if all(m[j] >= m[i] for j in nbm[i]):
        m[i] += 1
left, right = m[:M//2].mean(), m[M//2+1:].mean()
print(f"B. Long run, 21 blocks, left half 10x more eager: left mean count {left:.1f}, right {right:.1f}, ratio {left/right:.4f}")
print(f"   max |n_i - n_j| over all pairs = {m.max()-m.min()} <= grid distance {M-1}  [Lean: path_lag_bound]")
print("   Long-run rates n_i/T -> same for every block: a fixed grid cannot show")
print("   different clock rates (no gravitational time dilation without the grid changing).  [exact]")

print("\nC. Wall-clock roughness of the count surface (random order, periodic, all alive)")
def kpz_width(N=2000, T=4000, reps=4):
    ws = np.zeros(T)
    for _ in range(reps):
        n = np.zeros(N, dtype=np.int64); n[1::2] = 1   # single-step initial condition
        for t in range(T):
            # each wall step: N random attempts; tick allowed iff n_i <= both neighbours
            idx = rng.integers(N, size=N)
            for i in idx:
                l, rr = n[i-1], n[(i+1) % N]
                if n[i] < l and n[i] < rr:   # local minimum can grow by 2 in the single-step model
                    n[i] += 2
            ws[t] += n.std()
    return ws / reps
ws = kpz_width(N=1000, T=3000, reps=4)
ts = np.arange(1, len(ws)+1)
sel = (ts > 300) & (ts < 3000)
beta = np.polyfit(np.log(ts[sel]), np.log(ws[sel]), 1)[0]
print(f"   width grows as t^beta with beta = {beta:.3f}  (KPZ value 1/3, Kardar-Parisi-Zhang 1986)  [numerical + published]")
print("   But: the causal order of events, (i,n) before (j,m) iff m - n >= d(i,j), is the same")
print("   for every tick order. The roughness lives in the wall clock, which the model does not")
print("   have, so it is not physical. Time itself stays a perfect crystal in this version.  [exact]")

print("\nD. Expansion fork: a new block inserted between two old blocks at count n0")
def insert_test(n0_mode, N=101, age=60, after=80):
    nb = neighbours_1d(N)
    n = np.full(N, age, dtype=np.int64)
    # insert block at the middle
    n = np.insert(n, N//2, 0 if n0_mode == "zero" else age)
    N2 = N + 1; nb = neighbours_1d(N2)
    frozen_hist = []
    for t in range(after):
        ok = [i for i in range(N2) if all(n[j] >= n[i] for j in nb[i]) and (n[i] > 0 or any(n[j] >= 1 for j in nb[i]))]
        frozen_hist.append(N2 - len(ok))
        for i in ok:
            n[i] += 1
    return n, frozen_hist
for mode in ("zero", "inherit"):
    n, fr = insert_test(mode)
    lost = (60 + 80) - n.min()
    print(f"   born at {'0' if mode=='zero' else 'neighbours count'}: max frozen blocks in one step = {max(fr)}, "
          f"ticks lost by the worst block = {lost}")
print("   Born at 0 inside an old region: it freezes a growing zone around it (a lag cone) until it")
print("   catches up, and every block within reach is set back for good. Broken for an old universe. [numerical]")
print("   Born with the neighbours' count: no defect. Added at the edge at 0: that is just the")
print("   region coming alive, already in the rule. So 'zero' happens once, at the start and the edge.  [model choice]")
