"""
02  Do the block clocks jitter?  Proper time as a count on random blocks.

Ali's picture: each block counts its own changes, and time is that count. On randomly
scattered blocks (the causal-set version, the only one that keeps relativity, Phase 6),
a free-falling clock is a chain of blocks, and the longest chain between two events is
the discrete proper time (Brightwell and Gregory, PRL 66, 260, 1991). The count along it
is a whole number that fluctuates from one scattering to the next. That fluctuation is
intrinsic clock noise: a prediction specific to "time = the count".

  A. Measure mean and spread of the longest chain in a causal diamond, in 1+1, 2+1, 3+1,
     as the number of blocks grows. Fit spread ~ (mean)^chi.  [numerical]
     Control: 1+1 is the Hammersley / longest increasing subsequence problem, where
     chi = 1/3 exactly (Baik, Deift, Johansson, JAMS 12, 1119, 1999).  [published]
  B. Two arms of an interferometer: chains forced through two separated midpoints.
     Are the two counts' fluctuations independent?  [numerical]
  C. Variant: every block ticks on its own (independent Poisson clocks), chi = 1/2.
  Output saved to results_clock_noise.json for the summary scripts.
"""
import json, numpy as np, numba as nb
from math import gamma, pi
from bisect import bisect_left
rng = np.random.default_rng(2026)

def sprinkle(N, d, rng):
    """Poisson-ish: exactly N points uniform in the causal diamond of height 1 in d-dim Minkowski."""
    out = np.empty((0, d))
    while len(out) < N:
        x = rng.uniform(-0.5, 0.5, size=(3*N, d)); x[:, 0] += 0.5
        r = np.linalg.norm(x[:, 1:], axis=1) if d > 1 else 0
        ok = (r < x[:, 0]) & (r < 1 - x[:, 0])
        out = np.vstack([out, x[ok]])
    out = out[:N]
    return out[np.argsort(out[:, 0])]

@nb.njit(cache=True)
def longest_chain(P):
    """P sorted by time. Longest chain from the bottom tip (0,0..) to the top tip (1,0..)."""
    N, d = P.shape
    L = np.zeros(N, np.int64)
    best = 0
    for i in range(N):
        ti = P[i, 0]
        # bottom tip precedes every point in the diamond
        m = 0
        for j in range(i):
            dt = ti - P[j, 0]
            if dt <= 0: continue
            r2 = 0.0
            for k in range(1, d):
                dx = P[i, k] - P[j, k]; r2 += dx*dx
            if dt*dt > r2 and L[j] > m: m = L[j]
        L[i] = m + 1
        if L[i] > best: best = L[i]   # every point precedes the top tip
    return best

@nb.njit(cache=True, parallel=True)
def many_chains(Ps):
    out = np.zeros(len(Ps), np.int64)
    for s in nb.prange(len(Ps)):
        out[s] = longest_chain(Ps[s])
    return out

def lis_2d(N, rng):
    """1+1: in light-cone coordinates the diamond is a square; longest chain = longest
    increasing subsequence of a random permutation (patience sorting, O(N log N))."""
    u = rng.random(N); v = rng.random(N)
    seq = v[np.argsort(u)]
    piles = []
    for x in seq:
        k = bisect_left(piles, x)
        if k == len(piles): piles.append(x)
        else: piles[k] = x
    return len(piles)

res = {}
print("A. Longest chain (block-clock count) in a causal diamond  [numerical]")
print("   d = spacetime dimension; N = blocks in the diamond; L = count; chi from spread ~ mean^chi")
# 1+1 with LIS: large N
d = 2
Ns = [1000, 4000, 16000, 64000, 256000, 1000000]
rows = []
for N in Ns:
    S = 400 if N <= 64000 else (120 if N <= 256000 else 40)
    Ls = np.array([lis_2d(N, rng) for _ in range(S)])
    rows.append((N, Ls.mean(), Ls.std(ddof=1), S))
    print(f"   d=2  N={N:8d}  samples={S:4d}  mean L={Ls.mean():8.2f} (2 sqrt N = {2*np.sqrt(N):8.2f})  spread={Ls.std(ddof=1):6.3f}")
res["d2"] = rows

for d, Ns in [(3, [1000, 2000, 4000, 8000, 16000, 32000, 64000]),
              (4, [1000, 2000, 4000, 8000, 16000, 32000, 64000, 128000])]:
    rows = []
    for N in Ns:
        S = 240 if N <= 16000 else (96 if N <= 64000 else 40)
        Ps = [sprinkle(N, d, rng) for _ in range(S)]
        Ls = many_chains(np.stack(Ps))
        rows.append((N, Ls.mean(), Ls.std(ddof=1), S))
        print(f"   d={d}  N={N:8d}  samples={S:4d}  mean L={Ls.mean():8.2f}  L/N^(1/d)={Ls.mean()/N**(1/d):.3f}  spread={Ls.std(ddof=1):6.3f}")
    res[f"d{d}"] = rows

print("\n   Fits (largest sizes, where the chain is long):")
fits = {}
for key in ("d2", "d3", "d4"):
    a = np.array(res[key], float)
    sel = a[-5:] if key != "d2" else a[-4:]
    lm, ls = np.log(sel[:, 1]), np.log(sel[:, 2])
    chi, c0 = np.polyfit(lm, ls, 1)
    # bootstrap-like error from the standard error of the spread: sigma_s/s ~ 1/sqrt(2(S-1))
    w = np.sqrt(2*(sel[:, 3]-1))
    chi_w, c0_w = np.polyfit(lm, ls, 1, w=w)
    cov = np.polyfit(lm, ls, 1, w=w, cov='unscaled')[1]
    err = np.sqrt(cov[0, 0])
    fits[key] = dict(chi=float(chi_w), chi_err=float(err), amp=float(np.exp(c0_w)))
    print(f"   {key}: spread ~ {np.exp(c0_w):.3f} * (mean L)^chi,  chi = {chi_w:.3f} +/- {err:.3f}")
print("   Control: d=2 should give chi = 1/3 (Baik-Deift-Johansson); finite sizes read a little low.")
print("   Expectation for d = 3, 4: KPZ class of directed polymers with 1, 2, 3 transverse")
print("   directions: chi ~ 1/3, ~0.24, ~0.18 (published numerics on lattice polymers,")
print("   e.g. Kim, Moore, Bray PRA 44, 2345, 1991; Marinari, Pagnani, Parisi, J Phys A 33, 8181, 2000).")
res["fits"] = fits

print("\nB. Two interferometer arms: chains forced through midpoints offset by +/- x  [numerical]")
@nb.njit(cache=True)
def chain_via(P, mx):
    """Longest chain bottom tip -> M=(0.5, mx, 0..) -> top tip, using only points in each half."""
    N, d = P.shape
    L1 = np.zeros(N, np.int64); L2 = np.zeros(N, np.int64)
    # first half: points in J-(M)
    b1 = 0
    for i in range(N):
        dt = 0.5 - P[i, 0]
        r2 = (P[i, 1]-mx)**2
        for k in range(2, d): r2 += P[i, k]**2
        if not (dt > 0 and dt*dt > r2): continue
        m = 0
        for j in range(i):
            dtt = P[i, 0] - P[j, 0]
            if dtt <= 0 or L1[j] == 0: continue
            rr = 0.0
            for k in range(1, d): rr += (P[i, k]-P[j, k])**2
            if dtt*dtt > rr and L1[j] > m: m = L1[j]
        L1[i] = m + 1
        if L1[i] > b1: b1 = L1[i]
    # second half: points in J+(M), chain from M upward (top tip follows everything)
    b2 = 0
    for i in range(N):
        dt = P[i, 0] - 0.5
        r2 = (P[i, 1]-mx)**2
        for k in range(2, d): r2 += P[i, k]**2
        if not (dt > 0 and dt*dt > r2): continue
        m = 0
        for j in range(i):
            dtt = P[i, 0] - P[j, 0]
            if dtt <= 0 or L2[j] == 0: continue
            rr = 0.0
            for k in range(1, d): rr += (P[i, k]-P[j, k])**2
            if dtt*dtt > rr and L2[j] > m: m = L2[j]
        L2[i] = m + 1
        if L2[i] > b2: b2 = L2[i]
    return b1 + b2

@nb.njit(cache=True, parallel=True)
def arms(Ps, x):
    S = Ps.shape[0]
    a = np.zeros(S, np.int64); b = np.zeros(S, np.int64)
    for s in nb.prange(S):
        a[s] = chain_via(Ps[s], x); b[s] = chain_via(Ps[s], -x)
    return a, b

armres = {}
for d, N, S in [(2, 20000, 300), (4, 32000, 160)]:
    Ps = np.stack([sprinkle(N, d, rng) for _ in range(S)])
    out = []
    for x in (0.0, 0.01, 0.03, 0.1, 0.2, 0.35):
        a, b = arms(Ps, x)
        va, vb, vd = a.var(ddof=1), b.var(ddof=1), (a-b).var(ddof=1)
        ratio = vd/(va+vb) if va+vb > 0 else 0.0
        out.append((x, float(ratio)))
        print(f"   d={d} N={N} offset x={x:5.2f} (diamond half-width 0.5): var(difference)/(var1+var2) = {ratio:.3f}")
    armres[f"d{d}"] = out
print("   Ratio 0 = the arms jitter together (no effect); 1 = independent (full effect).")
res["arms"] = armres

print("\nC. Variant: every block a free-running Poisson clock (no light-speed coupling)  [exact]")
print("   Count after N expected ticks has spread sqrt(N) exactly, so chi = 1/2 (random walk).")
print("   In Ali's model the light-speed rule ties neighbours (gap <= 1, Lean path_lag_bound), so")
print("   this variant is not his rule; it is kept as the 'naive grainy clock' comparison.")

json.dump(res, open(__file__.replace("02_clock_noise.py", "results_clock_noise.json"), "w"), indent=1)
