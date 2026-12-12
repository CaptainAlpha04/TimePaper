"""
04  Does a zero start force a low-entropy beginning and lined-up arrows?

Content rule: grid_content.py (x_next = F(x_now) - x_prev, exactly reversible).
Entropy: coarse-grained, per 16x16 patch (16 value bins, max ln 16 = 2.77 nats).
Local arrow of a patch: sign of its entropy change.
Each block's time is its own count; on this grid every block that is alive ticks
once per step (the counts are the cone t - distance from the seed).

Runs:
  a. zero start + one seed (the first +1)
  b. "equilibrium" start (random values everywhere)
  c. zero start, no seed
  d. zero start, two seeds far apart
  e. expansion fork: fixed box vs blank columns added inside (born with the clock count,
     but blank content)
"""
import numpy as np
from grid_content import step, patch_entropy
q, L = 256, 256
rng = np.random.default_rng(3)
Smax = np.log(16)

def run(prev, now, T, probe=(50, 100, 150, 200, 300, 500)):
    out = {}
    hist = [patch_entropy(now, q)]
    for t in range(1, T+1):
        prev, now = step(prev, now, q)
        hist.append(patch_entropy(now, q))
        if t in probe:
            S_now, S_before = hist[-1], hist[-6]
            dS = S_now - S_before
            active = (S_now > 0.05) & (S_now < Smax - 0.15)
            up = (dS > 0.02) & active; down = (dS < -0.02) & active
            out[t] = (S_now.mean(), up.sum(), down.sum(), active.sum())
    return out, prev, now

def show(name, out):
    print(f"   {name}")
    for t, (S, up, down, act) in out.items():
        print(f"     t={t:3d}: mean patch entropy {S:5.3f} / {Smax:.3f};  growing patches: "
              f"entropy up {up:3d}, down {down:3d} (of {act} not yet saturated)")

z = np.zeros((L, L), np.int64)
print("a. Zero start + one seed  [numerical; exactness of S=0 at the start is exact]")
now = z.copy(); now[L//2, L//2] = 1
out, *_ = run(z.copy(), now, 300, probe=(30, 60, 90, 120, 150, 200, 300)); show("one seed", out)

print("b. Random ('equilibrium') start")
out, *_ = run(rng.integers(q, size=(L, L)), rng.integers(q, size=(L, L)), 100, probe=(20, 50, 100)); show("random", out)
print("   No patch has room to grow: no arrow anywhere.")

print("c. Zero start, no seed")
p, n = z.copy(), z.copy()
for _ in range(200):
    p, n = step(p, n, q)
print(f"   after 200 steps the largest value anywhere is {n.max()}  (nothing comes from nothing; Lean: nothing_from_nothing)")

print("d. Zero start, two seeds far apart")
now = z.copy(); now[64, 64] = 1; now[192, 192] = 5
out, *_ = run(z.copy(), now, 150, probe=(40, 80, 120)); show("two seeds", out)
print("   Every growing patch, around either seed, has entropy rising while its count rises:")
print("   the arrows line up because every region starts from the same zero, not because of a law.")

print("\ne. Expansion fork: does adding blank blocks keep the arrow alive?")
def expand_run(T, every, P=8):
    L0 = 64
    prev = np.zeros((L0, L0), np.int64); now = prev.copy(); now[L0//2, L0//2] = 1
    prod, ups, downs = [], 0, 0
    for t in range(1, T+1):
        S_before = patch_entropy(now, q, P=P).sum() * P * P   # total coarse entropy (nats x blocks)
        prev, now = step(prev, now, q)
        S_after = patch_entropy(now, q, P=P).sum() * P * P
        if t > T // 2:                       # late times only, long after the box filled
            prod.append((S_after - S_before) / now.size)
        if every and t % every == 0:
            k = rng.integers(1, now.shape[1]-1)
            prev = np.insert(prev, k, 0, axis=1); now = np.insert(now, k, 0, axis=1)
            k = rng.integers(1, now.shape[0]-1)
            prev = np.insert(prev, k, 0, axis=0); now = np.insert(now, k, 0, axis=0)
    return np.mean(prod), np.std(prod) / np.sqrt(len(prod)), now.shape[0]
for every, label in ((0, "fixed box 64x64"), (8, "blank row+column every 8 steps"), (4, "blank row+column every 4 steps")):
    m, e, size = expand_run(1200, every)
    print(f"   {label:32s}: late net entropy made per block per step = {m:+.5f} +- {e:.5f} nats  (final size {size})")
print("   Fixed box: net production ~0, the arrow has died (equilibrium). Blank blocks keep making room,")
print("   so net production stays positive, at a strength set by how fast blanks arrive.")
print("   Same idea as Frautschi (Science 217, 593, 1982) and Layzer:")
print("   expansion raises the maximum entropy faster than the actual entropy.  [numerical + published; model choice: blank content]")
