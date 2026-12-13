"""
01  Is the start low-entropy because the state space is small?  (Frautschi / Layzer test)

Same content rule as Phases 6-8 (reversible, chaotic, mod 256), 8-bin coarse entropy
per 16x16 patch.  The universe starts as ONE block (the seed, the first +1).

Three ways for the universe to grow:
  A. Edge growth only: blocks are added at the outer edge at light speed (a diamond of
     radius t).  Nothing is added inside.
  B. Hubble growth: new blank rows/columns are born everywhere inside at rate h per block
     per step (h*L rows and h*L columns per step), as in an expanding universe.
  C. No growth: a fixed box, seeded at its centre.

For each we track the actual coarse entropy S, the maximum S_max = N ln 8, and the gap.
Then we test the obvious prediction for B: the fraction of the maximum that is missing
should settle at about  b*tau / (1 + b*tau),  where b = 2h is the fraction of blocks born
per step and tau is how long a newborn blank line takes to mix (measured separately).
"""
import numpy as np
from tools import step, coarse_entropy, insert_lines, diamond, Q, LNB

rng = np.random.default_rng(1)

print("A. Edge growth only (diamond of radius t), seed at the centre")
L = 448
prev = np.zeros((L, L), np.int64); now = prev.copy(); now[L // 2, L // 2] = 1
print("    t    blocks N   S/S_max   gap (nats)   gap per edge block")
for t in range(1, 201):
    prev, now = step(prev, now, Q)
    if t in (25, 50, 100, 150, 200):
        m = diamond(L, t)
        S, Smax, _, _ = coarse_entropy(now, m)
        edge = 4 * t
        print(f"  {t:4d}  {m.sum():9d}   {S/Smax:6.3f}   {Smax-S:10.0f}   {(Smax-S)/edge:8.2f}")
print("  Relative gap shrinks like 1/t; absolute gap grows like t (the perimeter).")
print("  The gap is a skin of fresh blocks at the edge: the interior reaches its maximum and")
print("  its arrow dies. Edge growth alone does NOT give an arrow inside.   [numerical]")

print("\nC. No growth: fixed 256x256 box, seed at the centre")
L = 256
prev = np.zeros((L, L), np.int64); now = prev.copy(); now[L // 2, L // 2] = 1
for t in range(1, 601):
    prev, now = step(prev, now, Q)
    if t in (50, 150, 300, 450, 600):
        S, Smax, _, _ = coarse_entropy(now)
        print(f"   t={t:3d}: S/S_max = {S/Smax:6.3f}")
print("  Entropy starts at 0 and climbs to the maximum; then the arrow is over.  [numerical]")

print("\nMixing time tau of a newborn blank line in a mixed region")
L = 128
prev = rng.integers(Q, size=(L, L)); now = rng.integers(Q, size=(L, L))
for _ in range(50):
    prev, now = step(prev, now, Q)
S0, Smax, _, _ = coarse_entropy(now)
taus = []
for trial in range(40):
    p, n = prev.copy(), now.copy()
    r = rng.integers(L)
    p[r, :] = 0; n[r, :] = 0
    d = []
    for t in range(12):
        S, _, _, _ = coarse_entropy(n)
        d.append(S0 - S)
        p, n = step(p, n, Q)
    d = np.array(d)
    taus.append(d.sum() / d[0])   # integral of the decay / initial deficit
tau = float(np.mean(taus))
print(f"   deficit of one blank line, decay integral / initial = tau = {tau:.2f} +- {np.std(taus)/np.sqrt(len(taus)):.2f} steps")
for trial in range(1):
    pass
print(f"   (initial deficit per blank block {d[0]/L:.2f} nats of ln8 = {LNB:.2f})")

print("\nB. Hubble growth from one seed: new blank lines born inside at rate h")
D = tau * d[0] / L          # nats*steps of missing entropy per newborn block
print(f"   prediction: missing fraction = b * D / ln8, with b = 2h newborn blocks per block per step")
print(f"   and D = tau * (initial deficit per blank block) = {D:.2f} nats*steps   [estimate]")
print("     h      L at end   late S/S_max   missing fraction   prediction   late production/block/step   prediction 2h*d0")
for h in (0.002, 0.005, 0.01, 0.02, 0.04):
    L0 = 48
    prev = np.zeros((L0, L0), np.int64); now = prev.copy(); now[L0 // 2, L0 // 2] = 1
    t = 0
    while now.shape[0] < 360:                       # grow up first
        prev, now = step(prev, now, Q); prev, now = insert_lines(prev, now, rng, h, "blank"); t += 1
    W = int(max(10, min(150, 0.6 / h)))             # measuring window (size grows < e^0.6 per axis)
    rel, prod = [], []
    for k in range(W):
        meas = (k % 3 == 0)
        if meas:
            S_b, _, _, _ = coarse_entropy(now)
        prev, now = step(prev, now, Q)
        if meas:
            S_a, _, _, _ = coarse_entropy(now)
            prod.append((S_a - S_b) / now.size)
        prev, now = insert_lines(prev, now, rng, h, "blank")
        if meas:
            S2, Smax2, _, _ = coarse_entropy(now); rel.append(S2 / Smax2)
    pred = 2 * h * D / LNB
    print(f"   {h:5.3f}    {now.shape[0]:5d}       {np.mean(rel):6.4f}          {1-np.mean(rel):6.4f}        {pred:6.4f}       {np.mean(prod):+.4f} +- {np.std(prod)/np.sqrt(len(prod)):.4f}        {2*h*d[0]/L:+.4f}")
print("  For slow growth (h <= 0.02) the missing fraction stays small and fixed while the universe")
print("  grows, so the absolute gap grows with the size of the universe, and every patch keeps")
print("  making entropy at the rate  (newborn blocks per step) x (deficit of one newborn block).")
print("  The arrow's strength is set by the growth rate.  [numerical; the formula is an estimate that")
print("  matches to ~10-40%]")
print("  Fast growth (h = 0.04): the seed's activity cannot keep up with the stretching, so whole")
print("  regions are born and stay blank: a cosmic horizon. The gap there is mostly untouched space.  [numerical]")
print("  Same idea as Frautschi (Science 217, 593, 1982) and Layzer (1975).  [published]")
print("\nFine-grained entropy in all three cases: exactly 0 at every step (known seed, one-to-one")
print("rule, one-to-one growth).  The arrow lives only in the coarse entropy.  [Lean: seed_fine_entropy_zero]")
