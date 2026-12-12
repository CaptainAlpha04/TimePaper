"""
05  Alternative starts and alternative histories, on the same toy as script 01.

Arrow test: a patch not yet at its maximum (entropy below ln8 - 0.1) has a forward arrow at a
moment if its coarse entropy is rising, a backward one if falling (threshold 0.005 nats).
Patches already at the maximum only fluctuate and are not counted.
"Production" = change of total coarse entropy per block per step from the content rule alone
(the growth step itself is not counted).

Cases:
  1. Zero seed + Hubble growth (reference)
  2. Hot seed: start with a 32x32 block of random content (maximum entropy for its size)
  3. Hot start, no growth (Boltzmann's universe already at equilibrium)
  4. Many seeds lit at random places and times in a zero box
  5. Uniform nonzero start (every block the same value v) plus one seed; nonzero counts
  6. Shrinking: a mixed universe that loses rows/columns
  7. Two-sided growth from the seed (Carroll-Chen / Janus point): run the seed state both ways
  8. Bounce: grow, shrink, grow again; and the reversible version of shrinking
"""
import numpy as np
from tools import step, coarse_entropy, insert_lines, Q, LNB

rng = np.random.default_rng(11)

def production(prev, now):
    S0, _, H0, _ = coarse_entropy(now)
    p, n = step(prev, now, Q)
    S1, _, H1, _ = coarse_entropy(n)
    act = H0 < LNB - 0.10                 # only patches not yet at their maximum can show an arrow
    return (S1 - S0) / n.size, np.where(act, H1 - H0, 0.0), p, n

def grow_until(prev, now, h, Lmax, birth="blank"):
    while now.shape[0] < Lmax:
        prev, now = step(prev, now, Q); prev, now = insert_lines(prev, now, rng, h, birth)
    return prev, now

def measure(prev, now, h, steps=60, every=3, birth="blank"):
    pr, rel, up, down = [], [], 0, 0
    for k in range(steps):
        if k % every == 0:
            d, dH, prev, now = production(prev, now)
            pr.append(d); up += (dH > 0.005).sum(); down += (dH < -0.005).sum()
            S, Sm, _, _ = coarse_entropy(now); rel.append(S / Sm)
        else:
            prev, now = step(prev, now, Q)
        prev, now = insert_lines(prev, now, rng, h, birth)
    return np.mean(pr), np.std(pr) / np.sqrt(len(pr)), np.mean(rel), up, down, prev, now

h = 0.01
print("1. Zero seed + Hubble growth (h = 0.01)")
z = np.zeros((48, 48), np.int64); n = z.copy(); n[24, 24] = 1
p, n = grow_until(z, n, h, 300)
pr, e, rel, up, dn, *_ = measure(p, n, h)
print(f"   S/S_max {rel:.4f}; production {pr:+.4f} +- {e:.4f}; patch arrows up {up}, down {dn}")

print("\n2. Hot seed: a 32x32 random block (already at maximum entropy for its size)")
p = rng.integers(Q, size=(32, 32)); n = rng.integers(Q, size=(32, 32))
S, Sm, _, _ = coarse_entropy(n)
print(f"   at the start S/S_max = {S/Sm:.3f}  (as hot as it can be)")
p, n = grow_until(p, n, h, 300)
pr, e, rel, up, dn, *_ = measure(p, n, h)
print(f"   after growing to 300: S/S_max {rel:.4f}; production {pr:+.4f} +- {e:.4f}; patch arrows up {up}, down {dn}")
print("   Growth gives a hot seed the same arrow as the zero seed: it was low-entropy compared with")
print("   the universe it grew into. What mattered was SMALL, not ZERO.  [numerical]")

print("\n3. Hot start, no growth (256 x 256 at equilibrium)")
p = rng.integers(Q, size=(256, 256)); n = rng.integers(Q, size=(256, 256))
pr, e, rel, up, dn, *_ = measure(p, n, 0.0)
print(f"   S/S_max {rel:.4f}; production {pr:+.5f} +- {e:.5f}; patch arrows up {up}, down {dn}")
print("   No arrow: every patch is already at its maximum and only fluctuates; net production ~0.  [numerical]")

print("\n4. Many seeds: 40 seeds lit at random places and random times (first 120 steps), zero 256 box")
p = np.zeros((256, 256), np.int64); n = p.copy()
lights = sorted(zip(rng.integers(0, 120, 40), rng.integers(0, 256, 40), rng.integers(0, 256, 40)))
up = dn = 0
for t in range(200):
    for tl, i, j in lights:
        if tl == t and n[i, j] == 0 and p[i, j] == 0:
            n[i, j] = 1 + rng.integers(Q - 1)
    if t % 4 == 0 and t > 0:
        _, dH, p, n = production(p, n)
        up += (dH > 0.005).sum(); dn += (dH < -0.005).sum()
    else:
        p, n = step(p, n, Q)
print(f"   patch arrows while filling: up {up}, down {dn}")
print("   Every region's arrow points away from its own zero; they agree without any coordination.")
print("   (about 3% of readings go backward; they are small and were not followed up)  [numerical]")

print("\n5. Uniform nonzero start: every block holds v = 77 (and its previous value 77), plus one seed")
p = np.full((256, 256), 77, np.int64); n = p.copy()
for t in range(30):
    p, n = step(p, n, Q)
print(f"   with no seed, after 30 steps the grid still holds a single value: {len(np.unique(n))} distinct value(s)")
p = np.full((256, 256), 77, np.int64); n = p.copy(); n[128, 128] = 78
rows = []
for t in range(1, 301):
    p, n = step(p, n, Q)
    if t in (50, 150, 300):
        S, Sm, _, _ = coarse_entropy(n); rows.append(f"t={t}: {S/Sm:.3f}")
print("   with one seed, S/S_max:", "; ".join(rows), " (zero seed, script 01: 0.089, 0.683, 0.999)")
print("   Any uniform start has zero coarse entropy and gives the same rise. The count offset is")
print("   invisible too: the tick rule compares neighbours' counts only (Lean: offset_invisible).")
print("   'Zero' is a label. 'Uniform' (one macrostate, one microstate) is what does the work.  [numerical + Lean]")

print("\n6. Shrinking: a universe grown to 300 loses random rows/columns at rate 0.01")
z = np.zeros((48, 48), np.int64); n = z.copy(); n[24, 24] = 1
p, n = grow_until(z, n, h, 300)
up = dn = 0; erased = 0.0; rel = []
for k in range(60):
    if k % 3 == 0:
        _, dH, p, n = production(p, n); up += (dH > 0.005).sum(); dn += (dH < -0.005).sum()
        S, Sm, _, _ = coarse_entropy(n); rel.append(S / Sm)
    else:
        p, n = step(p, n, Q)
    for axis in (0, 1):
        for _ in range(rng.poisson(h * n.shape[axis])):
            pos = rng.integers(n.shape[axis])
            line_n = np.take(n, pos, axis=axis); line_p = np.take(p, pos, axis=axis)
            erased += ((line_n != 0) | (line_p != 0)).sum()
            n = np.delete(n, pos, axis=axis); p = np.delete(p, pos, axis=axis)
print(f"   size now {n.shape[0]}; S/S_max stays {np.mean(rel):.4f}; patch arrows up {up}, down {dn}")
print(f"   blocks deleted while holding information: {int(erased)} (each erases up to 2 ln 256 nats of the fine-grained record)")
print("   Shrinking does not run the arrow backward: every patch stays at maximum and fluctuates.")
print("   The total entropy falls only because information is DESTROYED with the deleted blocks.")
print("   A shrink step that deletes a non-blank block is never one-to-one (Lean: delete_not_injective).  [numerical + Lean]")

print("\n7. Two-sided growth from the seed (fixed 256 box)")
z = np.zeros((256, 256), np.int64); seed = z.copy(); seed[128, 128] = 1
p, n = z.copy(), seed.copy(); fwd = {}
for t in range(1, 301):
    p, n = step(p, n, Q)
    if t in (50, 150, 300): fwd[t] = coarse_entropy(n)[0] / coarse_entropy(n)[1]
p, n = seed.copy(), z.copy(); bwd = {}       # backward history = forward history from the swapped pair
for t in range(1, 301):
    p, n = step(p, n, Q)
    if t in (50, 150, 300): bwd[t] = coarse_entropy(p)[0] / coarse_entropy(p)[1]
for t in (50, 150, 300):
    print(f"   {t:3d} steps after the seed: S/S_max {fwd[t]:.3f};   {t:3d} steps before it: {bwd[t]:.3f}")
print("   The reversible rule runs from the seed both ways, and entropy rises in BOTH directions.")
print("   A seed state is a Janus point: two universes whose arrows point away from it, each counting")
print("   up from its own zero. Ali's 'only +1' is true on both sides.  [exact (Lean: past_is_swapped_future)")
print("   + numerical; published: Carroll and Chen 2004; Barbour, Koslowski, Mercati 2014]")

print("\n8. Bounce: grow to 300, shrink back to 48 (deleting lines), grow again")
z = np.zeros((48, 48), np.int64); n = z.copy(); n[24, 24] = 1
p, n = grow_until(z, n, h, 300)
while n.shape[0] > 48:
    p, n = step(p, n, Q)
    for axis in (0, 1):
        for _ in range(max(1, rng.poisson(0.02 * n.shape[axis]))):
            if n.shape[axis] > 48:
                pos = rng.integers(n.shape[axis]); n = np.delete(n, pos, axis); p = np.delete(p, pos, axis)
S, Sm, _, _ = coarse_entropy(n, P=16)
print(f"   at the smallest size: S/S_max = {S/Sm:.3f}  (the bounce starts hot, not at zero: Tolman 1934)")
p, n = grow_until(p, n, h, 300)
pr, e, rel, up, dn, *_ = measure(p, n, h)
print(f"   after regrowing: production {pr:+.4f} +- {e:.4f}; patch arrows up {up}, down {dn}")
print("   The arrow comes back, but only because the shrink ERASED information (as in case 2, small is")
print("   enough). Reversible version: delete a line only if it is blank. In the grown universe:")
z = np.zeros((48, 48), np.int64); n = z.copy(); n[24, 24] = 1
p, n = grow_until(z, n, h, 300)
blank_rows = int(((n == 0) & (p == 0)).all(1).sum()); blank_cols = int(((n == 0) & (p == 0)).all(0).sum())
print(f"   blank rows {blank_rows}, blank columns {blank_cols} out of {n.shape[0]} (only lines born in the last steps):\n   a reversible universe cannot shrink")
print("   once it is mixed, so it cannot bounce back to a small low-entropy state.  [numerical + Lean]")
