"""
06  Red team: does "start at zero" smuggle in the Past Hypothesis?

Scripts 01 and 05 found: the arrow needs (i) a small start, (ii) growth, and (iii) newborn
blocks that are blank. Here each hidden assumption is attacked.

  A. Birth rule. What if new blocks are not born blank?  blank / uniform 'vacuum' value /
     copy of the neighbouring line / random content.
  B. Coarse-graining. Does the arrow depend on how we lump microstates into macrostates?
     (i) rename the 256 values at random before binning; (ii) a coarse-graining tailored to
     the final microstate, different at every block.
  C. Is the growth law itself time-symmetric? Run a grown universe exactly backward (content
     rule backward, and newborn lines removed when they are due), then again with ONE block
     changed by one unit.
"""
import numpy as np
from tools import step, coarse_entropy, insert_lines, Q, LNB, F_chaotic

rng = np.random.default_rng(23)
h = 0.01

print("A. Birth rule under Hubble growth (h = 0.01), from one seed, grown to 300 then measured")
for birth in ("blank", "vacuum", "copy", "random"):
    z = np.zeros((48, 48), np.int64); n = z.copy(); n[24, 24] = 1
    p = z
    while n.shape[0] < 300:
        p, n = step(p, n, Q); p, n = insert_lines(p, n, rng, h, birth)
    pr, rel = [], []
    for k in range(60):
        if k % 3 == 0:
            S0, _, _, _ = coarse_entropy(n); p, n = step(p, n, Q); S1, Sm, _, _ = coarse_entropy(n)
            pr.append((S1 - S0) / n.size); rel.append(S1 / Sm)
        else:
            p, n = step(p, n, Q)
        p, n = insert_lines(p, n, rng, h, birth)
    print(f"   {birth:7s}: S/S_max {np.mean(rel):.4f}; production per block per step {np.mean(pr):+.5f} +- {np.std(pr)/np.sqrt(len(pr)):.5f}")
print("   Blank or any uniform 'vacuum' birth keeps the arrow. Random births kill it. Copying the")
print("   neighbouring line leaves only a tenth of it: the copy has the same histogram as its neighbour,")
print("   so little looks unmixed, even though the fine-grained entropy is still exactly 0.")
print("   So the Past Hypothesis is not removed; it is moved into the birth rule: every new block must")
print("   be born in the one empty state. In field theory this is the standard assumption that new")
print("   short-wavelength modes start in their vacuum (Bunch-Davies; its trans-Planckian worry:")
print("   Martin and Brandenberger 2001).  [numerical + published]")

print("\nB. Coarse-graining")
L = 256
z = np.zeros((L, L), np.int64); seed = z.copy(); seed[L // 2, L // 2] = 1
hist = [(z, seed)]
p, n = z, seed
for t in range(300):
    p, n = step(p, n, Q); hist.append((p, n))
perms = [np.arange(Q)] + [rng.permutation(Q) for _ in range(3)]
print("   (i) values renamed at random before binning: S/S_max at t = 0, 50, 150, 300")
for k, pm in enumerate(perms):
    row = [coarse_entropy(pm[hist[t][1]])[0] / coarse_entropy(pm[hist[t][1]])[1] for t in (0, 50, 150, 300)]
    print(f"      {'identity' if k == 0 else 'random renaming '+str(k):18s}: " + "  ".join(f"{v:.3f}" for v in row))
print("   Same start (zero) and same rise under every renaming: the start is low because it is UNIFORM,")
print("   not because '0' is special. (The small spread at t = 300 is the unfinished corners of the box.)")
print("   ", end="")
print("[numerical; exact for the start: a uniform state is one macrostate in any partition, Lean: uniform_one_macrostate]")
final = hist[300][1]
def tailored(x):      # 2 classes per block: 'equals the final value here' or not
    return np.where(x == final, 0, 255)
row = [coarse_entropy(tailored(hist[t][1]))[0] / coarse_entropy(tailored(hist[t][1]))[1] for t in (0, 50, 150, 299, 300)]
print("   (ii) coarse-graining tailored to the final microstate (a different lumping at every block):")
print("        S/S_max at t = 0, 50, 150, 299, 300: " + "  ".join(f"{v:.3f}" for v in row))
print("   With a lumping that knows the answer, entropy never rises and drops to zero at the end: no")
print("   forward arrow at all (the maximum for 2 classes is 0.333 here).")
print("   The arrow exists only for a lumping that is the same everywhere and blind to the particular")
print("   history (local, translation-invariant). That is a choice, standard in statistical mechanics")
print("   (Jaynes 1965; Albert 2000), and it is part of what the Past Hypothesis needs too.  [numerical + published]")

print("\nC. Running a grown universe backward")
def grow_with_log(T, h):
    z = np.zeros((48, 48), np.int64); n = z.copy(); n[24, 24] = 1; p = z
    log = []
    for t in range(T):
        p, n = step(p, n, Q)
        ev = []
        for axis in (0, 1):
            for _ in range(rng.poisson(h * n.shape[axis])):
                pos = int(rng.integers(1, n.shape[axis]))
                p = np.insert(p, pos, 0, axis=axis); n = np.insert(n, pos, 0, axis=axis)
                ev.append((axis, pos))
        log.append(ev)
    return p, n, log
def run_back(p, n, log):
    """Exact time reverse: undo births in reverse order (a line may vanish only if blank), then
    step the content rule backward: prev_before = F(prev) - now."""
    bad = 0
    for ev in reversed(log):
        for axis, pos in reversed(ev):
            lp, ln = np.take(p, pos, axis=axis), np.take(n, pos, axis=axis)
            if (lp != 0).any() or (ln != 0).any():
                bad += 1
            p = np.delete(p, pos, axis=axis); n = np.delete(n, pos, axis=axis)
        p, n = (F_chaotic(p, Q) - n) % Q, p
    return p, n, bad
p, n, log = grow_with_log(250, h)
nlines = sum(len(e) for e in log)
p0, n0, bad = run_back(p.copy(), n.copy(), log)
print(f"   exact reverse of {nlines} births over 250 steps: lines not blank when due to vanish = {bad}; ends at the")
print(f"   single seed again: {(n0 != 0).sum() + (p0 != 0).sum()} nonzero block(s)")
p2 = p.copy(); i, j = rng.integers(p.shape[0]), rng.integers(p.shape[1]); p2[i, j] = (p2[i, j] + 1) % Q
p0, n0, bad = run_back(p2, n.copy(), log)
print(f"   same, with one block changed by one unit: lines not blank when due = {bad} of {nlines}; nonzero blocks")
print(f"   at the end = {(n0 != 0).sum() + (p0 != 0).sum()}")
print("   The backward history exists only for an exact, conspiratorial state. One unit of error and the")
print("   backward law ('blank lines vanish') can no longer be applied without destroying information.")
print("   So the growth law is NOT time-symmetric: forward, birth is defined on every state; backward,")
print("   'unbirth' is defined only on the measure-zero set of states that arose from growth.")
print("   (Lean: grow_injective, grow_not_surjective, delete_not_injective)  [numerical + Lean]")
