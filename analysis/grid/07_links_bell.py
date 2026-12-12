"""
07  Entanglement links: Bell correlations without signalling?

Ali's rule: blocks that interacted share a link; linked blocks' outcomes match,
but the link carries no message. Which kind of link does that need?
  A. a link that is a shared value fixed at the interaction and carried at <= c
  B. a link that is a primitive correlation (a 'box' that only promises the statistics)
  C. how strong may such a box be? (no-signalling alone allows too much)
"""
import itertools, numpy as np
rng = np.random.default_rng(2)

print("A. Link = shared value set when the blocks met  [exact]")
best = -9
for a0, a1, b0, b1 in itertools.product((-1, 1), repeat=4):
    S = a0*b0 + a0*b1 + a1*b0 - a1*b1
    best = max(best, abs(S))
print(f"   all 16 deterministic answer plans: largest CHSH value = {best};  mixtures cannot beat it")
print("   This is Bell's theorem (1964; CHSH 1969). Loophole-free experiments get S = 2.42 +- 0.20")
print("   (Hensen et al., Nature 526, 682, 2015), so a stored-value link is broken by experiment.")

print("\nB. Link = correlation box with the quantum (singlet) statistics  [numerical]")
def singlet_box(a, b, n):
    A = rng.choice((-1, 1), size=n)
    same = rng.random(n) < np.sin((a - b)/2)**2
    return A, np.where(same, A, -A)
angles_a, angles_b, n = (0, np.pi/2), (np.pi/4, 3*np.pi/4), 400000
E = {}
for i, a in enumerate(angles_a):
    for j, b in enumerate(angles_b):
        A, B = singlet_box(a, b, n); E[i, j] = np.mean(A*B)
S = E[0,0] - E[0,1] + E[1,0] + E[1,1]
print(f"   CHSH = {abs(S):.4f}  (quantum limit 2*sqrt(2) = {2*np.sqrt(2):.4f})")
for b in angles_b:
    means = [np.mean(singlet_box(a, b, n)[1]) for a in angles_a]
    print(f"   Bob's average answer at setting {b:.2f}, for each of Alice's settings: "
          f"{means[0]:+.4f}, {means[1]:+.4f}  -> unchanged, so no message passes")
print("   The box's statistics do not depend on which side answers first, so it needs no global clock.")
print("   But the box is not built from anything carried between the blocks: it is put in by hand,")
print("   which is just quantum mechanics' own rule (model choice = standard QM).")

print("\nC. Strength of a box  [exact + published]")
print("   The 'PR box' (Popescu-Rohrlich 1994) has CHSH = 4 and also sends no message.")
print("   So 'matching outcomes, no message' allows anything up to 4. Nature stops at 2.83.")
print("   One information-theoretic principle picks exactly 2.83: information causality (Pawlowski")
print("   et al., Nature 461, 1101, 2009): with m bits sent you can learn at most m bits.")
print("   That is the version of Ali's 'information theory as law' that fits the data.")
print("   VERDICT: links survive as primitive correlation boxes capped by information causality.")
print("   They reproduce Bell correlations without signalling, but only by adopting quantum rules,")
print("   not by deriving them from the grid. Interference, superposition and the Born rule are not")
print("   produced by a classical grid at all; the content would have to be quantum.")
