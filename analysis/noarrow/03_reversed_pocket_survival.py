"""
No big arrow, part B (3, continued): do local arrows line up by themselves?

Exactly reversible chaotic law: Arnold cat map on an integer M x M torus
(x,y) -> (2x+y, x+y) mod M, inverse (x-y, 2y-x) mod M. No rounding at all.
Coarse grid 16 x 16; coarse entropy = Shannon entropy of cell counts.

Forward pocket : particles start in one coarse cell at t=0 (low start), spread.
Reversed pocket: particles are placed so that they gather into one coarse cell
                 at t=T (prepared by running the inverse map T steps), i.e. a
                 region whose arrow points the other way.
Contact with the surroundings: each tick, each particle gets a 1-unit nudge
with probability p (any influence that was not part of the preparation).
Labels: numerical (simulation), exact (survival law).
"""
import numpy as np
rng = np.random.default_rng(7)
M = 2**20; G = 16; cell = M//G; n = 20000; T = 40
lam = (3+5**0.5)/2
def fwd(x, y): return (2*x+y) % M, (x+y) % M
def inv(x, y): return (x-y) % M, (2*y-x) % M
def S(x, y):
    h = np.bincount((x//cell)*G + y//cell, minlength=G*G)
    p = h[h > 0]/n; return -(p*np.log(p)).sum()
def in_target(x, y): return np.mean((x//cell == 5) & (y//cell == 9))
def nudge(x, p):
    k = rng.random(n) < p
    return (x + k*rng.choice([-1, 1], n)) % M
def target():
    return 5*cell + rng.integers(0, cell, n), 9*cell + rng.integers(0, cell, n)

k = np.log(cell/2)/np.log(lam)
print(f"M=2^20, coarse 16x16 (max entropy ln 256 = {np.log(256):.2f}), {n} particles, history T={T} ticks")
print(f"stretch per tick lam = {lam:.3f}; a 1-unit nudge outgrows half a cell after k = {k:.1f} ticks\n")
print("  nudge prob p   forward pocket S at T   reversed pocket: S at T   fraction back in cell   law (1-p)^(T-k)")
for p in [0.0, 1e-4, 1e-3, 1e-2, 3e-2, 1e-1]:
    # forward
    x, y = target()
    for _ in range(T): x = nudge(x, p); x, y = fwd(x, y)
    Sf = S(x, y)
    # reversed: prepare
    x, y = target()
    for _ in range(T): x, y = inv(x, y)
    for _ in range(T): x = nudge(x, p); x, y = fwd(x, y)
    Sr, fr = S(x, y), in_target(x, y)
    print(f"  {p:10.0e}   {Sf:21.2f}   {Sr:23.2f}   {fr:21.3f}   {(1-p)**(T-k):15.3f}")
print()
print("Reading:")
print("  [numerical] the forward pocket ends fully mixed whatever p is: its arrow does not care.")
print("  [numerical] the reversed pocket reassembles perfectly at p = 0 and fails as p grows,")
print("              following the survival law (1-p)^(T-k) [exact for this map, up to edge effects].")
print("  [estimate]  air molecules collide ~1e10 times per second, so p per molecule per tick is ~1:")
print("              a reversed pocket of air dies within the ~k ticks it needs (nanoseconds, as in RT8, 11b).")
print("  => given one low-entropy start, opposite local arrows are unstable and same-way arrows are")
print("     stable. Alignment is picked by the dynamics; the direction is picked by the boundary.")
