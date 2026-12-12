"""
06  How fast does a change in the clock rates spread? And how many numbers per block?

Script 01 found the steady shape. Now let the shape CHANGE (a mass moves, or wobbles)
and leave the update rule free:
  first order  : rates relax toward their neighbours each tick (diffusion)
  second order : Ali's own reversible rule, next = 2 now - previous + c^2 (neighbours - now)
Then ask GW170817 which one nature uses, and ask LIGO, binary pulsars and Gravity
Probe B how many numbers each block must carry.
"""
import numpy as np

print("A. A mass wobbling at frequency w; measure how fast the wobble of the clock rates travels")
L = 6000
x = np.arange(L) - L//2


def run(order, w, steps=None, D=0.25):
    steps = steps or (40000 if order == 1 else 6000)
    det = [10, 30] if order == 1 else [400, 800]
    u = np.zeros(L); prev = np.zeros(L)
    rec = {d: [] for d in det}
    for t in range(steps):
        lap = np.roll(u, 1) + np.roll(u, -1) - 2*u
        src = np.zeros(L); src[L//2] = np.sin(w*t)
        if order == 1:
            nxt = u + D*lap + src
        else:
            nxt = 2*u - prev + lap + src       # Courant number 1: exact light speed on a 1D grid
        prev, u = u, nxt
        for d in det:
            rec[d].append(u[L//2 + d])
    # phase speed and size from the part of each signal at frequency w (late times, slow drift removed)
    tt = np.arange(steps)[steps//2:]
    zs = []
    for d in det:
        sig = np.array(rec[d])[steps//2:]
        sig = sig - np.polyval(np.polyfit(tt, sig, 3), tt)
        zs.append(np.sum(sig*np.exp(-1j*w*tt)))
    dphi = (np.angle(zs[0]) - np.angle(zs[1])) % (2*np.pi)
    gap = det[1] - det[0]
    if order == 2:
        dphi += 2*np.pi*np.floor(gap*w/(2*np.pi))
    return gap*w/dphi, abs(zs[1])/abs(zs[0])


print("   first order (diffusion, D = 0.25 blocks^2 per tick):")
for w in [0.002, 0.005, 0.01]:
    v, amp = run(1, w)
    kk = np.arccos(1 + (np.exp(-1j*w) - 1)/(2*0.25) + 0j); kk = kk if kk.imag > 0 else -kk
    th = np.exp(-kk.imag*20)
    print(f"     w = {w:5.3f}: speed {v:.4f} blocks/tick (theory sqrt(2 D w) = {np.sqrt(2*0.25*w):.4f}),"
          f" wobble 20 blocks further on is {amp:.2f} as big (theory {th:.2f})")
print("   second order (Ali's reversible rule):")
for w in [0.05, 0.2, 0.5]:
    v, _ = run(2, w)
    print(f"     w = {w:4.2f}: speed {v:.4f} blocks/tick (light speed = 1)")
print("   [numerical; the second-order result is exact on a 1D grid: Lean wave_rule_moves_at_c]")
print("   Diffusion has no speed of its own: low wobbles crawl, high ones die out, and the speed")
print("   depends on frequency. Ali's second-order rule carries every wobble at exactly one block")
print("   per tick, unchanged.")
print("\n   Data: GW170817 (gravitational waves and light from the same neutron-star merger, 40 Mpc):")
print("   gravity's speed equals light's to -3e-15 ... +7e-16 (Abbott et al., ApJL 848, L13, 2017).")
print("   First-order rules: broken. Second-order (reversible, Ali's rule): passes.  [published + exact]")

print("\nB. How many numbers does each block need?")
rows = [
    ("1: count rate only (a scalar)", "half the light bending (script 03); one breathing wave pattern",
     "broken by Cassini/VLBI and by LIGO-Virgo polarization (GW170814 prefers pure tensor over pure "
     "scalar by a Bayes factor ~1000, PRL 119, 141101, 2017)"),
    ("2: count rate + one spacing", "right bending and orbits for a still mass (script 03)",
     "still no frame dragging: a spinning Earth drags local clocks and directions, measured by Gravity "
     "Probe B as 37.2 +- 7.2 mas/yr vs 39.2 predicted (PRL 106, 221101, 2011). Needs a time-space tilt"),
    ("10: count rate, spacing in every direction, time-space tilt (a symmetric tensor = the metric)",
     "frame dragging, two wave polarizations, quadrupole radiation",
     "Hulse-Taylor pulsar orbit shrinks at 0.9983 +- 0.0016 of the predicted rate (Weisberg, Huang, "
     "ApJ 829, 55, 2016); LIGO sees two tensor polarizations"),
]
for n, gets, data in rows:
    print(f"   {n}\n      gives: {gets}\n      data: {data}  [published]")
print("   The momentum of energy must slow and tilt clocks too, not just energy at rest, so the source")
print("   is the full energy-momentum (energy, momentum flow, pressure) and the field is a tensor.")
print("   That is Ali's very first picture of the project: time as a tensor, not a single number.")

print("\nC. Where the free rule must end up  [published theorems]")
print("   Weinberg (Phys. Rev. 135, B1049, 1964): a light-speed field with two tensor polarizations")
print("   must couple to all energy equally (equivalence follows, it is not an extra assumption).")
print("   Deser (Gen. Rel. Grav. 1, 9, 1970): if its own energy is also a source, the result is")
print("   Einstein's equations. Lovelock (J. Math. Phys. 12, 498, 1971): in 3+1 dimensions they are")
print("   the only second-order equations of this kind. With Jacobson's entropy route (script 05)")
print("   all roads in the open search lead to general relativity.")

print("\nD. Anything new and testable?")
print("   Nothing beyond causal set theory, which this model has become:")
print("   * dark energy of the observed size from counting noise (Sorkin; Ahmed et al., PRD 69,")
print("     103523, 2004): inherited, already noted in Phase 6")
print("   * tiny random kicks to moving particles from the random blocks ('swerves', Dowker, Henson,")
print("     Sorkin 2004), bounded by cosmic-ray and CMB data (Kaloper, Mattingly 2006)")
print("   * the dead-end branch (count + one spacing, no tensor) would predict black holes with no")
print("     horizon and a 4.6% larger shadow (script 05); next-generation EHT could test that, but")
print("     the branch is already broken by B.  [published + estimate]")
