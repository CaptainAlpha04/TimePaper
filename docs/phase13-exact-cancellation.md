# Phase 13: must the cancellation be exact?

Builds on Phase 12 (PR #13, merged), Phase 10 (born-empty births, PR #11) and Phase 7 (gravity
needs the full tensor per block, PR #6).

The question: Phase 12 derived "a direction grows only while at least 3 directions are unwound"
from one weak link: the cancellation between births along different directions has to be exact,
block by block. If "mostly cancelled" were good enough, 2 directions could win. Does exactness
follow from the model itself? Along the way: check Phase 12's other assumptions (only the energy
constraint was used; births linked below the Hubble scale; a birth reaching 1 or 2 blocks), and
see whether the answer rescues the single-block start or slow growth.

Labels: Lean-proven, exact, numerical, estimate, published, assumption.
Code: `analysis/exact/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/ExactCancel.lean` (core Lean 4.15, no Mathlib, no sorry).

## Short answer

**Yes, exactness is forced, and the 3 now comes out more cleanly than in Phase 12.** Two
independent reasons:

1. **Blocks are whole units.** The leftover curvature on a grid of whole blocks is a whole number
   at every block, so it is either zero or at least one block's worth [Lean]. There is no
   "almost cancelled". One block's worth of curvature costs about (b / l_P)^2 = 6e5 to 9e6 times
   the energy a block-sized fluctuation can supply, for blocks 800 to 3,000 Planck lengths wide
   (Phase 10) [estimate]. Coarse-grained, the leftover allowed per birth is about (l_P / b)^4,
   around 1e-12 to 1e-14 [estimate]. The toy universe tolerates leaks up to 1e-2 [numerical], so
   there are about 10 orders of magnitude of margin.
2. **Two open directions cannot cancel locally at all.** Summing the leftover over a slice gives
   a quantity that only the births along the other open direction control [Lean: slice identity].
   With 3 open directions, a birth is cancelled exactly by a small cluster of 5 whole-block births
   right next to it [exact integer optimisation]. With 2, the cancelling births have to spread to
   the edge of the region, growing like its area [numerical, linear programme]; for a real birth
   that edge is the Hubble distance, so the cancellation would have to be faster than light. Cut
   off at any finite reach, a single birth leaves at least 4 whole blocks of curvature [Lean].

And a second, stronger route to the same rule: **Phase 12 used only one of general relativity's
constraint equations (energy).** The full set (energy plus momentum) says that, below the Hubble
scale, the only free part of a birth pattern is a ripple of the tensor [exact]. A ripple needs at
least 3 directions to shake in: none in 1 or 2 directions, for any wave direction [Lean], at least
one in 3 [Lean]. So "births need 3 open directions" is literally "births need room for a ripple",
Ali's original picture, now with no partner bookkeeping. In the toy universe this full-constraint
rule gives exactly the same results as Phase 12's rule [numerical], and it closes Phase 12's
"birth reach" loophole (reach 3 no longer lets 1 or 2 directions win) [numerical].

What does not change: the single-block start still fails (the rule has nothing to say when every
direction is 1 block wide), slow growth with few directions still fails, and the poles are still
needed to stop a 4th direction.

## The derivation

### A. Whole blocks (exact, Lean, estimate)

Births along direction j form a whole-number field c_j(x). Phase 12's constraint, on the lattice:
leftover curvature R(x) = sum over j of sum over a != j of Delta_a c_j(x), with Delta_a the second
difference along a. R is a whole number at every block.

* `residual_quantum` [Lean]: R(x) != 0 means |R(x)| >= 1.
* Slice identity [Lean: `periodic_second_diff_zero`, `slice_sum`; checked on 200 random fields]:
  summing R over the slice at fixed x_r kills every second difference except along r, leaving
  Delta_r of the births along the other directions in that slice. Births along r drop out.
* With only two open directions i and j (others wound, taking no births), the slice sums across j
  are set by i's births alone. So births along j cannot cancel them. A birth along i can only be
  cancelled if every slice across j holds the same number of i-births: a correlation of births
  across the whole region. This holds for fractional births too.
* `unit_birth_slices`, `unit_birth_leftover` [Lean]: one birth gives slice sums 1, -2, 1, so at
  least 4 whole blocks of curvature stay wherever the compensation does not reach.

Cost of a leftover block [estimate]: curvature 1/b^2 over one block needs energy ~ M_P^2 b by the
energy constraint; the largest fluctuation available at that scale is ~ hbar c / b. Ratio
(b / l_P)^2. Spread over a region of side lam, n random leftover blocks need energy growing like
(lam / b)^(5/2) relative to what the vacuum supplies, so the block scale is the most forgiving.
The born-empty hole and ordinary matter supply only (H b)^2 of what is needed (Phase 12).

### B. The full constraint set (exact, Lean)

Linearised GR has n + 1 constraints: energy (one) and momentum (n). Script 02:

* B1 [exact, symbolic, n = 2, 3, 4]: the linearised curvature is R = d_a (d_b h_ab - d_a h). If the
  momentum constraint holds, the energy constraint follows; not the other way round. Phase 12
  checked the weaker one.
* B2 [exact count, checked numerically]: per wave, the allowed birth patterns are ripples
  (transverse, traceless) plus a relabelling of time. Ripple count on m unwound directions:
  (m - 2)(m + 1)/2 for waves varying along an unwound direction, m(m + 1)/2 - 1 for waves varying
  only along wound directions. So m = 1: never; m = 2: only "sheets" identical across the open
  plane; m >= 3: always.
* `no_ripple_2d`, `ripple_3d` [Lean]: a symmetric traceless stretch transverse to a nonzero wave
  in 2 directions is zero, for every wave direction; in 3 directions diag(0, 1, -1) is a nonzero
  one.
* B3 and `axis_births_generic_zero3/4`, `all_equal_total_zero` [Lean, exact]: if births only
  stretch along grid axes, a wave with every component nonzero forces every axis birth to equal
  the total, hence zero, in any number of directions. Births must carry a full tensor at each
  block, the same thing Phase 7 found for gravity. `axis_wave_is_phase12` [Lean]: for waves along
  one axis the momentum constraint is exactly Phase 12's condition, so Phase 12's Lean results
  stand for those waves.
* B4 [estimate]: breaking the momentum constraint costs ~ 1 / (H lam) times the momentum matter
  can carry: large below the Hubble length, as for energy.

### C. What "linked births" now means

Phase 12 needed births correlated below the Hubble scale. The open-region test (script 01 C) says
what the correlation looks like: a birth plus a ripple-shaped cluster of 5 single-block births
around it, nothing more [exact integer optimisation]. The cluster's total size barely grows with
the region (2.0 at width 5 to 3.7 at width 17, fractional) [numerical]. That is local, causal,
and compatible with Phase 10's random births at the Hubble scale.

## Results

### Whole blocks (script 01)

| Test | 3 open | 2 open (+ wound) |
|---|---|---|
| Periodic grid, fractional partners | always cancel (leftover 1e-14) | never (leftover ~1.5) |
| Periodic grid, whole-number partners | depends on grid size (4x4x3 yes; 3x3x3, 4x4x4 no) | never |
| Open region 5 wide, whole numbers, fewest partner births | 5, each 1 block | 17, up to 4 per block |
| Open region, fractional, total partner births at width 5 / 9 / 17 | 2.0 / 2.9 / 3.7 | 6 / 20 / 72 = (n^2 - 1)/4 |

The periodic-grid size dependence is wrap-around "torsion" on a small closed grid: an artifact,
which is why the open-region test is the one that counts.

### Race with the full-constraint rule (script 03, Phase 11/12 settings, 24 universes each)

| Arm | mean share with exactly 3 large | settings where 3 is usual (of 16) | universes ending with 1 or 2 (of 384) |
|---|---|---|---|
| Poles only (Phase 10) | 0.14 | 0 | 237 |
| Phase 12 rule | 0.60 | 12 | 0 |
| Ripple rule, exact | 0.60 | 12 | 0 |
| Ripple rule, reach 2 / reach 3 | 0.60 / 0.66 | 12 / 11 | 0 / 0 |
| Ripple rule, soft (approximate allowed) | 0.58 | 10 | 30 |
| Ripple rule + leak 1e-6 / 1e-3 / 1e-2 / 5e-2 | 0.58 / 0.58 / 0.54 / 0.42 | 9 / 9 / 9 / 6 | 0 / 0 / 16 / 73 |
| Axis-only births, full constraint | 0.00 (nothing grows) | 0 | 0 |

### Phase 10's growth window, D = 5 to 10 (script 04 A, 16 universes per setting)

| Arm | mean share 3 | 3 usual (of 36) | share >= 0.9 | ending 1 or 2 (of 576) |
|---|---|---|---|---|
| Phase 12 rule | 0.72 | 29 | 13 | 0 |
| Ripple rule, exact | 0.72 | 29 | 13 | 0 |
| Ripple rule, reach 3 | 0.77 | 29 | 19 | 0 |
| Ripple rule, soft | 0.66 | 22 | 9 | 32 |
| Axis-only births | 0.00 | 0 | 0 | 0 |

Share with 3, averaged over W and growth rate, by number of directions D: 0.29 (D = 5), 0.53 (6),
0.72 (7), 0.82 (8), 0.94 (9), 0.99 (10). The rule works best when there are many small
directions for the poles to hold down, as in Phase 12.

### Breaks (script 04, D = 9, numerical)

* Single-block start: 0 of 16 universes with 3 (every direction still grows) under either rule;
  2-block start 19 percent; with pole pairs made at births, 25 percent (1 block) and 50 percent
  (2 blocks). Reach 3 helps the 2-block start (56 to 69 percent). Random 2-6 start: 75-81 percent.
* Leak through a closed gate (W = 2, h = 0.008): 100 percent with 3 for leaks 1e-12 up to 1e-2,
  56 percent at 5e-2.
* Long runs (4x longer, cap 400): no late 4th direction (83 and 100 percent with 3).
* Slow growth (long runs): D = 6 fails (0 percent, 4-6 directions grow); D = 9 gives 58 percent
  (h = 0.0005) and 75 percent (h = 0.001).

## Referee points (the red team)

1. **The energy gap is an estimate.** It treats one block's leftover curvature with the
   continuum constraint and compares with hbar c / b. A block-scale theory of gravity could change
   the numbers. But even a 1e6 error leaves the allowed leftover (1e-6) inside the toy's tolerance
   (1e-2) [estimate].
2. **Linearised.** All counting is first order around a smooth background, below the Hubble
   scale. Nonlinear effects of many births are not included (assumption).
3. **The periodic-grid result is an artifact,** so whole numbers alone do not make 3 open
   directions succeed or fail on a closed grid. The physics is in the open-region test and in the
   ripple count, both of which hold for fractional births as well.
4. **No hidden field.** A scalar field at block scale that can soak up curvature (like everpresent
   Lambda) would remove the rule. Still assumed absent (assumption, unchanged from Phase 12).
5. **Births carry a full tensor.** The ripple rule needs births that can stretch in any
   orientation inside a block. Axis-only births freeze everything. Phase 7 needed the same for
   gravity, so it is consistent, but the block's internal structure is not derived (assumption).
6. **Same numbers as Phase 12.** The full constraint rule does not raise the share of 3; it
   removes two weak links (soft reading, reach loophole). The floor is solid, the ceiling still
   depends on the poles.
7. **Toy model.** Births are whole slices and the constraints enter as a gate, not a solved
   lattice field equation (numerical toy).

## Published or possibly new

* Constraint counting in linearised GR, transverse-traceless ripples, (m - 2)(m + 1)/2 modes, no
  gravitational waves below 3 space dimensions: standard, published.
* Sandpile-style integer torsion of lattice Laplacians: published (combinatorics).
* Using exactness of the constraints on whole-block, energy-conserving births to forbid growth
  with fewer than 3 open directions, and the local versus edge-of-region cancellation test: I
  found no published version. Possibly new; needs a literature check before any claim.

## Open

* A ceiling: something other than the poles that stops a 4th direction, especially with few
  directions or slow growth.
* The single-block start: the rule is silent while every direction is 1 block wide.
* The block's internal tensor structure (needed by both Phase 7 and Phase 13) from the growth
  rule itself.
