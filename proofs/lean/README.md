# Lean proofs for the time-field postulates

Checked with Lean 4.37.0-rc2 against Mathlib (master, Dec 2026):

    lake env lean proofs/lean/TimeFlip.lean

## TimeFlip.lean

* `flip_needs_seam`: a continuous time field that points to the future at one
  end of a path and to the past at the other is spacelike or zero somewhere in
  between.
* `unit_field_cannot_flip`: if the time field has fixed unit timelike norm (as
  in Einstein-aether theory), it can never flip direction continuously.

Both depend only on Lean's standard axioms (propext, Classical.choice,
Quot.sound); no `sorry`.

## FlipBlindness.lean

* `bilinear_blind_to_flip`: any coupling even in the time field u (bilinear,
  like u^μ u^ν T_μν) takes the same value for u and -u, so it cannot detect a
  flip.
* `linear_sees_flip`: a coupling odd in u changes sign, so only odd couplings
  can make matter respond to a flipped time field.

## ThreeModes.lean

Forward / standing still / backward, read as the sign of the projection of a
velocity on the time arrow u.

* `light_not_still`: a nonzero light ray always has a nonzero projection on any
  timelike arrow. Light is not the "standing still" mode; its own clock reads
  zero, but it still moves forward against the arrow.
* `massive_not_still`: the same for any massive velocity.
* The final example: zero projection does happen when the arrow itself is
  spacelike, which by `flip_needs_seam` is exactly inside the seam.

## CurvedSeam.lean

The seam theorem in curved spacetime. Along any continuous path, the metric is
written through an arbitrary continuous orthonormal frame e(s) (vierbein), so no
flatness is assumed; "future" means the frame's time component is positive.

* `curved_flip_needs_seam`: a continuous time field that is future-pointing at
  one end of a path and past-pointing at the other stops being timelike
  somewhere between.
* `curved_unit_field_cannot_flip`: a unit time field (Einstein-aether style)
  can never flip along any path.

Axioms used: propext, Classical.choice, Quot.sound only (no sorry).
Assumption stated openly: a continuous frame exists along the path, which holds
for paths in a time-orientable spacetime.

## NoStaticWall.lean (red-team 2)

For a static planar configuration the time component of the field obeys a'' = -V'(a)
for every kinetic term with healthy transverse modes. `first_integral_const` shows
(1/2) a'^2 + V(a) is constant; `no_static_wall` and `static_field_cannot_flip` show that
a field sitting in vacuum anywhere (a = v, a' = 0, V v = 0) never reaches zero if
V 0 > 0, so it cannot cross to the flipped vacuum. The seam is therefore not the
field's own wall: a static seam needs a source. Axioms: propext, Classical.choice,
Quot.sound. No sorry.

## FlipIllPosed.lean (red-team 3)

For L = -(1/4)F^2 - V(A.A) the evolution is hyperbolic only where W'(a0) W''(a0) > 0, with
W(a0) = V(-a0^2) (derivation and sympy check in analysis/redteam/03_hyperbolicity.py).
`elliptic_band_below_vacuum` proves that just below a nondegenerate vacuum W' W'' < 0,
and `flip_crosses_elliptic_band` proves that every continuous path from a0 = v to
a0 = -v passes through that band. So a continuous flip always passes through a region
where the equations do not predict a unique future. Axioms: propext, Classical.choice,
Quot.sound. No sorry.

## ZTurn.lean (phase 3, egg rewind)

* `z_turn_needs_nontimelike`: a worldline whose tangent changes continuously and
  turns from forward to backward in time has a non-timelike tangent somewhere
  (the seam theorem applied to the tangent, curved spacetime along the path).
* `massive_worldline_cannot_turn`: a massive (everywhere timelike) worldline with
  continuous tangent never turns back; a Z-shaped history needs sharp corners.
* `corner_costs_two_masses`: two future-pointing unit timelike vectors p, q obey
  -(p+q)^2 >= 4, so the radiation at a corner has invariant mass at least 2m
  (via `reverse_cs`, the reverse Cauchy-Schwarz inequality).

## BoxRewind.lean (phase 4, Compton box)

Newtonian 1D elastic collision, mirrors reverse velocities.

* `collide_twice`, `momentum_conserved`: the collision map undoes itself and conserves momentum.
* `reverse_collision`: colliding the reversed outgoing velocities gives the reversed incoming ones.
* `meeting_point`, `returns_to_start_iff`: in the photon-electron box layout the
  second meeting is at 2L/(1+v) - x0, which is the starting point exactly when x0 = L/(1+v).

## RecordLeftBehind.lean (phase 4, Compton box)

Assumes only that the process preserves overlaps (unitarity) and that "matter in
phi, field in f" has overlap equal to the field overlap.

* `record_left_behind`: two orthogonal outcomes sent to the same matter state
  leave orthogonal field states.
* `no_blank_reset`: so the field cannot be blank after such a reset.

Both files: axioms propext, Classical.choice, Quot.sound only; no sorry.
Checked with Lean 4.37.0-rc2 and Mathlib master (Dec 2026).

## GrowingGrid.lean (Phase 6)

Core Lean 4.15, no Mathlib: `lean proofs/lean/GrowingGrid.lean`.

* `swap_rewind`, `grid_swap_rewind`: with next = F(now) - previous, k steps
  forward, one swap of the last two slices, and k more steps forward return
  exactly to the (swapped) start, for any F and any grid of integer blocks.
* `log_never_repeats`: if every tick adds one to the count, the full state never
  returns, even after a perfect rewind.
* `path_lag_bound`: if neighbouring counts differ by at most one, counts m hops
  apart differ by at most m (fixed grid: equal long-run clock rates).
* `nothing_from_nothing`: if F maps blank to blank, a blank start stays blank.

Axioms: none for `swap_rewind` and `nothing_from_nothing`; propext and
Quot.sound for the others. No sorry.

## GravityGrid.lean (Phase 7)

Core Lean 4.15, no Mathlib: `lean proofs/lean/GravityGrid.lean`.

* `gauss_telescope`: summed flux differences telescope, so a leak-free local rule
  sends the whole source through every shell (the step behind inverse square).
* `wave_rule_moves_at_c`, `wave_rule_determined`, `pulse_moves_rigidly`: with the
  second-order reversible rule next = left + right - previous, a pulse moves exactly
  one block per tick and the state is fixed by two slices.
* `diffusion_leaves_tail`, `diffusion_leaves_tail_4`: a first-order spreading rule
  smears a pulse instead of moving it (no fixed speed).

Axioms: none for `wave_rule_determined`; propext and Quot.sound at most for the
others. No sorry.

## Dimensions.lean (Phase 8)

Core Lean 4.15, no Mathlib: `lean proofs/lean/Dimensions.lean`.

* `orbit_curvature`, `log_orbit_curvature`: curvature of the effective potential at a
  circular orbit is n(2-n)B for potential 1/r^n, and positive for the log potential.
* `orbit_stable_iff_three`, `orbit_neutral_four`, `orbit_unstable_five_up`: with
  n = d - 2, circular orbits are stable only in 3 space dimensions.
* `weyl_identity`, `weyl_zero_iff`: 12 x (Riemann count - Ricci count) =
  D(D+1)(D+2)(D-3), so empty-space curvature vanishes identically exactly in D = 3.
* `polarizations_pos_iff`: gravitational waves D(D-3)/2 exist iff D >= 4.
* `only_three`: waves and stable orbits together happen only for d = 3.
* `present_never_widens`, `single_thread`: if every new event is born on top of present
  events, a history grown from one event is a single chain.
* `mm_ruler_strict`: the Myrheim-Meyer ordering fraction strictly decreases for D = 1..12.

Axioms: none for `single_thread` and `mm_ruler_strict`; propext and Quot.sound for
the others. No sorry.

## LowEntropyStart.lean (Phase 9c)

Core Lean 4.15, no Mathlib: `lean proofs/lean/LowEntropyStart.lean`.

* `seed_fine_entropy_zero`, `possible_count_constant`: starting from one known state, a
  one-to-one rule keeps exactly one possible state forever, so fine-grained entropy stays 0.
* `grow_injective`, `grow_not_surjective`, `growth_has_no_inverse`: adding a blank block is
  one-to-one but not onto, so growth has no inverse on all states and cannot be the step of a
  time-symmetric reversible law.
* `max_states_grow`, `gap_grows`, `small_start_low`: the number of possible configurations
  grows with every block, so the gap between possible and maximum grows; a small start is
  low whatever its state.
* `delete_undoes_grow`, `delete_not_injective`, `delete_injective_on_blank`: removing a
  block undoes growth, but merges states unless every removed block is blank, so a mixed
  reversible universe cannot shrink.
* `back_fwd`, `fwd_back`, `bwd_eq_swap`, `past_is_swapped_future`: for the Phase 6 rule,
  running backward from the seed is running forward with the two layers swapped, so the
  seed's past is a second universe counting up.
* `offset_invisible`: adding a constant to every count changes no tick.
* `uniform_one_macrostate`: a uniform state is one macrostate under any renaming of values.

Axioms: none for `small_start_low`, `past_is_swapped_future`, `uniform_one_macrostate`;
propext for `seed_fine_entropy_zero`, `delete_not_injective`, `delete_injective_on_blank`;
propext and Quot.sound for `possible_count_constant`, `gap_grows`, `back_fwd`,
`offset_invisible`; propext, Classical.choice and Quot.sound for `growth_has_no_inverse`.
No sorry.

## WhyThree.lean (Phase 9a)

Core Lean 4.15, no Mathlib: `lean proofs/lean/WhyThree.lean`.

* `swirl_axis_iff`: a rotation's d(d-1)/2 numbers equal one axis (a pole) iff d = 0 or 3.
* `neighbours_coincidence`, `owned_links_match`: 2d neighbours = d(d+1)/2 tensor numbers
  only at d = 3, but the d links a block owns match only at d = 1 (red team).
* `selfdual_iff`, `maxwell_scale_free_iff`: self-dual 2-forms and a scale-free Maxwell
  coupling both happen exactly at D = 4.
* `forman_flat`: augmented Forman curvature of every cubic grid edge is 0 in every d.
* `worldsheets_meet_iff`, `walkers_meet_iff`: 2D sheets meet generically in d+1
  dimensions iff d <= 3; walkers in K-1 directions are sure to meet iff K <= 3.
* `torus_triangles`, `strip_sum` (with `ssum`, `ssum_add`, `shift_sum`): F = 2V on a closed
  triangulated torus; a foliated history has exactly 2 x sum of slice lengths triangles.
* `calm_iff_le_three`, `collapse_filter_not_three`: "stable orbits or no pull" holds iff
  d <= 3, so the collapse filter cannot single out 3 alone.
* `structure_law_dominates` (with `lt_two_pow'`): a doubling patch overtakes any fixed
  multiple of a patch that does not grow.
* `half_dimension_iff`, `horava_two`: D/2 = 2 only for D = 4; 1 + d/d = 2 for every d.

Axioms: propext and Quot.sound at most (Classical.choice also for
`worldsheets_meet_iff` and `half_dimension_iff`). No sorry.

## Prediction.lean (Phase 9b)

Core Lean 4.15, no Mathlib: `lean proofs/lean/Prediction.lean`.

* `odd_moment_vanishes`, `no_linear_term`: for a grid symmetric under mirror flips, every odd
  power of momentum sums to zero, so the light-speed change on a regular grid starts at
  (energy)^2, never (energy)^1.
* `walks_mean_zero`, `walks_mean_square`: over all 2^n sequences of n independent +1 or -1
  steps, the mean is zero and the mean square is n, so independent block clocks spread like
  the square root of elapsed time.
* `extra_modes`, `gauge_removes`, `four_dims`: a massive spin-2 field in D dimensions has
  2(D-1) more modes than a massless one; in 4D that is 5 against 2, so a tensor per block
  without gauge symmetry carries 3 extra modes.

Axioms: propext and Quot.sound at most. No sorry.

## BirthRule.lean (Phase 10)

Core Lean 4.15, no Mathlib: `lean proofs/lean/BirthRule.lean`.

* `conserving_birth_empty`, `vacuum_birth_empty`: if total energy is conserved and only the
  newborn block changes, the newborn has zero energy.
* `copy_creates_energy`: a newborn that copies a block with energy raises the total.
* `even_split_most_states`: 4ab <= (a+b)^2, so for a fixed total the even split between two
  patches has the most arrangements; an uneven newborn leaves the universe below its maximum.
* `tilt_relation`: n_s - 1 = -p eps and n_t = -2 eps give p n_t = 2 (n_s - 1).
* `birth_tilt_value`, `standard_relation_differs`: in units of 1e-4, n_s - 1 = -351 and p = 3
  fix n_t = -234; standard inflation's n_t = -r/8 would then need r > 0.036.

Axioms: propext for `tilt_relation`; propext and Quot.sound for the others, plus
Classical.choice for `conserving_birth_empty`. No sorry.


## RippleSqueeze.lean (Phase 11)

Core Lean 4.15, no Mathlib: `lean proofs/lean/RippleSqueeze.lean`.

* `modes_pos_iff`: graviton polarisations (n + 1)(n - 2)/2 are positive exactly when n >= 3.
* `tt_eq_modes`: the count across one wave, n_T (n_T + 1)/2 - 1 with n_T = n - 1, is the same
  number. The growth rule uses this form.
* `kk_split`: n large plus k compact directions split the graviton into the n-direction
  graviton, k vectors and k(k+1)/2 scalars, so compact directions add no ripple modes.
* `window_points`, `window_threads`, `window_membranes`: with the upper side "two k-dimensional
  poles generically meet only if 2(k + 1) >= n + 1", the window is empty for points, exactly
  {3} for threads, {3, 4, 5} for membranes.
* `walkers_window_empty`: random-walking points meet surely only for n <= 2: no overlap.
* `euler_surface`: 3F = 2E and V - E + F = chi give E - 3V = -3 chi (2D Regge count -> 0).

Axioms: none for `modes_small`; propext and Quot.sound for the others, plus Classical.choice for
the two windows that use omega on an iff. No sorry.


## GrowthLaw.lean (Phase 12)

Core Lean 4.15, no Mathlib: `lean proofs/lean/GrowthLaw.lean`.

* `axis_sum`: for a pattern varying along one direction r, the curvature condition drops
  exactly the r term.
* `cancel_iff`: an arbitrary birth pattern along i can be cancelled by m other directions
  exactly when m > 0.
* `rule_three_D3` ... `rule_three_D6`: over every set of birth-capable directions (D = 3..6),
  births along i can be random exactly when at least 3 directions can take births.
* `three_suffice`, `two_fail`: the same for any number of directions.
* `two_dirs_frozen`: with only two birth-capable directions, births along one must be identical
  in every slice across the other.
* `tt_trace`: a stretch with its compensating squeeze has zero trace (ripples carry no volume).

Axioms: none for the `rule_three` checks; propext, plus Quot.sound for `cancel_iff`,
`three_suffice`, `two_fail` and `tt_trace`. No sorry.


## ExactCancel.lean (Phase 13)

Core Lean 4.15, no Mathlib: `lean proofs/lean/ExactCancel.lean`.

* `residual_quantum`: on a grid of whole blocks a leftover that is not zero is at least 1.
* `sum_second_diff`, `periodic_second_diff_zero`, `slice_sum`: the slice identity. Summing the
  leftover over a slice at fixed x_r leaves only the second difference along r of the births
  along the other directions; births along r drop out.
* `unit_birth_slices`, `unit_birth_leftover`, `natAbs_sum_le`: with two open directions one birth
  fixes slice sums 1, -2, 1 that the partner cannot touch, so at least 4 whole blocks are left.
* `no_ripple_2d`, `sq_sum_zero`: in 2 directions a symmetric traceless stretch transverse to any
  nonzero wave is zero (no ripple). `ripple_3d`: in 3 directions one exists.
* `axis_births_generic_zero3`, `axis_births_generic_zero4`, `all_equal_total_zero`,
  `cancel_component`: births that only stretch along grid axes are forced to zero by the
  momentum constraint for a generic wave, in any number of directions.
* `axis_wave_is_phase12`: for a wave along one axis the momentum constraint is Phase 12's
  condition.

Axioms: none for `unit_birth_slices`; propext for `residual_quantum`, `ripple_3d`,
`cancel_component`; propext and Quot.sound for the rest, plus Classical.choice where omega closes
the axis-birth lemmas. No sorry.


## Ceiling.lean (Phase 14)

Core Lean 4.15, no Mathlib: `lean proofs/lean/Ceiling.lean`.

* `modes_strict_mono`: ripple shapes per block, (m - 2)(m + 1)/2, strictly increase with m.
* `vol_rate_falls`: a fixed energy shared by more directions gives a slower volume rate.
* `kasner_one`: with no energy, at most one direction can expand.
* `perm_const`, `iterate_const`: a rule that treats directions alike keeps equal directions
  equal at every step (without poles, all grow or none).
* `meet_iff`, `threads_cap`: p-dimensional objects keep meeting iff d <= 2p + 1; threads give 3.
* `tensor_defects_meet`, `defect_thread_iff`: the tensor's own (D - 2)-dimensional defects meet
  in every d <= D; they are threads only when D = 3.
* `winding_blocks`, `selfdual`: a born-empty birth along a wound direction breaks energy
  conservation; with momentum, the direction is held at L (L + 1) = p / w.
* `floor_and_cap`: floor and cap together give exactly 3.

Axioms: propext only for `perm_const`; propext and Quot.sound for the rest, plus Classical.choice
where omega closes the arithmetic. No sorry.

## PoleFlip.lean (Phase 15)

Core Lean 4.15, no Mathlib: `lean proofs/lean/PoleFlip.lean`.

* `two_state_channels`: a two-state pole has 2 real flip channels (n(n - 1) for n states).
* `modes_ge_five`, `exactly_three`: births need at least one ripple shape and one two-state flip
  feeds at most 2, which holds only for m = 3 large directions.
* `only_two_states`, `poles_per_birth`, `cap_examples`: in the counting route only two states (one
  or two poles per birth) give 3; three states give 4, four give 5.
* `turn_commutes`, `end_over_end`: in 3D, rotating a screw-like thread about itself or turning it
  end over end keeps its handedness.
* `mirror_in_four`, `mirror_det_four`, `mirror_det_five`: in 4 or more large directions a
  half-turn that keeps the thread fixed turns a right screw into a left one.
* `net_two_values`, `net_bounded`: a toggling pole's ripples have net handedness 0 or 1 quantum.
* `frozen_start`: if 4 or more directions start wider than a birth's reach, the flip gate refuses
  every birth forever.

Axioms: none, propext, Quot.sound, and Classical.choice where omega closes the arithmetic. No sorry.

## HandedSpan.lean (Phase 16)

Checked with core Lean 4.15.0, no Mathlib: `lean proofs/lean/HandedSpan.lean`.

* `flip_flip_of_zero`, `mirror_reached`: if a body never uses axis b, flipping axes b and a does
  what flipping a alone does (the mirror image). That two flips are a rotation is a standard
  fact, not proved here.
* `floor_and_cap`, `turn_span`: arithmetic (a floor of 3 and a cap at span s meet only at s; a
  thread plus a 2-plane is 3). The physics is in the assumptions.
