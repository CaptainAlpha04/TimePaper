# Phase 14: what stops a 4th direction, besides the poles?

Builds on Phase 13 (PR #14, merged), Phase 12 (PR #13), Phase 11 (PR #12), Phase 10 (PR #11) and
Phase 9a (gravity and collapse in 4 or more directions).

The question: Phase 13 derived the floor (births need at least 3 unwound directions) from the
model itself. The ceiling (no more than 3) still comes from Ali's poles, the wound threads of
Phase 9a/10, and Phase 10 found that poles alone pick 3 in only 7 of 432 settings. Is there
something already in the model that caps growth at 3, so that all of 3D comes from one source?
Candidates from the brief: the ripple itself (more shapes to feed), exact cancellation becoming
over- or under-determined above 3, Phase 9a's collapse turned into a birth rule, entropy or the
arrow preferring 3, and the poles themselves coming out of the tensor. Secondary: does any
ceiling rescue Ali's single-block start (0/16) and slow growth?

Labels: Lean-proven, exact, numerical, estimate, published, assumption.
Code: `analysis/ceiling/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/Ceiling.lean` (core Lean 4.15, no Mathlib, no sorry).

## Short answer

**No. Nothing already in the model stops a 4th direction. The ceiling still needs the poles, and
the one thing about the poles the model cannot supply is that they are threads (one-dimensional).**

Everything else about the poles can now be derived, and the search narrowed the question a lot:

1. **The floor rule cannot be the ceiling.** Exact cancellation gets easier with more open
   directions, not harder: the smallest whole-number cancelling cluster is the same 5 births in
   3, 4 and 5 open directions [exact], and the number of free patterns grows, 2, 5, 9 for
   m = 3, 4, 5 [exact, Lean].
2. **Smooth gravity has no ceiling.** A held direction that is released catches up with the
   others within about two expansion times; its leftover unevenness dies like 1/volume
   [exact + numerical; published as cosmic no-hair, Wald 1983, and the moduli problem]. A fixed
   energy shared by more directions gives each a slower rate (relative volume rate 1.00, 0.94,
   0.91 for 3, 4, 5) [exact, Lean], a mild preference for fewer, not a stop.
3. **Ripple energy does not cap it.** Cancelling one birth costs less extra ripple energy in more
   directions (3.6, 2.8, 2.6 for 3, 4, 5) [numerical]; the extra shapes are already in the vacuum
   and births do not pay for them one by one [argument].
4. **Collapse slows growth but never stops it**, and acts too late and at too large a size
   [numerical + estimate].
5. **Entropy prefers more directions, not 3** [exact].
6. **A symmetry wall.** Without poles, any rule that treats directions alike opens all of them or
   none [Lean: perm_const, iterate_const; numerical]. A ceiling needs something that tells
   directions apart. The only such thing in the model is extended objects that meet and
   annihilate, and p-dimensional objects keep meeting only in 2p + 1 or fewer large directions
   [Lean; published counting]. Threads give 3. The tensor's own defects are (D - 2)-dimensional,
   meet in every number of directions, and never hold anything small [Lean].
7. **The poles' blocking rule is derivable.** If a pole carries energy in proportion to the length
   it is wound around, a born-empty birth along it breaks energy conservation [Lean]. With
   momentum as well, a direction is held at a fixed small size, not just blocked [Lean; published
   analogue].
8. **One rule does give 3 without poles,** sturdily, including from Ali's single block: "a birth
   may feed at most B ripple shapes on the wide directions". But it picks the largest m with
   (m - 2)(m + 1)/2 <= B, so 3 needs B = 2 to 4 [exact; numerical, every universe]. That is the
   number 3 written as a budget, not a derivation.

So the theory now stands on two inputs for 3D, down from more: the floor is derived (Phase 13),
the ceiling is "poles are threads". If a physical reason fixed the ripple budget at 2 to 4 shapes
per birth, that would replace the poles entirely; nothing in the model does that yet.

## The derivation

### A. Smooth gravity (exact, numerical, Lean)

Bianchi I with a constant energy density rho (Phase 10's leak, or Lambda), D directions with
rates H_i, total rate theta = sum H_i:

  dH_i/dt = -theta H_i + 2 rho / (D - 1),   theta^2 - sum H_i^2 = 2 rho.

The shear sigma_i = H_i - theta / D obeys d sigma_i / dt = -theta sigma_i, so sigma_i times the
volume is conserved and the shear dies as 1/volume. Releasing k held directions (script 01, A1):
their rate goes from 0 to the common rate within 2/H* and they gain about 9.8 e-folds by 10/H*
for D = 4, 5, 6, 9; shear times volume constant to 1e-11 to 1e-9 [numerical check of an exact
result]. With rho = 0 (Kasner) the constraint sum_{i<j} H_i H_j = 0 with all H_i >= 0 allows at most
one growing direction [Lean: kasner_one]: expansion needs energy, and energy expands every
released direction.

Sharing a fixed rho among m directions: m H = sqrt(2 rho m / (m - 1)), which falls with m
[Lean: vol_rate_falls]. Relative to 3: m = 2: 1.155, 4: 0.943, 5: 0.913, 8: 0.873 (A2). A
preference for few directions, but the dynamics above opens every released direction anyway.

### B. Exact cancellation above 3 (exact, Lean)

Phase 13's scalar constraint, one +1 birth at the centre of an open box, partners along the other
open directions (script 02):

| | free patterns per wave (m-2)(m+1)/2 | fewest whole partners (box 5) | fractional total, box 5 / 7 / 9 |
|---|---|---|---|
| 2 open + wound | 0 | 17, largest 4 | 6.00 / 12.00 / 20.00 (grows with the box) |
| 3 open | 2 | 5, largest 1 | 2.00 / 2.54 / 2.91 |
| 4 open | 5 | 5, largest 1 | 1.94 / 2.44 / 2.79 |
| 5 open | 9 | 5, largest 1 | 1.89 / 2.38 / - |

With partners limited to a reach r around the birth, the smallest reach that cancels exactly is
2 blocks in 3, 4 and 5 open directions alike (5 partners each) [exact integer optimisation].
Constraints per block grow like m + 1, unknowns like m(m + 1)/2, so the system gets looser with
every extra direction [exact; Lean: modes_strict_mono]. The rule that makes 2 fail cannot make 4 fail.

### C. Ripple energy (numerical, argument)

Minimum extra gradient ("ripple") energy needed to cancel one birth exactly (script 03, C1):

| open | box | lone birth | partners | total |
|---|---|---|---|---|
| 3 | 5 / 7 / 9 | 6.0 | 3.63 / 3.71 / 3.72 | 9.6-9.7 |
| 4 | 5 / 7 | 8.0 | 2.84 / 2.85 | 10.8 |
| 5 | 5 | 10.0 | 2.57 | 12.6 |

The lone birth's own cost (2m, a spike with 2m neighbours) rises with m, but it is paid whatever
the cancellation; the part that cancellation needs falls. The zero-point motion of every ripple
shape is already in the vacuum a block is born into (Phase 10), so a 4th direction does not ask
births to pay per shape; that vacuum energy is the cosmological-constant problem, the same for
any m [argument].

### D. Collapse (numerical, estimate)

Phase 9a: in 4 or more large directions orbits and clusters collapse, so clocks inside horizons
stop. Toy with that feedback (births slow by a share s once 4 directions are large; script 04, D1,
D = 9): with no poles all 9 directions end large for s = 0, 0.85, 0.99, and 88% still reach 6 or
more at s = 0.999 [numerical]. Collapse slows, never stops. It also comes too late: the race is
decided while directions are a few hundred blocks wide, long before any bound matter exists
[estimate]. And a 4th direction held at the size of the first structures would be far above the
tens-of-micrometre limit from inverse-square tests [estimate; published limits, Eot-Wash].

### E. Entropy and the arrow (exact)

E ripple quanta among N blocks with (m - 2)(m + 1)/2 shapes each have C(E + M - 1, E) states,
M = N (m - 2)(m + 1)/2, strictly increasing in m. N = 1000, E = 5000: log(states) = 4182, 6926,
9119 for m = 3, 4, 5 (script 04, E2). An arrow toward higher entropy prefers more directions.
Phase 9c's arrow (one-block start, irreversible growth) is the same in any number of directions.

### F. The symmetry wall and the poles (Lean, numerical, published)

* **Symmetry** [Lean: perm_const, iterate_const]: a step rule that commutes with every swap of two
  directions keeps "all directions equal" equal forever. Toy, no poles: D = 4, 5, 6, 9 end with
  exactly D large in every universe (F1). Unequal random starts (2 to 6 blocks) change only who is
  first: the size-blind arms still open all 9 or none (script 07, H1).
* **What tells directions apart** must be something extended that is either there or gone in
  each direction. Two p-dimensional objects keep meeting (and can annihilate) in d large
  directions iff 2(p + 1) >= d + 1, i.e. d <= 2p + 1 [Lean: meet_iff; Brandenberger-Vafa 1989,
  Alexander-Brandenberger-Easson 2000]. Threads: d <= 3 [Lean: threads_cap].
* **The tensor's own defects** (a swirl turns one plane and leaves D - 2 directions alone) are
  (D - 2)-dimensional, so for D >= 3 they meet in every d <= D [Lean: tensor_defects_meet]: they
  always annihilate and never hold a direction small. They are threads only if D = 3 [Lean:
  defect_thread_iff], which would be assuming the answer.
* **The blocking rule** [Lean: winding_blocks]: a pole with energy w per block wound around a
  direction gives E = w L + e0; a born-empty birth (Phase 10, energy conserved) changes E by w,
  allowed iff w = 0. With momentum p as well, E = w L + p / L and a birth L -> L + 1 conserves
  energy iff p = w L (L + 1) [Lean: selfdual]: the direction sits at a fixed small size (published
  analogue: Patil-Brandenberger 2004, Watson 2004, string-gas moduli stabilisation).

### G. Letting ceiling rules run wild (numerical)

480 random settings over five ceiling arms (shared energy budget, ripple-shape budget,
Casimir-like small-direction cost, collapse feedback, ripple budget counted on wide directions),
D = 5 to 10, random birth rates, poles W = 0, 1, 2, 6 (script 05). A setting "gives 3" if at
least 12 of 16 universes end with exactly 3 large.

| arm | no poles | W = 1 | W = 2 | W = 6 |
|---|---|---|---|---|
| none (Phase 13) | 0 / 22 | 14 / 22 | 13 / 19 | 10 / 21 |
| shared energy budget | 0 / 20 | 9 / 17 | 11 / 21 | 4 / 11 |
| ripple-shape budget | 0 / 19 | 11 / 20 | 15 / 24 | 11 / 21 |
| Casimir-like cost | 0 / 27 | 2 / 21 | 4 / 20 | 6 / 21 |
| collapse feedback | 0 / 15 | 4 / 12 | 18 / 26 | 14 / 23 |
| ripple budget, wide directions | 2 / 15 | 16 / 25 | 14 / 19 | 4 / 19 |

Only the last arm ever gives 3 without poles. With its ruler set to a birth's own reach (one
block, Phase 13) and Ali's single-block start, every universe ends with the largest m such that
(m - 2)(m + 1)/2 <= B (script 06): B = 1 gives 2, B = 2 to 4 gives 3, B = 5 to 8 gives 4, B = 9
gives 5, for D = 5 and 9 and three birth rates (288 universes) [exact + numerical]. It rescues the
single-block start (0.88 to 1.00) and slow growth (1.00 at h = 0.0005) where the poles do not
[numerical]. But B is the answer in disguise. Reading B = 2 as "a ripple has two polarisations"
is circular, since that holds only in 3 large directions.

Single-block start and slow growth with the other arms, D = 9, Phase 10 poles (script 05, G2):

| arm | standard | L0 = 1 | L0 = 2 | h = 0.001 | h = 0.0005 |
|---|---|---|---|---|---|
| none | 1.00 | 0.00 | 0.44 | 0.94 | 0.56 |
| shared budget | 1.00 | 0.00 | 0.44 | 0.94 | 0.56 |
| Casimir-like | 0.44 | 0.00 | 0.00 | 0.06 | 0.00 |
| collapse | 1.00 | 0.00 | 0.44 | 0.94 | 0.56 |

None of the honest arms rescues the single-block start (all 9 directions open, because the poles
annihilate on a one-block grid before anything grows).

## Referee points (the red team)

* **"The ruler arm works, so call it derived."** No: its constant B between 2 and 4 is the number
  3 restated (G3a). It is recorded as the cleanest place to look for a real mechanism.
* **Symmetry lemma loophole.** The lemma covers rules that ignore sizes. Rules that react to which
  directions are already wide (first come, first served) escape it, but then something must say
  how many may win; that is the budget above, or the poles' 2p + 1.
* **Smooth GR versus the grid.** Part A is the smooth limit. On the grid, held directions stay
  held only if something blocks births; that is again the poles.
* **Ripple energy measure.** C1 uses a nearest-neighbour gradient energy; the trend (cheaper with
  more directions) is the same for the minimum-norm size (0.58, 0.35, 0.26), so it does not
  depend on the choice of measure [numerical].
* **Unit stretch at the birth.** A whole-block birth is a strain of about 1 at its own block, so
  Phase 13's linear counting fails within about one block of each birth, like a dislocation core;
  the core adds a fixed energy per birth, the same for every m [estimate]. Phase 13's floor stands.
* **Collapse could be stronger in the real 4D universe.** Even total stopping of clocks inside
  structures leaves the expansion between them, and the timing argument (D2) holds regardless.
* **Pole energy is an assumption.** winding_blocks needs poles to carry energy in proportion to
  wound length (like a string's tension). That is the natural reading of a wound thread, but it
  is an assumption, not derived.

## Published or possibly new

* Published: cosmic no-hair (Wald 1983) and the moduli problem; brane-gas counting d <= 2p + 1
  (Brandenberger-Vafa 1989, Alexander-Brandenberger-Easson 2000); self-dual stabilisation of
  wound directions (Patil-Brandenberger 2004, Watson 2004); inverse-square limits (Eot-Wash).
* Possibly new in this framing: the symmetry wall for count-based birth rules; the tensor's own
  (D - 2)-dimensional defects meeting in every dimension, so they cannot be the poles; the
  ripple-shape budget as the single number that would replace the poles.

## Open

* Is there a physical reason a birth can source only 2 to 4 ripple shapes? If so, 3D would come
  from one source.
* Can "poles are threads" follow from something else in Ali's picture, for example the arrow as a
  1D pole (his own image) wrapping the small directions?
* The single-block start and slow growth still fail with poles; only the budget rule rescues them.
* Literature check on the possibly-new items.
