# Phase 15: every new block is one flip of Ali's two-state pole

Builds on Phase 14 (PR #15, merged), Phase 13 (exact cancellation, births make tensor ripples,
need >= 3 directions) and Phase 10 (empty births, the tilt link).

The question: Ali confirmed that his pole has two polarity states and that each new block gets
one flip. Phase 14 found one pole-free rule that gives 3D, "a birth feeds at most B ripple shapes",
but only with B = 2 to 4 chosen by hand. If a flip of a two-state object can feed only 2 kinds of
ripple, B = 2 would come from the pole and 3D would follow. Tested: does it cap growth at exactly 3
without putting 2 in by hand; does it rescue the single-block start and slow growth; is it
consistent with Phases 10-14 and does it change the tilt prediction; and every alternate branch
(flips per birth, more states, flips that cancel, what "polarity" means, where the pole sits).

Labels: Lean-proven, exact, numerical, estimate, published, assumption.
Code: `analysis/flip/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/PoleFlip.lean` (core Lean 4.15, no Mathlib, no sorry).

## Short answer

> **Correction (Phase 16 and the referee review, docs/referee-review.md R1).** The cap at 3 in
> this phase's toy is an input, not a result. Gate 8 in `analysis/flip/ftools.py` blocks births
> once more than 2 directions are wide; that number is written into the code, and changing it to
> K gives K large directions (K = 4 gives 4D in 16/16 universes). The symmetry fact used here (a
> left/right twist about a thread is distinct only in 3 directions) is true, but it does not make
> 3 come out of the pole: it moves the choice of 3 into the choice of a twisted thread. Phase 16
> (`docs/phase16-pole-shapes.md`) computes the gate from each pole shape instead and finds that
> every shape caps space at its own span. The original text follows unchanged, read it with this
> correction in mind.

**Original wording: "Yes, with one reading of the pole: if its polarity is a handedness (a left or
right twist about the thread, like a screw), 3 large directions come out of the pole, robustly,
without choosing any number by hand. If its polarity is only which end points forward, nothing caps
growth."** (Overclaimed: see the correction above.)

1. **Two states do not mean two ripple kinds by themselves.** What counts is the number of ways
   the pole can flip: a two-state pole has exactly 2 real flip channels (the two off-diagonal
   operators), an n-state pole n(n - 1) [exact; Lean: `two_state_channels`]. A flip that emits one
   ripple quantum feeds at most that many shapes per wave, in any number of directions [exact,
   numerical check: min(channels, shapes) in m = 3 to 6]. So the "2" now comes from the pole and
   does not assume 3D, which removes Phase 14's circularity.
2. **Counting route.** With Phase 14's premise that a birth must feed every ripple shape on the
   wide directions [assumption], 2 channels give exactly 3: shapes per wave are 0, 2, 5, 9 for
   m = 2, 3, 4, 5, and births need at least one (Phase 13) [Lean: `exactly_three`]. Only n = 2
   states gives 3 (3 states give 4, 4 give 5) [Lean: `only_two_states`, `cap_examples`].
3. **Symmetry route (stronger).** A flip that carries a turn about the thread needs the rotations
   around the thread to form a circle, which happens only in 3 large directions [exact]. In 3D a
   right screw stays right under every rotation, including turning it end over end [Lean:
   `turn_commutes`, `end_over_end`]. In 4 or more, a half-turn that leaves the thread in place
   turns a right screw into a left one [Lean: `mirror_in_four`; numerical search], so "up" and
   "down" would be one state seen from two angles and a flip would not be a real event. With the
   floor from Phase 13, this gives exactly 3, and it does not care how many twist levels the pole
   has or how many flips a birth takes. The geometry does the work, not the number 2.
4. **The flip hands its turn to the ripple.** For a wave along the thread, a charge-2 flip feeds
   exactly the helicity-2 ripple, both polarisations [exact]: the flip's two units of turn are the
   ripple's. One flip per birth, one ripple quantum per birth, angular momentum kept.
5. **Growth.** From Ali's single block, every universe ends with exactly 3 large directions, for
   D = 5, 9, 12, every birth rate, slow growth (h = 0.001, 0.0005), every ruler (1 to 10 blocks),
   with or without Phase 10's wound poles [numerical, 16 to 48 universes per setting]. The
   single-block start (0/16 in Phase 14) and slow growth (needed ~9 small directions) are both
   fixed. The thread's direction is always one of the 3 [numerical, 48/48].
6. **It now needs a small beginning.** If 4 or more directions start wider than a birth's reach,
   no birth is ever allowed [Lean: `frozen_start`; numerical: 2-6 block starts freeze with a
   1-block ruler]. Phase 14's problem has turned around: Ali's one-block Big Bang is not a
   problem for the rule, it is required by it, and it matches Phase 9c's low-entropy start.
7. **Prediction.** The tilt link n_t = (2/p)(n_s - 1) = -0.023 is unchanged [argument]. New: the
   ripples births make carry no net handedness (no circular polarisation), because a two-state
   pole can only toggle, so its births alternate left and right [Lean: `net_bounded`]. If each
   flip emits one quantum at the block scale, the tensor signal is boosted about 60x at every
   scale, so r goes up and Phase 10's block size moves from 800-3,000 to about 6,000-23,000
   Planck lengths, with n_t unchanged [estimate]. If one pole pointed the same way across the
   whole sky, the background would be 8x stronger along it (l = 2 and 4 multipoles 10/7 and
   1/14) [exact]; many poles pointing every way average to no pattern.

## What fails

* **Polarity as "which end points forward"** (no twist): the only sources a rotation-respecting
  law allows are the thread's own direction and the identity, so a flip feeds 1 shape per wave in
  every m [exact]. Counting route: births stop at 2 directions, which have no ripples; symmetry
  route: no ceiling at all, all directions open [numerical].
* **The pole as the arrow of time itself**: every space rotation leaves it alone, the only source
  left is the identity, which has no ripple part, so it feeds 0 shapes in every m [exact]. The pole
  that does this job has to be a thread in space. (The arrow can still be what the thread's
  polarity points along; it cannot be the thread.)
* **A thread with energy per length (tension)**, as in Phase 14's wound poles: births along it
  break energy conservation (Phase 14 `winding_blocks`), its direction never grows, and growth
  stops at 2 [numerical, every setting]. The thread must lie along a large direction and stretch
  freely. This is the opposite of the wound-thread ceiling of Phases 9a and 14: one or the other.
* **Starts with 4 or more directions already wider than a birth's reach** freeze (above).
* **More states or more poles in the counting route**: 3 states give 4 large directions, 4 states
  give 5, three poles flipping per birth give 4 [Lean + numerical].

## Derivations

### A. Flip channels and shapes fed (exact, numerical; `01_flip_channels.py`)

A flip changes the pole's state, so it couples to the field through the off-diagonal operators of
the pole: for two states, sigma_x and sigma_y, 2 real channels; for n states, n(n - 1). If one
flip emits one ripple quantum (linear coupling), each channel is one source tensor, and for a wave
along k the shapes fed are the rank of the source tensors' transverse-traceless parts. Random
couplings, 200 waves each:

| m | shapes per wave | n = 2 (2 channels) | n = 3 (6) | n = 4 (12) |
|---|---|---|---|---|
| 3 | 2 | 2 | 2 | 2 |
| 4 | 5 | 2 | 5 | 5 |
| 5 | 9 | 2 | 6 | 9 |
| 6 | 14 | 2 | 6 | 12 |

Sources a rotation-respecting law allows (shapes fed per generic wave):

| reading of the pole | m = 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| thread, two ends (no turn) | 0 | 1 | 1 | 1 | 1 |
| thread, handedness, turn 1 | 0 | 2 | none | none | none |
| thread, handedness, turn 2 | 0 | 2 | none | none | none |
| thread, handedness, turn 3 | 0 | none | none | none | none |
| time pole | 0 | 0 | 0 | 0 | 0 |

"none" means no source tensor exists: a flip carrying a turn needs the rotations around the thread
to be a circle, and for m >= 4 they are SO(m - 1), which has no one-dimensional turn other than
none (it is a semisimple group) [exact; published group theory]. A thread lying along a small
direction is the time-pole row for the large directions.

### B. Screws in 3 and 4 directions (exact, Lean, numerical; `02_handedness_pattern.py`)

A screw is a line plus a turn about it. In 3 directions, rotations about the line commute with the
turn [Lean: `turn_commutes`, for any rotation], and turning the line end over end reverses both
the line and the turn, so the screw keeps its hand [Lean: `end_over_end`]. Brute-force search over
all rotations: the mirror screw is never reached (best distance 2.83). In m = 4, 5, 6 the search
reaches it (distance below 1e-12), and the half-turn diag(1, 1, -1, -1, ...) does it exactly,
keeping the thread's line and with determinant +1 [Lean: `mirror_in_four`, `mirror_det_four`,
`mirror_det_five`]. This is the familiar fact that a 3D left hand can be turned into a right hand
through a 4th direction [published].

Ripple power from one pole's flips at angle theta to the thread, both flip directions:
proportional to (1 + cos)^4 + (1 - cos)^4 (ratio constant to 1e-6), 8x along versus across,
multipoles relative to the average l = 2: 1.42857 (10/7), l = 4: 0.07142 (1/14), others 0 [exact].

Net handedness after N births on one pole: at most 1 for N = 10, 1000, 100000 (toggling), versus
2.5, 23.7, 236 if each birth chose its hand at random [Lean: `net_two_values`, `net_bounded`].

### C. Growth (numerical; `03_growth.py`)

Toy universe of Phases 10-14 with two gates: "budget B = 2" (counting route) and "hand" (a screw
thread along direction 0; a birth is allowed only while the rotations keeping the thread among the
wide directions stay a circle). "Wide" = longer than a ruler (1 block, a birth's reach). Each birth
in a burst is checked separately.

| gate | D = 5 | D = 9 | D = 12 | slow h = 0.001 / 0.0005 | 2-6 block start, ruler 1 |
|---|---|---|---|---|---|
| none (Phase 13) | 5 | 9 | 12 | 9 / 9 | all open |
| budget B = 2 | 3 (48/48) | 3 (48/48) | 3 (48/48) | 3 / 3 (16/16) | frozen (0) |
| hand | 3 (48/48) | 3 (48/48) | 3 (48/48) | 3 / 3 (16/16) | frozen (0) |
| hand + tension | 2 | 2 | 2 | 2 / 2 | frozen (0) |

Ruler 1, 2, 3, 5, 10 blocks from one block: 3 in every universe for both gates. From 2-6 blocks the
outcome depends on how many directions start wider than the ruler: ruler 10 gives 3 in 16/16. With
Phase 10's wound poles (W = 1, 2), one-block start: 3 in 32/32 for both gates.

### D. Branches (gate exact given the route; outcome numerical; `04_branches.py`)

| route | branch | gate | 3 large (one block / 2-6 blocks) | usual end |
|---|---|---|---|---|
| counting | two states, one flip per birth | B = 2 | 1.00 / 1.00 | 3 |
| counting | same pole flips twice per birth | B = 2 | 1.00 / 1.00 | 3 |
| counting | two poles flip per birth | B = 4 | 1.00 / 1.00 | 3 |
| counting | three poles flip per birth | B = 6 | 0 / 0 | 4 |
| counting | three-state pole | B = 6 | 0 / 0 | 4 |
| counting | four-state pole | B = 12 | 0 / 0 | 5 |
| counting | two ends, 1 pole | B = 1 | 0 / 0 | 2 |
| counting | two ends, 2 or 4 poles per birth | B = 2, 4 | 1.00 / 1.00 | 3 |
| counting | time pole, or no flip | B = 0 | 0 / 0 | 2 |
| symmetry | screw thread along a big direction | hand | 1.00 / 0.75 | 3 |
| symmetry | screw thread with tension | hand + tension | 0 / 0 | 2 |
| symmetry | two ends (no turn) | none | 0 / 0 | 9 |
| symmetry | time pole | B = 0 | 0 / 0 | 2 |

(2-6 block starts here use a 5-block ruler so they are not frozen; the 0.75 is the start where 3
directions other than the thread were already wide, which freezes.) Flips that cancel (up then
down in one birth) and any number of flips per birth fall under the screw row: every flip still
carries a turn.

### E. Prediction (argument, estimate, Lean; `05_prediction.py`)

* Tilt link: births are still counted the same way and H(t) is unchanged, so n_t = (2/p)(n_s - 1)
  stays -0.023 (p = 3) or -0.018 (p = 4) [argument; Phase 10 Lean]. The flip gate only blocks
  births along small directions.
* r: if each flip emits one quantum at the block scale, each mode collects n = 3 pi^2 ~ 30 quanta
  while passing through that scale (independent of the band width), multiplying tensor power by
  1 + 2n ~ 60 at every scale. r goes up ~60x, n_t stays, block size bound 800-3,000 to about
  6,000-23,000 Planck lengths [estimate].
* No net circular polarisation of the birth ripples [Lean]. A parity-violating source (for example
  Chern-Simons gravity) would give some.
* Anisotropy only if one pole is aligned across the sky [exact]; otherwise none.

## Referee points (the red team)

* **"Handedness is your reading, not Ali's."** Yes. Ali said two polarity states. The result
  needs those states to be a left/right twist about a thread. Read as "which end points forward",
  the flip feeds one shape and nothing caps growth. This is the single input left, and it is a
  question for Ali, not a derivation.
* **The symmetry route's premise**: a birth law must treat all rotations alike once directions
  are wide (otherwise the law picks a direction, which Phases 5 and 6 rule out). Fair, but it is
  an assumption about how births work, not derived from Phases 10-13.
* **A two-state pole in 4D could be a spin-1/2 doublet.** Then the flip operators mix with the
  no-flip operator under rotations about the thread, so "a flip happened" depends on the axis you
  pick. That is the same failure as B1 in other words, not a loophole.
* **The counting route still leans on Phase 14's "feed every shape" premise**, and it only gives
  3 for one or two flipping poles per birth. The symmetry route does not need either.
* **The gate is a rule in the toy.** Once the gate is written down, 3 follows almost by
  construction. The toy only shows that floor and ceiling together do not jam: the derivation is
  in parts A and B.
* **The single-block start is now required**, not optional. That is a strength (it ties to Phase
  9c and Ali's Big Bang) and a cost (any bigger start freezes).
* **Thread placement**: the thread must lie along a large direction and stretch freely. A
  tension-locked wound thread (Phase 14's pole energy) stops at 2. The two pole pictures cannot
  both be true of the same thread.
* **One quantum per flip** is assumed (linear coupling). Self-interaction of ripples can spread
  shapes after emission; it does not change which emissions are allowed.
* **Energy of the flip**: the two twist states are mirror images, so they have equal energy; the
  ripple's energy comes from the birth (Phases 10-13), the flip supplies the turn. Not a problem,
  but the energy bookkeeping of Phase 13 (~1e6x cost estimate) is still open.

## Published or possibly new

* Published: no one-dimensional turns for SO(n), n >= 3 (group theory); 3D chirality undone
  through a 4th direction; helicity-2 gravitons, d^2 rotation matrices; Phase 10's references.
* Possibly new in this framing: a two-state handedness flip per birth as the ceiling on space
  directions; "the floor and ceiling together require a one-block start"; no circular
  polarisation of birth ripples; the ~60x boost to r from one quantum per birth.

## Open

* Is Ali's polarity a twist (left/right screw)? If yes, all of 3D comes from his pole.
* Where does the thread come from, and why does it stretch freely?
* The flip's coupling strength (exactly one quantum per flip) and Phase 13's energy cost.
* Literature check on the possibly-new items.
