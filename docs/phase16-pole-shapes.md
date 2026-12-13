# Phase 16: which pole shapes cap space at 3, with no number written in

Builds on Phase 15 (PR #16, merged), the hostile referee review (PR #17, merged), Phase 13 (births
make tensor ripples, which need at least 3 directions) and Phase 14 (only an extended object can
cap a 4th direction).

The question (Ali, Dec 13): "Test how and which shapes satisfies it." The referee showed that the
Phase 15 toy had the cap written in: gate 8 blocked births once more than 2 directions were wide,
and changing that number to K gave K large directions. So this phase rebuilds the test with no
dimension number anywhere. Each pole shape is put into a space of D big directions, and an orbit
search decides, for every number of wide directions, whether the pole's two states (the shape and
its mirror image) are still different states. Births are allowed only while they are. Then the
toy universes are run with each shape's own gate.

Labels: Lean-proven, exact, numerical, estimate, published, assumption.
Code: `analysis/shapes/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/HandedSpan.lean` (core Lean 4.15, no Mathlib, no sorry).

## Short answer

**Every pole shape caps space at its own span: the number of directions the shape itself fills.
A handed thread (twisted like a screw, knotted, or carrying a turn) fills exactly 3: its own line
plus the 2-plane that a turn needs. So 3 = 1 + 2, where the 1 is Ali's own "1D pole". Nothing in
the code names 3 any more; it comes from the shape. But it is not free: a sheet gives 4, a
generic body gives its own span, and a pole whose two states are only "which end points forward"
gives no cap at all.**

What this means for the whole theory: Phase 13 already explained why space cannot have fewer
than 3 big directions (births make tensor ripples, which need 3). This phase explains the upper
side as a property of the pole's shape instead of a rule typed into a toy. If Ali's pole is a
1-dimensional thread whose two polarity states are a left and right twist, the floor (at least 3)
and the cap (the twisted thread's span, 3) meet at exactly 3. The choice that remains is the
pole's shape, and that choice is Ali's original picture (a 1D pole) plus one reading of
"polarity" (a twist). It is the same "1 + 2 = 3" behind two well-known facts: a closed loop can be
knotted only in 3 directions, and strings meet generically only in at most 3 (Brandenberger and
Vafa 1989). So the answer is mostly known mathematics, applied to Ali's pole.

## How the test works

1. **Distinct states** (part A). A pole state is a shape; the other state is its mirror image. In
   m big directions the two are the same state if some rotation of those m directions turns one
   into the other. An orbit search (nearest-point matching plus best rotation, 1,000 random
   starts, tolerance 1e-6) looks for that rotation [numerical]. If any big direction is unused by
   the shape, flipping that direction together with the mirror direction is a rotation that
   mirrors the shape [Lean for the coordinate step, `flip_flip_of_zero`; that two flips make a
   rotation is a standard fact, Möbius 1827, published].
2. **Gate** (part C). For D big directions and every count of wide ones, the gate allows a birth
   only if the pole's states are still distinct afterwards. The gate is whatever the search
   returns; no number is typed in.
3. **Growth** (part D). The Phase 10-15 toy universe, unchanged except that gate 8 is replaced by
   the computed table.
4. **Small directions.** Two branches. A: the small directions are rigid (no mirror symmetry of
   their own). B: every small circle can be reflected.

## Results

### A. Which shapes are distinct from their mirror, and where  [numerical; `01_mirror_orbit.py`]

| shape | directions it fills | distinct from mirror in m big directions |
| --- | --- | --- |
| thread end (an arrow, "which end points forward") | 1 | only m = 1 |
| flat ribbon | 2 | never (it has its own mirror symmetry) |
| flat spiral, thread with a flag at one end | 2 | only m = 2 |
| screw (twisted thread), twisted ribbon, trefoil knot | 3 | only m = 3 |
| twisted sheet | 4 | only m = 4 |
| generic bodies (3 random ones for each k = 1 to 6) | k | only m = k (18/18) |

Sanity check: with reflections allowed, the search found the mirror in 119/119 cases.

### B. The turn-charge route agrees  [exact; `02_turn_charge.py`]

A flip can carry a turn (a charge under rotations around the pole) only if the rotations that keep
the pole in place have a one-parameter piece that commutes with the rest. That happens only for a
2-plane normal to the pole: a point (p = 0) needs m = 2, a thread (p = 1) m = 3, a sheet (p = 2)
m = 4, a volume (p = 3) m = 5. For the thread, charged flips feed the 2 ripple polarisations at
m = 3 and feed nothing at m = 4 or more. So the "turn" reading and the "handedness" reading give
the same number for every pole dimension: p + 2.

### C. The gates each shape implies  [numerical; `03_gate_tables.py`]

Highest number of wide directions reachable one birth at a time, D = 5 / 9 / 12:

| shape | branch A (rigid small space) | branch B (reflectable small circles) |
| --- | --- | --- |
| thread end | 4 / 8 / 11 (no cap) | 0 (frozen) |
| flat spiral | 2 / 2 / 2 | 0 |
| screw, trefoil | 3 / 3 / 3 | 0 |
| twisted sheet | 4 / 4 / 4 | 0 |
| generic body filling 5 | 5 / 5 / 5 | 5 / 0 / 0 |
| frame of every direction | 5 / 9 / 12 (no cap) | 5 / 9 / 12 (partial search) |
| turn charge on a thread | 3 / 3 / 3 | not applicable |

Where the shape's other axes sit (along wide directions first, or fixed axes) changes nothing.

### D. Growing universes  [numerical; `04_growth.py`]

From Ali's one-block start, every universe ends with as many large directions as its pole shape
fills, for D = 5, 9 and 12 and growth rates 0.003, 0.008 and 0.02 (48 universes per line):

* screw, trefoil, turn charge: **3 in 48/48** at every D.
* twisted sheet: 4 in 48/48. Flat spiral: 2 in 48/48. Generic body filling 5: 5 in 48/48.
* thread end: D - 1 in most universes (77% to 92%), 1 in the rest: no cap.
* no gate at all, or a frame of every direction: D, always.
* branch B: 0 large directions, always (frozen).
* slow growth (0.001 and 0.0005): the same (screw, trefoil and turn charge 3 in 16/16).
* the ruler that defines "wide" (1, 3 or 10 blocks): screw 3 in every case.
* with Phase 10's wound poles: screw 3 in 32/32.
* starts wider than one block (2 to 6 blocks): 0 for every handed shape (frozen), as in Phase 15,
  except with a ruler of 10 blocks (3 in 16/16).

### E. Knots and links  [published]

* A closed loop (a 1-dimensional curve) can be knotted only in 3 directions; in 4 or more every
  knot can be untied (general position; Zeeman's unknotting results for higher codimension).
  More generally a p-dimensional sphere can knot only in p + 2 directions.
* Two loops can link only in 3 directions (a p-sphere and a q-sphere link in p + q + 1).
* Some knots equal their own mirror image (the figure-eight knot), so a knot gives a two-state
  pole only if it is a handed (chiral) knot like the trefoil.
* Does the toy use this? It uses the handedness (chirality) of the knot, which part A confirms is
  3-only. It does not simulate untying, so "knotted only in 3D" is cited, not tested here.

## Breaking every claim

* **"3 is derived."** No. 3 is the span of a twisted thread. Pick a twisted sheet and the same
  machinery gives 4. What the test shows is that the cap equals the shape's span, so the number
  now lives in the shape, not in the code. The remaining input is "the pole is a 1-dimensional
  thread and its polarity is a twist". The first half is Ali's own picture; the second half is a
  reading of "polarity" that Ali has not confirmed.
* **End orientation fails.** If the two states are only which end points forward, they are
  distinct only while the thread's own line is the one wide direction, or while the thread lies in
  the rigid small space. In the second case they stay distinct however many other directions grow,
  so nothing caps them (D - 1 large in the toy). This reading is out.
* **Flat shapes and the flagged thread give 2.** The toy lets 2 large directions stand because its
  floor counts unwound directions, not wide ones; Phase 13 says 2 big directions need
  compensation at Hubble distances, so these are out by Phase 13, not by this toy.
* **The small directions must not be mirror-symmetric.** If any small circle can be reflected, a
  thread that does not fill every small direction is never distinct from its mirror, so no birth
  is ever allowed (branch B, frozen everywhere). This is the same lesson as the old Kaluza-Klein
  handedness problem (Witten 1981): handedness in the big directions needs a small space without
  mirror symmetry. New cost for the theory: the small directions must be handed.
* **Bigger starts freeze.** Any start where more directions are already wide than the pole fills
  never grows (except with a 10-block ruler). Ali's one-block start is required, as in Phase 15.
* **The search could miss a rotation.** It found the mirror 119/119 times when reflections were
  allowed, and every "distinct" verdict sits at a distance of 0.02 or more against matches at
  about 1e-30. The branch B frame search tried single flips only, so that line is partial.
* **The gate premise** (a birth is allowed only while the two states stay distinct) is an
  assumption about how births work, carried over from Phase 15, not derived.
* **Phase 15 costs that stay:** the pole cannot also be the arrow of time; the thread must
  stretch freely; block size 6,000 to 23,000 Planck lengths (Phase 15 estimate, unchanged here).

## Referee must-fix points handled here

1. Labels: the Lean file proves coordinate flips and arithmetic only, and says so at its top.
   Physics claims here are numerical (toy), exact (linear algebra) or published.
5. One pole picture: a 1-dimensional thread whose two states are a left and right twist (span 3).
   The other shapes are tested only to show what each would give.
6. One block size: this phase does not change it (Phase 15's 6,000 to 23,000 Planck lengths).
7. Phase 15's "3 follows from symmetry" is corrected in `docs/phase15-pole-flip.md`: 3 was an
   input there.
8. Prior work: Möbius (1827, mirror images by rotation in one more dimension); knot theory
   (codimension-2 knotting, Zeeman's unknotting theorems; linking dimension p + q + 1);
   Brandenberger and Vafa (1989, strings and 3 large dimensions); Witten (1981, Kaluza-Klein and
   handedness); Ehrenfest (1917) and Tegmark (1997) on why 3 dimensions.

The remaining must-fix points (tilt steeper than first stated, energy of a new block, random births
versus exact cancellation, Mathlib compilation, Lorentz gravity) are not touched here.

## Working

* A computed gate with no number in it: every shape caps space at its own span [numerical].
* A twisted, knotted or turning thread gives exactly 3, in every toy setting from a one-block
  start [numerical], with the same number from the turn-charge route [exact].
* The reason is "1 + 2": a thread plus the plane its turn needs [Lean arithmetic, published
  knot and string facts].

## Not working

* 3 is not free: the shape is an input (sheet 4, generic body its span) [numerical].
* End orientation gives no cap [numerical].
* Reflectable small directions freeze everything; the small space must be handed [numerical,
  published].
* Starts wider than one block freeze [numerical].
