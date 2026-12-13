# Phase 17 pre-registration (written and committed before the main runs)

Question: does Ali's twisted pole line up with the directions that grow on its own, so that
Phase 16's cap at 3 survives with the pole free to point anywhere?

## Model (fixed before running)

* Pole: Phase 16's screw (thread plus twist), a rigid body with an orientation frame Q (D x 3) that
  can point in any direction, not only along coordinate axes.
* Gate: Phase 16's question (can an allowed symmetry turn the pole into its mirror?), answered in
  closed form for any orientation (`atools.mismatch`), from the set of directions that are wide
  after the birth. Branch A (rigid small directions) unless stated. Checked against Phase 16's orbit
  search in `01_gate_check.py` before any growth run (192 of 192 verdicts agree).
* Tolerance eps: two states count as the same when the relative mismatch is below eps. Physical
  meaning: one block divided by the pole's size in blocks. Swept: 1e-3, 1e-2, 1e-1 (poles of
  about 1,000, 100 and 10 blocks). Not fitted.
* Growth: the Phase 10-16 toy with no wound poles (as in the second review's test 2), births at
  rate h L_i in each direction below 200 blocks, run to time 20,000. "Large" = more than 30 blocks.
* No number of directions appears in any gate or rule.

## Rules for how the pole moves

1. fixed: never moves. Two starts: on 3 random coordinate axes (the second review's case) and at a
   random orientation.
2. turns: unbiased random turns, rotational diffusion rate 1e-4, 1e-3, 1e-2, 1e-1 per unit time.
3. stretch: carried by the medium. A birth along direction i stretches the pole's material along i
   by ((L_i + 1) / L_i)^k and the rigid pole takes the stretched material's orientation. k = 1 is
   plain passive transport and decides the verdict; k = 0.01, 0.1, 10 test sensitivity.
4. tension: turns toward the shortest directions at rate 1e-4, 1e-3, 1e-2, 1e-1.
5. Alternate branch (a new assumption, not part of the verdict): births follow the pole (rate in
   direction i weighted by how much the pole lies along i) and the pole is carried by the medium.
   Run with the gate on and with the gate off.

## Grid

D = 5, 9, 12. h = 0.003, 0.008, 0.02 (16 universes each, 48 per line). Rulers for "wide": 1 and 10
blocks. Starts: one block in every direction (Ali's) and 2 to 6 blocks at random. Every line uses
the same seeds across rules.

Extra checks: branch B (reflectable small circles) for rules 1 and 3; a generic handed body
instead of the screw for rule 3.

## Pass criterion (fixed before running)

Rule 3 with k = 1 passes only if exactly 3 large directions appear in at least 90% of universes in
every line of: D = 5, 9, 12, rulers 1 and 10, eps = 1e-3, 1e-2, 1e-1, one-block start; and wide
starts with ruler 10 (wide starts with ruler 1 are excluded, since the second review showed they
freeze for a ruler reason). In addition no single growth rate h inside a line may fall below 80%.

If it passes: the alignment assumption follows from expansion. If it fails: the twisted-pole route
to 3D through passive stretching is out, and the write-up says so plainly.
