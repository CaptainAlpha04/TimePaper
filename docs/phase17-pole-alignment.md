# Phase 17: does the pole line up with the growing directions on its own?

Builds on Phase 16 (PR #18, merged) and the second hostile review (PR #19, open). Ali's request
(Dec 13): "merge it and then get a review again and then test." This is the test the second
review proposed.

Labels: Lean-proven, exact, numerical, estimate, published, assumption. No Lean this phase.
"Exact" here means linear algebra that is checked numerically in the scripts.
Code: `analysis/align/` (each script runs alone; output saved next to it).
Pre-registration: `analysis/align/PREREGISTRATION.md`, committed before the main runs.

## Short answer

**No. Passive stretching by expanding space does not line the pole up. The pre-registered test
failed in all 27 lines: exactly 3 large directions appeared in 0 to 65% of universes (median
about 4%), never near the 90% bar. So the twisted-pole route to 3D, as built in Phase 16, is out
unless something new is added.**

What this means for the whole theory: Phase 16 got a cap at 3 from a twisted 1D pole, but the
second review found that this only worked because the pole was secretly placed along the
directions that grew. With the pole free to point anywhere, a fixed pole gives D minus 1 large
directions (4 of 5, 8 of 9, 11 of 12), random turning gives the same, being pulled toward short
directions gives the same, and being carried by the stretching medium gives a jammed mixture.
The floor of 3 from Phase 13 still stands. What is gone is the explanation of the upper side:
nothing we know of makes the twisted pole sit along the big directions.

One alternate branch does give 3, with a new assumption: **if new blocks are born preferentially
along the pole** (births follow the pole) while the medium carries the pole, then space grows
lopsided, the pole and the growth feed each other, and the number of large directions equals the
pole's span: 1 for a bare thread, 2 for a flat spiral, 3 for a screw, 4 for a twisted sheet. This
needs no chirality gate, no alignment assumption and no rigid small directions. But it is a new
rule, the number still comes from the shape, it needs one coherent pole for the whole universe,
and it is reliable only from Ali's one-block start (wider starts give 3 in only 23 to 71%).

## Why stretching fails (the key reason)

The toy's growth is a Yule process (Yule 1925; Kendall 1966): each direction grows at a rate
proportional to its own length. In such a process every direction grows by the same factor
e^(ht) on average, and the ratios between directions settle to random constants early on. So
passive stretching turns the pole by an amount fixed by early luck and then stops turning it. The
pole ends up tilted out of the big directions by about 0.6 (median, D = 9), and that tilt does not
shrink with time (`04_why_stretching_output.txt`). This is chicken and egg: the gate needs the pole
aligned before it can pick 3 directions, and stretching needs 3 directions to already be much
bigger than the rest before it can align the pole.

Only a pole that turns about 10 times faster than its material (k = 10) lines up well enough to
give 3, and even then wide starts jam. Nothing physical sets k = 10.

## Exact facts used

* **E1 (exact).** For a pole tilted so that both its thread axis and its twist axis have parts along
  small directions, no rotation of the wide directions alone turns it into its mirror image. So the
  gate blocks births only on exact or near-exact alignment, within the tolerance eps.
* **E2 (exact).** Stretching along coordinate directions keeps those axes fixed and turns any
  other line toward the biggest direction, with leftover tilt proportional to
  (small length / wide length)^k. The tilt never reaches zero in finite time. A pole lying exactly
  on coordinate axes never turns.
* **E3 (exact).** Once 4 or more directions are wide, the mirror image is always reachable by a
  rotation (the reason a left hand can be turned into a right hand in 4 dimensions; Mobius 1827).
  So for an unaligned pole the last direction is always blocked and the cap is D minus 1.
* **Gate check (numerical, exact for aligned cases).** The closed-form gate matches Phase 16's orbit
  search in 192 of 192 aligned cases, reproduces the second review's gate table, and matches the
  search to 1e-6 for nearly aligned tilts (`01_gate_check_output.txt`).

## Results (numerical, 48 toy universes per line)

Share of universes ending with exactly 3 large directions (more than 30 blocks). One-block start.

| How the pole moves | D = 5 | D = 9 | D = 12 | Usual outcome |
|---|---|---|---|---|
| Fixed, along 3 axes (second review) | 100% | 38 to 42% | 23% | 7 of 9, 10 of 12 |
| Fixed, random direction | 0 to 10% | 0% | 0% | D minus 1 |
| Random turns, 4 rates | 0% | 0% | 0% | D minus 1 |
| Pulled to short directions, 4 rates | 0 to 6% | 0% | 0% | D minus 1 |
| Stretched by expansion, k = 1 (verdict) | 2 to 65% | 0 to 33% | 0 to 17% | jammed mixture |
| Stretched, k = 10 (unphysical) | 77 to 100% | 40 to 98% | 15 to 100% | 3, but wide starts jam |
| Births follow the pole, gate off | 98% | 100% | 92% | 3 (pole span) |

Wide starts (2 to 6 blocks, ruler 10): births follow the pole gives 3 in 71% (D = 5), 46% (D = 9),
38% (D = 12), 23% (D = 20). Full tables: `02_growth_output.txt`, `03_branches_output.txt`.

## Breaking the result (referee style)

1. **Was the gate wrong?** Checked against Phase 16's search (192 of 192) before any growth run.
2. **Was the tolerance tuned?** eps swept over 3 decades (poles of 10, 100 and 1,000 blocks). Fails
   at every value.
3. **Was the turning rate tuned?** Random turns and tension swept over 4 decades, stretching over
   k = 0.01 to 10. Only k = 10 gets close, and it fails on wide starts.
4. **Is it the screw shape?** A generic handed body behaves the same or worse (D minus 1 when fixed,
   jammed when stretched).
5. **Is it branch A (rigid small directions)?** Branch B (small circles can be mirrored) gives the
   same numbers with a tilted pole. Phase 16's branch B freeze needed exact axis alignment.
6. **Does births-follow-the-pole really pick 3?** Only through the shape: a thread gives 1, a flat
   spiral 2, a twisted sheet 4. A pole that never turns gives nearly all D directions (98% get 5 of
   5). Several independent poles weaken it: 2 poles give 3 in 58 to 77%, 16 poles in 2 to 44%. So
   it needs one coherent pole orientation for the whole universe, which is itself an assumption.
7. **Slower growth.** h = 0.001 and 0.0005 give the same picture for births-follow-the-pole
   (96 to 100% at 3).

## Working / not working

Working:
* The floor of 3 (Phase 13) is untouched.
* A clean closed-form gate for a pole pointing anywhere, checked against Phase 16.
* A clear reason stretching fails (Yule ratios freeze), so the negative result is understood, not
  just observed.
* Births following the pole gives the pole's span (3 for a screw) from a one-block start with no
  gate and no alignment assumption.

Not working:
* Passive stretching does not align the pole: pre-registered test failed in all 27 lines.
* Fixed, randomly turning or tension-driven poles give D minus 1, so no cap.
* The twisted-pole gate route to 3D from Phase 16 is out as built.
* Births following the pole is a new assumption, needs one coherent pole, still takes 3 from the
  shape, and is unreliable from wider starts.

## Credits

Mobius (1827) for mirror images becoming rotations in one more dimension. Yule (1925) and Kendall
(1966) for the growth process and its frozen ratios. Witten (1981) for the old problem that chiral
matter is hard to get from extra dimensions. Brandenberger and Vafa (1989) for the "strings meet
in at most 3 directions" idea that Phase 16 echoed. The second referee review for the test design.
