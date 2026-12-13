# Referee review of the whole theory (Dec 13, 2026)

This is a hostile review of everything that survived Phases 2 to 15, done the way a journal referee
would do it. It covers main at 70960b9 plus PR #16 (Phase 15, still open). Nothing new was built.
The one new computation is a sensitivity check on the Phase 15 toy (`analysis/referee/`).

## The big picture

The theory has three layers, and they stand up very differently.

1. **The no-go results stand.** Every route to reversing content (seams, flips, egg rewind,
   teleport, past time travel, extraction from a Compton box) is broken, and those results lean on
   standard physics (Loschmidt, no-cloning, which-path, Zeno). They are solid, mostly known, and
   honestly labeled. This is the strongest part of the work.

2. **The constructive picture is a reasonable sketch, but most of it is known physics rebuilt in
   Ali's words.** Growing grid with a reversible update (Toffoli-Margolus), arrow from a
   low-entropy start (Boltzmann, Frautschi, Layzer), gravity from clock slowing plus a full tensor
   per block (Jacobson, then Weinberg and Deser for the tensor part), Lorentz symmetry from random
   sprinkling (causal sets, Bombelli-Henson-Sorkin), 3D from orbits and atoms (Ehrenfest, Tegmark),
   a cap on dimensions from wound strings (Brandenberger-Vafa), and graininess seeding ripples
   (Amadei-Perez). That is not a criticism of the idea; it means the model agrees with known
   physics. It does mean none of it can be presented as a new result.

3. **The "why exactly 3 dimensions" chain and the "[Lean]" labels do not survive.** The Lean files
   are correct, but what they prove is arithmetic and counting on top of a physical assumption that
   is written into the setup. The 3D result in Phase 15 is the number written into the toy's gate:
   change the gate's cap to 4 and the toy gives 4 large dimensions, 16 out of 16 times (check R1
   below). Several phases also contradict each other (energy of new blocks, block size, which kind
   of pole, which kind of grid).

**What this means for the theory.** Ali's core picture (time as a growing count per block, past
logged, future open, rewind only as a forward operation, gravity as clocks slowing) is consistent
with known physics and is a fair way to tell it. It is not yet a theory that predicts anything
others do not. The one candidate prediction, the tensor tilt, survives current data but is not new
in form, is steeper (not flatter) than standard inflation, and cannot be measured by LiteBIRD. To
share this as a paper it should be framed as a pedagogical reconstruction with an honest list of
open problems, not as a derivation of 3D or a new prediction.

## How the checks were done

| Check | Result |
|---|---|
| Compile all 13 core Lean files on Lean 4.15 (core only) | Pass. No `sorry`, only the standard axioms (propext, Quot.sound, Classical.choice). |
| 9 files that need Mathlib (Phases 2 to 4 no-gos) | Not compiled here (Mathlib not built in this environment). Read, not checked by machine. |
| Rerun `analysis/flip/03_growth.py` (Phase 15) | Output identical to the committed file. Reproducible. |
| R1: change the Phase 15 handedness cap from 3 to K = 2..6 | Final large dimensions = K for every K of 3 or more, 16/16 each. K = 2 jams on the floor. See `analysis/referee/01_gate_sensitivity_output.txt`. Needs PR #16's `analysis/flip/` to run. |
| Literature and data (2025 CMB results, LiteBIRD and BBO reach, prior work) | Listed in the references below. |

## What the Lean files actually prove

Reading each theorem against its label:

| File | Label it was given | What the theorem says |
|---|---|---|
| GrowingGrid `swap_rewind` | rewind is exact | Correct. A second-order reversible rule run forward after swapping now and previous returns to the swapped start. Needs the outside swap (a velocity reversal). Known (Toffoli-Margolus, Loschmidt). |
| GravityGrid `wave_rule_moves_at_c` | light-speed gravity | The 1D discrete wave equation moves signals one block per step. True of any 1D wave rule; it is not a statement about gravity. |
| GravityGrid `gauss_telescope` | inverse square / Gauss | A 1D telescoping sum. |
| NoLawArrow | law cannot pick an arrow | Correct and standard (Loschmidt). |
| BirthRule `conserving_birth_empty` | empty birth follows from energy conservation | With natural-number energies, if the total does not change when you append x, then x = 0. True by its own premise; the physics is in the premise. |
| BirthRule `tilt_relation` | n_t = (2/p)(n_s - 1) | Algebra on the two assumed hypotheses n_s - 1 = -p eps and n_t = -2 eps. |
| LowEntropyStart `seed_fine_entropy_zero` | one-block start has zero entropy | The length of a one-element list is 1. Does not touch entropy. |
| LowEntropyStart `growth_has_no_inverse` | growth cannot be undone | Appending 0 is not onto all lists. The same file proves deleting the last entry undoes growth on its image, so growth is invertible where it matters. |
| Dimensions | only 3D works | Arithmetic on published formulas (the header says so). Reproduces Ehrenfest and Tegmark. |
| RippleSqueeze, GrowthLaw, ExactCancel | ripples need 3 or more dims | Counting of transverse-traceless modes and finite subset checks. Correct counting, given the assumed rule that births may only make tensor ripples. |
| Ceiling `threads_cap` | thread poles cap at 3 | `d + 1 <= 4` if and only if `d <= 3`. The 4 is the Brandenberger-Vafa input. |
| PoleFlip `gateOK`, `exactly_three` | twist caps at 3 | `gateOK` is defined as `wide <= 3`. `exactly_three` says 0 < modes and modes <= 2 forces m = 3. |

Honest label for almost all of these: **exact counting given an assumed physical rule** (or
**published** where the rule is someone else's result). "[Lean]" should mean "the physical claim is
machine-checked", and none of the constructive physics claims meet that.

## Grade of each claim

Grades: holds / holds with caveat / overstated / broken.

### Phases 2 to 5 (no-gos and the arrow)

| Claim | Grade | Honest label and note |
|---|---|---|
| Seam needed at any flip edge; smooth flips broken; content reversal impossible in every tested route | Holds | Lean (Mathlib files, not recompiled here) + standard physics. |
| Compton box: one reversal allowed, sealed box undoes it, extraction leaves a copy | Holds with caveat | Lean + numerical. Known physics (no-cloning, which-path, quantum eraser). |
| Zeno effect survives (prevents, does not rewind) | Holds | Known. |
| Arrow = direction of entropy production; no law picks an arrow | Holds | Exact / Lean. Known (Loschmidt, Boltzmann). |
| Arrows align from one low-entropy start | Holds with caveat | Known (Boltzmann's past hypothesis). Does not address gravitational entropy (Penrose). |

### Phases 6 to 9 (grid, gravity, dimensions)

| Claim | Grade | Honest label and note |
|---|---|---|
| New block starts at neighbours' count | Holds | Lean, but it is a definition plus continuity. |
| Forward-step rewind exact | Holds with caveat | Lean. Needs an outside swap; known (Toffoli-Margolus). Chaos kills it in about 100 steps (numerical). |
| Random sprinkling keeps Lorentz symmetry | Overstated | Published (causal sets). But Phase 7's gravity runs on static spatial random blocks with a local rule, which is not a Lorentz-invariant sprinkling. Phase 9b itself notes a Lorentz-invariant sprinkling needs a non-local update. Not shown for this model. |
| Model reproduces GR (inverse square, redshift, light bending, Shapiro, perihelion) | Overstated | The numerics are a scalar clock field with the exponential metric chosen so gamma = beta = 1. The tensor part is published (Weinberg, Deser, Lovelock), not simulated. Phase 6 says a fixed grid gives no time dilation and the grid would have to rewire around matter, which nobody has derived. Label: published + fitted numerical. |
| Light-speed gravity | Overstated | Lean proves the 1D wave rule moves at one block per step. Label: exact for a 1D wave rule. |
| Only 3D passes orbits, atoms, sharp waves, tensor gravity | Holds with caveat | Published (Ehrenfest 1917, Tegmark 1997). Nothing model-specific. |
| Gravity rules out 4D and higher large dims | Holds with caveat | Same published reasons. |
| Wound threads cap at about 3 dims | Holds with caveat | Published (Brandenberger-Vafa 1989), with known caveats in the literature (string gas dynamics, stabilization). |
| One-block start has about zero entropy | Overstated | The Lean statement is vacuous. Coarse-grained it is a fair estimate. Label: estimate. |
| Growth is irreversible, which beats the Phase 5 no-go | Broken as stated | Lean shows only that appending is not onto. Growth is invertible on its image (same file). The arrow here comes from the low-entropy start, as in Phase 5, not from growth being one-way. |

### Phases 10 to 13 (births, prediction, why at least 3)

| Claim | Grade | Honest label and note |
|---|---|---|
| Empty birth follows from energy conservation | Broken (as physics) | Premise in, conclusion out. Worse, it conflicts with the rest: in an expanding universe with roughly constant vacuum energy (needed for inflation by births), new volume carries energy, and in GR the total energy of an expanding universe is not conserved. Phase 15 then gives each birth a ripple quantum whose energy "comes from the birth". Three phases, three answers. |
| Random births seed ripples | Holds with caveat | Published idea (Amadei-Perez 2021). Poisson noise read as curvature is a modelling choice. |
| Tensor tilt n_t = (2/p)(n_s - 1) | Holds with caveat | Algebra on assumptions. Not found in a short literature search, but the same structure holds for any model with scalar power growing as H^p and standard tensors. Label: exact given assumptions; novelty not established. |
| Tilt is 10 to 20 times flatter than inflation | Broken (sign error in the summary) | It is steeper (more negative) than inflation's -r/8, which is about -0.001 to -0.004 for allowed r. The phase doc itself has it right. |
| Tilt value about -0.02 | Holds with caveat | With 2025 CMB data (n_s = 0.973 +/- 0.003, ACT DR6 + Planck + DESI) it moves to about -0.018 (p = 3) and -0.014 (p = 4). |
| Testable by LiteBIRD and BBO or DECIGO | Overstated | LiteBIRD measures r, not n_t; even an ideal CMB experiment has sigma(n_t) of about 0.03 from sample variance alone. BBO's one-year reach is about 1e-17 in Omega_GW; the model predicts about 2e-17 at r = 0.01 before its extra suppression, so it sits at or below the edge. The difference from inflation at 0.1 Hz is a factor of about 2, which reheating history can also produce. Label: estimate; needs ultimate DECIGO and r above about 0.01. |
| Blocks must be 800 to 3000 Planck lengths | Holds with caveat | Estimate, from r. Conflicts with Phase 15 (6,000 to 23,000) and the dark-energy fit (10 to 30). |
| Dark energy from a tuned leak | Holds with caveat | Fitted, not predicted (as the doc says). Published idea (Josset-Perez-Sudarsky). |
| Tensor-ripple bound + pole cap gives 3 big dims 425/432 | Overstated | Numerical with assumptions, and only with tensioned wound poles and a start several blocks wide. Phase 15 needs a free thread and a one-block start. The two cannot both hold, so 425/432 is not support for the current picture. |
| Births must cancel exactly sub-Hubble, so they only make tensor ripples, so at least 3 dims | Holds with caveat | The counting is right (Lean). The physics input, exact cancellation and correlated births, is assumed, and conflicts with Phase 10's plain Poisson births. The docs note this tension. Lower side of 3D: derived given the assumption, not from first principles. |
| Full tensor per block is needed | Holds | Exact. Matches GR (gravity has two tensor polarizations). |

### Phases 14 and 15 (the ceiling)

| Claim | Grade | Honest label and note |
|---|---|---|
| Nothing in the model itself caps a 4th dim | Holds | Lean / exact / numerical. An honest negative result. |
| Symmetric rules open all dims or none | Holds | Lean (counting). |
| Pole-free "a birth feeds at most k shapes" gives 3D | Overstated | Works only for k = 2 to 4, chosen by hand. |
| Twist (chirality) pole caps at 3 from symmetry | Overstated | The symmetry statement (handedness is a distinct thing only for 3 big dims around a thread) is a sound idea. But the toy's gate hard-codes the cap: with the cap set to 4 the toy gives 4D every time (R1). "48/48" checks that the floor and the cap do not jam, not that 3 comes out. The twist reading was picked after the end-orientation reading failed. Label: assumption (twist) + exact counting. |
| Two-state flip feeds 2 GW polarizations | Holds with caveat | Counting (2 = D(D-3)/2 at D = 3). Matching two numbers is suggestive, not a derivation. |
| Costs: pole cannot be the arrow of time; thread must stretch freely; blocks 6,000 to 23,000 Planck lengths | Holds | These are honest costs. The first gives up part of Ali's original picture. |

## Internal contradictions a referee will find first

1. **Energy of a new block.** Phase 10: zero (from conservation). Inflation by births: must carry
   vacuum energy. Phase 15: emits a ripple quantum paid by the birth. Pick one.
2. **What births look like.** Phase 10: independent Poisson noise (this is what gives the tilt).
   Phases 12 and 13: exactly cancelling, correlated sub-Hubble (this is what gives the 3D floor).
   The prediction and the 3D floor rest on opposite assumptions.
3. **Which pole.** Phase 11: wound, tensioned threads, several-block start. Phase 15: free
   thread, one-block start. Phase 15's own doc says both cannot be true of one thread.
4. **Block size.** 10 to 30 (dark energy), 800 to 3000 (Phase 10), 6,000 to 23,000 (Phase 15)
   Planck lengths.
5. **Which grid.** Phase 6: regular grid breaks Lorentz, use random sprinkling. Phase 7: static
   random spatial blocks with a local rule. Phase 9b: Lorentz-invariant sprinkling needs non-local
   updates. Gravity has not been shown on a grid that keeps Lorentz symmetry.
6. **Ali's single-block start** works in Phase 15 and fails in Phase 11 (0/16), for the same
   reason as item 3.

## Rules chosen with the answer in view

A referee will list these as the main methodological problem:

- "Births feed every allowed ripple shape" (Phase 12) and its variants, set up so that fewer than
  3 directions fail.
- k = 2 to 4 in the pole-free rule (Phase 14).
- The twist reading of the pole (Phase 15), chosen because end-orientation gave no cap or 2.
- Gates written as "at most 3" in code and in `PoleFlip.gateOK`.

Each is defensible as a hypothesis. Presented together as a derivation of 3D, they are circular.

## What must be fixed before sharing

1. Relabel every "[Lean]" on a physics claim as "exact counting given [named assumption]" or
   "published", and drop "[Lean]" from `seed_fine_entropy_zero` and `growth_has_no_inverse`.
2. Fix the tilt description: steeper than inflation, not flatter; update to n_t about -0.014 to
   -0.018 with 2025 n_s; say LiteBIRD cannot measure it and BBO is at or below the edge.
3. Resolve the energy-of-a-new-block contradiction (zero, vacuum energy, or ripple quantum).
4. Resolve Poisson births vs exactly cancelling births, since the prediction and the 3D floor
   currently need opposite ones.
5. Choose one pole picture and drop results that need the other (425/432 or the Phase 15 toy).
6. Choose one block size, or show the three can agree.
7. Say plainly that 3D is an input in Phase 15 (the gate), and that the honest result is
   "a chiral two-state pole is consistent with 3D and with 2 GW polarizations".
8. Credit prior work in the main text: Toffoli-Margolus, Loschmidt, Boltzmann/Frautschi/Layzer,
   Jacobson, Weinberg/Deser, Bombelli-Henson-Sorkin, Ehrenfest/Tegmark, Brandenberger-Vafa,
   Amadei-Perez, Josset-Perez-Sudarsky, string gas tensor tilt.
9. Compile the 9 Mathlib files once Mathlib can be built, before citing them as checked.
10. Show gravity (even scalar) on a grid that keeps Lorentz symmetry, or say it is open.

## References used

- ACT DR6 + Planck + DESI, n_s = 0.974 +/- 0.003: arXiv:2503.14452.
- "Inflation at the end of 2025": n_s = 0.9728 +/- 0.0029, r < 0.034: arXiv:2512.10613.
- CMB limit on measuring n_t, sigma about 0.03 even for an ideal experiment: arXiv:1408.3129.
- Reheating suppresses the GW spectrum above about 0.26 Hz (T_R / 1e7 GeV): arXiv:1110.4169.
- String gas cosmology tensor tilt: hep-th/0604126, arXiv:1403.4927.
- BBO / DECIGO sensitivity overview: arXiv:0912.3683.
- Amadei and Perez, discreteness seeding fluctuations: arXiv:2104.08881.
