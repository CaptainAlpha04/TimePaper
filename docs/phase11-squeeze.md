# Phase 11: a two-sided squeeze on the number of space directions

Builds on Phase 10 (PR #11, branch `claude/project-thread-b8u2m3`, not yet merged).

The question: Ali's idea is that the small directions collapse (as in string theory, where extra
directions exist but are too small to notice), and 1D or 2D fail because "the tensor of time
needs space to grow around in". Turn that into a growth rule, combine it with Phase 10's poles,
and test whether exactly 3 large space directions come out of the model on their own, with
nothing in the rule that says "3".

Labels: Lean-proven, exact, numerical, estimate, published, assumption.
Code: `analysis/squeeze/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/RippleSqueeze.lean` (core Lean 4.15, no Mathlib, no sorry).

## The rule, in plain words

* **Lower side (Ali's idea).** A ripple of the tensor (a gravitational wave) running along a
  direction shakes the directions across it. It needs at least 2 across-directions that are at
  least as wide as the wave is long. In 1 or 2 space directions the tensor has no ripples at all
  (0 polarisations), in 3 it has 2. So: **a direction keeps growing only if a ripple running
  along it has room to shake.** The rule measures "room" from the grid itself, as the number of
  other directions at least c times the wavelength wide. Nothing in it names a number of
  directions; "2 across" is the number of polarisations general relativity gives, not a choice.
* **Upper side (Phase 10).** Ali's 1D poles wind around the small directions and stop them
  growing until they meet their opposite and cancel (Brandenberger-Vafa).
* **The seed.** Phase 10's start: D small directions, each 3 blocks around (string size), a few
  pole pairs wound in each, births that conserve energy (new blocks born empty).

## Short answer

**Mostly yes, with two conditions.** With both sides on, 3 large directions is the usual
outcome whenever growth is fast compared with how fast the poles unwind, and Phase 10's own
ripple size puts the growth rate right there. At that rate, starting from 8, 9 or 10 small
directions, 425 of 432 universes end with exactly 3 large ones; with poles alone, 7 of 432 do.

* The 3 comes from Ali's side, not from the poles. If I change the rule to demand 1, 3 or 4
  across-directions instead of the real 2, the universe ends with 2, 4 or 5 large directions.
  The poles only freeze the rest while the first 3 run away.
* The rule makes 1D and 2D impossible outright (a universe either reaches 3 or stays small),
  and it gives an upper side that does not need the fragile Brandenberger-Vafa cap.
* **Condition 1:** growth must outpace unwinding. If growth is slow, the poles cancel first and
  every direction opens. Phase 10's ripple size fixes the rate if the pole race runs at the same
  birth rate as the inflation that follows (assumption).
* **Condition 2:** the start must already be small directions a few blocks wide, not Ali's
  literal one-block seed. From one block the poles cancel at once and nothing holds any
  direction back.
* Correction to Phase 10: "a 4th direction opens if universes run longer" was a sampling
  artifact (different random seeds compared). With the same seeds, poles alone give the same
  outcome at 240,000 ticks and to 10^9 blocks as at the old cap.

What this means for the theory: 3D is no longer put in by hand in the same way. It becomes
"the smallest number of directions in which time's tensor can ripple", which is a property of
the tensor, plus a race that the poles lose only after 3 directions have escaped. The price is a
new physical postulate (space grows only where ripples fit), which ordinary general relativity
does not have.

## Results

### 1. Counting (Lean-proven, exact)

| Result | Label |
|---|---|
| Tensor ripple modes in n space directions: (n + 1)(n - 2)/2 = 0, 0, 2, 5, 9, 14, 20 for n = 1..7; positive exactly when n >= 3 | Lean-proven (`modes_pos_iff`) |
| The same number counted across a wave, n_T(n_T + 1)/2 - 1 with n_T = n - 1 (the form the rule uses) | Lean-proven (`tt_eq_modes`) |
| Small directions add no ripple modes: they turn into vectors and scalars (k + k(k+1)/2 of them) | Lean-proven (`kk_split`), checked to n, k = 10 |
| A label-free count on a triangulated grid (Regge, edges minus (d + 1) vertices per vertex): -1.00, 0.00, +3.76, +13.65 for d = 1..4 | numerical; 2D exactly 0 is Lean-proven (`euler_surface`) |
| Window between "ripples need >= 3" and "two k-dimensional poles meet": points none, threads exactly {3}, membranes {3, 4, 5} | Lean-proven (`window_*`) |

The threads-only-{3} line is the static Brandenberger-Vafa argument, which is published. The
simulations below show it is not what actually binds when the universe grows.

### 2. Which rule works (numerical, `02`, `03`)

Same random seeds in every arm, 24 universes per setting, 16 settings (D = 6 and 9, four growth
rates, W = 2 and 6 pole pairs).

| Arm | Mean share at 3 | Settings where 3 is usual | Settings >= 90% |
|---|---|---|---|
| Poles only (Phase 10) | 0.14 | 0 | 0 |
| Ripples only | 0.00 (every direction opens) | 0 | 0 |
| Both, strict "only grow where the whole space ripples" | 0.00 (freezes: nothing can start) | 0 | 0 |
| Both, per direction, extent ruler | 0.72 | 12 | 8 |
| Both, per direction, spectral ruler | 0.68 | 12 | 5 |
| Both, per direction, lattice-ball ruler | 0.14 (ruler never binds) | 0 | 0 |
| Both, soft gate | 0.68 | 12 | 6 |
| Both, leaky gate | 0.34 | 5 | 0 |

Robustness (`03`): at fast growth, D = 7 to 10 starting directions give 3 in 67% to 100% of
universes; poles alone give 0% to 8% there. The wavelength factor c = 0.25 to 1 changes little.
A leak above about 1 in 1,000 breaks it at fast growth. Runs 4 times longer and growth to 10^9
blocks give identical outcomes: no late 4th direction. Starts 4 or 6 blocks wide stall for a
while and then reach 3 (`03b`, 2 million ticks; one D = 9 case still unwound at the end).

### 3. Wild rules (numerical, `04`)

400 random rules from the whole family (D, poles, growth rate, start width, ruler, gate,
wavelength factor, leak), 8 universes each.

| Arm | 0 | 1 | 2 | 3 | 4 | 5 | 6+ | rules where 3 is usual |
|---|---|---|---|---|---|---|---|---|
| Poles only | 0.18 | 0.12 | 0.27 | 0.14 | 0.14 | 0.04 | 0.12 | 4 of 76 |
| Both, hard, extent | 0.21 | 0.00 | 0.00 | 0.42 | 0.21 | 0.10 | 0.07 | 39 of 93 |
| Both, hard, spectral | 0.21 | 0.00 | 0.04 | 0.51 | ... | | | 42 of 87 |
| Both, soft, spectral | 0.14 | 0.01 | 0.05 | 0.48 | ... | | | 38 of 82 |

One number decides the outcome: x = log10(growth rate x start volume / pole pairs). Share at 3
rises from 0 (x < -2, poles win, too many directions) to 0.80 (0 <= x < 1), then falls again at
very large x because universes have not unwound yet when the run stops ("0 large"). With both
sides on, 1 or 2 large directions almost never happen (at most 5%); with poles alone, they are
39% of outcomes.

### 4. The growth rate is not free (numerical + assumption, `06`)

In block units the birth rate per block per tick is H x (block length). Phase 10 needs
H l = 0.003 to 0.012 to match the measured ripple size. At those rates, share of universes at 3:

| D | poles only | both sides |
|---|---|---|
| 5 | 0.04 to 0.29 | 0.08 to 0.71 |
| 6 | 0.17 to 0.46 | 0.42 to 0.96 |
| 7 | 0.00 to 0.25 | 0.67 to 0.96 |
| 8 | 0.00 to 0.08 | 0.92 to 1.00 |
| 9 | 0.00 | 0.96 to 1.00 |
| 10 | 0.00 to 0.04 | 0.96 to 1.00 |

Assumption: the pole race runs at the same birth rate as the inflation that follows. Estimate:
H l itself (from Phase 10).

### 5. Which side sets the number (numerical, `07`)

Control: make the gate demand n_T across-directions with made-up n_T. D = 9 and 10, three
growth rates, 24 universes each.

| Demanded across-directions | Usual final number of large directions |
|---|---|
| 1 (made up) | 2 |
| 2 (the real tensor count) | 3 (24 of 24 in every case) |
| 3 (made up) | 4 |
| 4 (made up) | 5 |

So the final number is "smallest number in which the tensor ripples", set by Ali's side. The
poles only keep the remaining directions small while the first ones escape. This is also the
honest weak point: the mechanism picks the minimum allowed number, so the answer is only as good
as the claim that ripple room controls growth.

### 6. The seed and the tilt (numerical, exact, estimate, `05`)

* **Ali's one-block seed fails** (numerical): with every direction 1 block around, wound poles
  meet their opposites at once and every direction opens.
* **Poles made at births** (breaks empty birth, model choice): often gives 3 from a small start,
  but depends on how often poles are made. Not adopted.
* **Net winding in the seed** (exact): works, but the count of large directions is then set by
  the seed, which is putting 3 in by hand again.
* **Tilt** (exact, from Phase 10): unchanged, n_t = (2/p)(n_s - 1) = -0.023 (p = 3, births
  in space) or -0.018 (p = 4, births in spacetime). Before, p = 4 could also mean "4 large space
  directions"; with exactly 3 that reading is gone, and the choice is only space vs spacetime.
  Small directions get no births (still wound), so they do not change p.
* **Scales** (estimate): at the end of the race the Hubble length is about 87 to 336 blocks,
  the small directions 2 to 6 blocks (ratio 14 to 168), so the small directions are invisible
  to ripples, as Ali guessed. With the small directions counted (ADD relation), Phase 10's
  required block size of 800 to 3,000 Planck lengths becomes about 2 to 13 fundamental Planck
  lengths, depending on the number of small directions (k = 3 to 7). This is a possible way to
  relax Phase 10's "blocks must be large" price, not a result.

## Red team

* **New physics.** General relativity happily expands a 2+1 universe without ripples. "Space
  grows only where the tensor can ripple" is a postulate of this model, not a consequence of
  anything already known. It needs a reason: for example, that births are driven by the
  tensor's own fluctuations (Phase 10 already says births seed ripples), so where there are no
  ripple modes there is nothing to drive births. That is a direction, not a derivation.
* **Ruler dependence.** The rule needs a ruler that compares a direction's width with the
  wavelength. Two such rulers work; a lattice ball count does not bind at all.
* **Hard gate.** A leak above about 1 in 1,000 breaks it at fast growth.
* **Seed.** Needs string-size small directions at the start (2 blocks: too many open; 3 to 6:
  works, larger ones slowly). Ali's literal one-block seed fails.
* **Rate.** Slow growth still opens too many directions; the result leans on Phase 10's rate.
* **Toy model.** Directions are rings with integer sizes; poles random-walk; no real tensor
  dynamics are simulated. The gate uses the mode count, not a computed wave.

## Published vs new

Published: Brandenberger-Vafa (1989) and string gas cosmology (winding strings let at most 3
directions grow); brane gas versions (Alexander, Brandenberger, Easson 2000; Durrer, Kunz,
Sakellariadou 2005, hep-th/0501163; Karch and Randall 2005, "Relaxing to three dimensions",
hep-th/0506053); dynamical decompactification (arXiv:0908.0955); the anthropic and stability
arguments for 3D (Ehrenfest, Tegmark, already in Phase 8); the graviton polarisation count
(textbook); spectral dimension in CDT and causal sets.

Possibly new: using the graviton count as a growth rule ("a direction grows only if a ripple
along it has room"), and the finding that in the race it is this side, not the winding cap, that
sets the number. In a short search I found no paper doing this. That is not proof it is new;
a proper literature check is needed before claiming it.

## Correction to Phase 10

Phase 10 said that with poles alone "a 4th direction opens in most universes if they run
longer". That compared different random seeds. With the same seeds, 23 of 24 universes give the
same outcome at the old cap, at 240,000 ticks and when growing to 10^9 blocks (`03b` H and an
extra check). Poles alone still fail to pick 3; they just do not drift later.
