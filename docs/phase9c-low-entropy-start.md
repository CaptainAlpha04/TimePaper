# Phase 9c: why did the universe start orderly?

The question: the arrow of time is the direction in which entropy is produced (Phase 5), and
every arrow points away from one low-entropy start. Standard physics assumes that start (the
Past Hypothesis). Does Ali's model, a grid that grows from one block at count 0 and only
counts up, explain it, or does it assume it under another name?

Labels: Lean-proven, exact, numerical, estimate, published, model choice.
Code: `analysis/lowentropy/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/LowEntropyStart.lean` (core Lean 4.15, no Mathlib, no sorry).

## Short answer

* **Partly explained.** A universe that starts as one block has almost no states available,
  so its entropy starts near zero no matter what state it is in. If the grid keeps growing
  inside (like cosmic expansion), the maximum possible entropy grows faster than the actual
  entropy, the gap widens, and every region keeps an arrow. This is the Frautschi-Layzer
  argument (1975, 1982), and Ali's model realises it cleanly.
* **The smooth start comes out too, from symmetry.** If the blocks are scattered at random
  (the version Phase 6 picked for relativity), the future of a single seed looks the same
  from every block: no centre, no preferred frame. A uniform universe has no tidal curvature
  (Weyl = 0), which is exactly Penrose's smooth, low-gravitational-entropy start.
* **But the Past Hypothesis is moved, not removed.** The arrow survives only if every new
  block is born empty. If new blocks are born with random content, the arrow dies. "Start
  at zero" is really "every new piece of space starts in its one empty state". That is a
  law-like rule applied at all times instead of a one-time special moment, which is a real
  improvement in form, but it is still an assumption.

## The model, as tested

| Piece | Rule | Label |
|---|---|---|
| Start | One block (the seed); all content blank except the first +1 | model choice (Ali) |
| Content | Phase 6 reversible rule next = F(now) - prev, chaotic F, values mod 256 | model choice |
| Growth | Edge only (light speed), or new rows/columns born everywhere inside at rate h (Hubble-like), or none | model choice (forks tested) |
| Birth state | New blocks blank (forks: uniform value, copy of neighbour, random) | model choice (forks tested) |
| Entropy | Coarse: 8-bin histogram per 16x16 patch, small-sample corrected. Max = blocks x ln 8. Fine-grained: log of the number of possible microstates | definition |

## 1. Is the start low because the state space is small? (`01`, `02`)

| Test | Result | Label |
|---|---|---|
| Fine-grained entropy from a known seed | Exactly 0 forever, under any one-to-one content rule and any one-to-one growth. The arrow exists only in coarse-grained entropy | Lean (`seed_fine_entropy_zero`, `possible_count_constant`) |
| Maximum entropy as blocks are added | Grows strictly with every block, so the gap between possible (1 state) and maximum grows | Lean (`max_states_grow`, `gap_grows`) |
| Fixed box, seed at centre | Entropy climbs from 0 to the maximum (S/S_max 0.09, 0.68, 0.999 at t = 50, 150, 300); then the arrow is over | numerical |
| Edge growth only | S/S_max 0.989 to 0.998: the gap is a thin skin of fresh blocks at the edge (about 0.5 nats per edge block). The interior reaches its maximum and its arrow dies | numerical |
| Growth inside space at rate h | Missing fraction stays fixed while the universe grows (0.002 to 0.007 for h = 0.002 to 0.02), so the absolute gap grows with the universe and every region keeps producing entropy | numerical |
| Strength of the arrow | Production per block per step = (newborn blocks per step) x (deficit of one newborn block): predicted 0.0007, 0.0018, 0.0037, 0.0073; measured 0.0007, 0.0017, 0.0032, 0.0099 | numerical + estimate |
| Fast growth (h = 0.04) | The seed's activity cannot keep up; whole regions are born and stay blank (26% missing): a cosmic horizon | numerical |

So the arrow lives where new space is being made. Our universe expands everywhere, so this
fits; a universe that only grew at its edge would be dead inside.

**Real-universe numbers** (`02`, estimates from published inputs):

| Way of counting the maximum | At the Planck temperature | Today | What it says |
|---|---|---|---|
| Holographic (area of the Hubble horizon; Frautschi 1982, Bousso 1999) | ratio actual/max ~0.7 (full) | ~1e-34 (radiation only; ~1e-18 counting black holes) | The room grew; the contents did not keep up. Ali's picture |
| Volume law (one nat per Planck volume, fixed patch) | ~1.7 (full) | ~1e-95 | Same message, but overshoots the holographic bound by 1e61 (Phase 6) |
| Penrose (black hole of the patch's fixed mass) | ~1e-33 | ~1e-33 for radiation | The start was already special by 1e-33; growth changes nothing |

Which count is right is exactly the old dispute between Frautschi and Penrose. In Ali's
model it comes down to whether black-hole entropy is limited by the blocks that exist
(Frautschi) or only by mass (Penrose). Phase 7 left horizon entropy unsettled, so this stays
open.

**Correction to Phase 6 (e).** Phase 6 said growth keeps the arrow alive forever. With the
measured cosmological constant, any one observer's horizon stops growing (de Sitter radius
1.65e26 m, entropy 3.3e122), so the room stops growing and the arrow runs down over the
black-hole evaporation time. [estimate + published: Gibbons-Hawking 1977; Dyson, Kleban,
Susskind 2002]

## 2. Gravity's entropy: does the tensor field start smooth? (`03`, `04`)

| Test | Result | Label |
|---|---|---|
| Is smooth the low-entropy state for gravity? 4000 self-gravitating sheets started nearly uniform | They collapse and stay clumped (clumpiness 0.38 to ~2.7); phase-space entropy dips in the first infall, then rises from 4.46 to 5.40. Without gravity the same start stays at maximum | numerical + published (Lynden-Bell 1967, Padmanabhan 1990, Penrose 1979) |
| Random blocks grown from one seed (1+1 and 2+1, 8 universes each): does each block's count depend on how fast it flies from the seed? | No. Count / proper time is flat in rapidity: slope +0.021 +- 0.012 (1+1), -0.004 +- 0.022 (2+1). Equal-count surfaces are hyperboloids; every block sees the same universe | numerical |
| Why | A single point has every boost about it as a symmetry; a Lorentz-invariant law cannot break it. The seed's future is Milne's universe, the same geometry as the inside of a nucleated bubble | exact + published (Milne 1935; Coleman-De Luccia 1980; Gott 1982) |
| Same on a regular grid | Count / proper time = e^(-rapidity) along an axis, and depends on direction; diagonal fast blocks are never reached. The seed is a centre and there is a preferred frame | exact |
| Tidal curvature of a uniform open universe | All 256 Weyl components vanish for any expansion history | exact (sympy) + published |
| How lumpy is the random-block start? | ~1/sqrt(N) ~ 3e-112 over a recombination horizon, against 1e-5 in the CMB. Too smooth: the observed ripples need another source (such as inflation) | estimate |
| Flatness | A point seed makes space exactly open at the start (Omega_k = 1). Planck 2018 needs abs(Omega_k) < ~0.002, so ~64 e-folds of inflation after the seed (reheating ~1e15 GeV), the same as standard inflation | estimate + published (Gott 1982; Bucher, Goldhaber, Turok 1995) |

Answer: the Phase 7 tensor field starts smooth, but not because the gravity law forces it. It
starts smooth because (a) a newborn block carries a blank (flat) tensor, and (b) with random
blocks, a single seed has no features to break uniformity. Part (b) is the genuinely helpful
piece: Penrose's Weyl curvature hypothesis follows from "one seed plus Lorentz symmetry"
instead of being assumed separately. It only works in the random-block version; on a regular
grid the seed is a centre.

## 3. Alternative starts and histories (`05`)

| Alternative | Result | Label |
|---|---|---|
| Hot seed: a 32x32 random block, already at its own maximum | After growing, the same arrow as the zero seed (production +0.0049 vs +0.0040; 31 and 13 patch arrows up, 0 down) | numerical |
| Hot start, no growth (256x256 at equilibrium) | No arrow: every patch at its maximum, production ~0 | numerical |
| Many seeds (40, random places and times) | 1216 patch arrows forward, 40 backward (small, not followed up). Regions agree with no coordination | numerical |
| Uniform nonzero start (every block 77) plus one seed | Same rise as the zero seed (0.090, 0.684, 0.998 vs 0.089, 0.683, 0.999) | numerical |
| Nonzero counts | Invisible: the tick rule only compares neighbours | Lean (`offset_invisible`) |
| Shrinking a mixed universe | No local arrow reversal (0 forward, 0 backward among unfinished patches; all stay at maximum). The total falls only because 53,220 information-carrying blocks were deleted | numerical |
| Can a reversible universe shrink? | Deleting a non-blank block merges different states, so no. Only blank blocks can be removed reversibly, and a mixed universe has none (only lines born in the last steps are blank) | Lean (`delete_not_injective`, `delete_injective_on_blank`) + numerical |
| Bounce: grow, shrink, grow | The small phase is hot (S/S_max 0.999), not zero (Tolman 1934). The arrow returns on regrowth, but only because the shrink erased information | numerical + published |
| Two-sided growth from the seed | Entropy rises both ways from the seed (0.089/0.083, 0.683/0.672, 0.999/0.998 at 50/150/300 steps). The seed's past is another universe counting up from its own zero, arrow pointing away | Lean (`past_is_swapped_future`) + numerical + published (Carroll-Chen 2004; Barbour, Koslowski, Mercati 2014) |
| Equilibrium universe with a rare dip (Boltzmann) | A fixed universe of N blocks returns to the seed state with chance q^-N per step, and small dips are exponentially likelier than large ones, so observers should see a minimal ordered patch. Broken | exact (counting) + published (Albrecht-Sorbo 2004; Dyson, Kleban, Susskind 2002) |

The pattern: what matters is that the start is **small** (few blocks) and that the room
**grows** with empty blocks. "Zero" and "the special value 0" do no work: a hot small seed and
a uniform nonzero start behave the same (Lean: `small_start_low`).

Ali's "only +1 from zero" does not single out one side of the seed: the reversible rule makes a
mirror universe on the other side, also counting up. The model predicts a two-sided universe
unless the seed's past is excluded by an extra rule.

## 4. Red team: is "start at zero" the Past Hypothesis in disguise? (`06`)

| Attack | Result | Label |
|---|---|---|
| Birth rule: blank | Arrow kept (production +0.0045) | numerical |
| Birth rule: uniform vacuum value | Arrow kept (+0.0043) | numerical |
| Birth rule: copy of the neighbouring line | Only a tenth left (+0.0004): the copy looks as mixed as its neighbour, though fine-grained entropy is still 0 | numerical |
| Birth rule: random content | Arrow gone (+0.00005 +- 0.00007) | numerical |
| Rename the 256 values before binning | Same start (0) and same rise | numerical + Lean (`uniform_one_macrostate`) |
| Coarse-graining tailored to the final microstate | No forward arrow: entropy never rises and drops to 0 at the end | numerical + published (Jaynes 1965; Albert 2000) |
| Is the growth law time-symmetric? | No. Birth is one-to-one but not onto; nothing undoes it on every state, so growth cannot be the step of a time-symmetric reversible law | Lean (`grow_injective`, `grow_not_surjective`, `growth_has_no_inverse`) |
| Exact backward run of 937 births | Works: every line is blank when due to vanish, ends at the single seed | numerical |
| Same with one block changed by one unit | 416 of 937 lines not blank when due; 4,594 nonzero blocks left. The backward history needs a conspiracy | numerical |

Verdict on smuggling: yes, partly. Three things are put in:

1. **Every new block is born in its one empty state.** This is where the Past Hypothesis now
   lives. In field theory it is the familiar assumption that new short-wavelength modes start
   in their vacuum (Bunch-Davies), whose foundations are themselves debated (the
   trans-Planckian problem, Martin and Brandenberger 2001). [model choice + published]
2. **The universe starts small and grows.** This puts a direction into the law itself, which
   is how the model escapes the Phase 5 theorem that a time-symmetric law cannot pick an arrow
   (`NoLawArrow`). The price: the evolution is one-to-one but not reversible in full, the
   discrete version of a growing (non-unitary) quantum state space. [Lean + published]
3. **Entropy is measured with a lumping that is the same everywhere.** Standard, but it is a
   choice. [published]

What is gained: the Past Hypothesis changes from a one-time special moment, rated 1 in
10^(10^123) against a fixed state space (Penrose 1989), into a local rule that applies at
every moment, with no fixed state space to rate it against. The start is not finely tuned
within its own possibilities: a 1-block universe has nothing else it could be.

## What is new and what is published

* **Published, reproduced here:** the expanding-room argument (Layzer 1975, Frautschi 1982,
  Davies), Penrose's gravitational-entropy point and the 1e-33 figure, the holographic count
  (Bousso 1999), Milne's universe and open-universe bubbles (Milne 1935, Gott 1982,
  Bucher-Goldhaber-Turok 1995), Janus points (Carroll-Chen 2004, Barbour et al. 2014),
  Tolman's bounce problem (1934), Boltzmann-brain objections, and the coarse-graining point.
* **New in the sense of this project (not new physics):**
  * The arrow's strength in a growing grid equals (birth rate) x (deficit of one newborn
    block), checked to 10-40%.
  * Inside Ali's model, the Past Hypothesis is pinned to one exact place: the birth state of
    new blocks. Random births kill the arrow; copy births weaken it tenfold.
  * Smoothness (Weyl = 0) follows from one seed plus random blocks, tying Phase 6's choice of
    random blocks to Phase 7's tensor gravity. A regular grid fails it.
  * Lean proofs that growth escapes the no-arrow theorem and that a reversible universe cannot
    shrink once mixed.

## What this means for the theory as a whole

Phase 5 left one loose thread: everything about the arrow of time worked, but only if the
universe started orderly, and nobody knew why. Ali's growing grid gives the most natural
answer available: the universe started as almost nothing, and almost nothing has almost no
ways to be disordered. As space grows, the room for disorder grows faster than disorder can
fill it, so the arrow never runs out while expansion lasts. With random blocks, the same
single seed also makes the universe uniform and smooth, which is the gravitational half of
the puzzle that Penrose stressed.

The honest limit is that this does not derive the low start from nothing. It trades one
assumption (a special first moment) for another (every new piece of space is born empty, and
space grows). That trade is a better kind of assumption, a law instead of a coincidence, and it
removes Penrose's famous improbability number, but a referee would still call it an
assumption. It also brings two costs that need inflation-like physics to fix: the seed makes
space exactly open (needs ~64 e-folds to flatten) and far too smooth (needs another source of
ripples). And it predicts a two-sided universe around the seed unless that is ruled out.

So the theory now has a coherent story for time: one seed, empty births, growth inside space,
arrows from entropy production, gravity from the full tensor. It still explains nothing that
standard cosmology with inflation cannot, and it predicts nothing new yet. The most promising
new handle from this phase is the birth rule: if the empty-birth rule could be derived from the
growth dynamics (for example, if a block's state is fixed by its neighbours at birth and the
only stable choice is the vacuum), the Past Hypothesis would become a consequence instead of an
input.

## Open questions

* Can the empty-birth rule be derived rather than chosen?
* Which count of maximum entropy (Frautschi or Penrose) does the model's black-hole entropy
  follow? (Phase 7 open item.)
* What removes the mirror universe on the other side of the seed, if anything?
* Inflation after the seed: can the growth rule itself supply ~64 e-folds and the 1e-5 ripples?

## References

Layzer 1975 (Sci. Am. 233, 56); Frautschi 1982 (Science 217, 593); Davies 1988 (CQG 5, 1349);
Penrose 1979 (in General Relativity: An Einstein Centenary Survey) and 1989 (The Emperor's New
Mind); Bousso 1999 (JHEP 07, 004); Milne 1935 (Relativity, Gravitation and World Structure);
Coleman and De Luccia 1980 (PRD 21, 3305); Gott 1982 (Nature 295, 304); Bucher, Goldhaber,
Turok 1995 (PRD 52, 3314); Brightwell and Gregory 1991 (PRL 66, 260); Lynden-Bell 1967 (MNRAS
136, 101); Padmanabhan 1990 (Phys. Rep. 188, 285); Carroll and Chen 2004 (hep-th/0410270);
Barbour, Koslowski, Mercati 2014 (PRL 113, 181101); Tolman 1934 (Relativity, Thermodynamics and
Cosmology); Albrecht and Sorbo 2004 (PRD 70, 063528); Dyson, Kleban, Susskind 2002 (JHEP 10,
011); Gibbons and Hawking 1977 (PRD 15, 2738); Egan and Lineweaver 2010 (ApJ 710, 1825);
Martin and Brandenberger 2001 (PRD 63, 123501); Jaynes 1965 (Am. J. Phys. 33, 391); Albert 2000
(Time and Chance); Planck 2018 VI (A&A 641, A6).
