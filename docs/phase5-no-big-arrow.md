# Phase 5: the theory without a big arrow

Ali's direction (Dec 12, 2026): drop the universe-wide arrow. Expansion is the
only universe-wide fact; each region's arrow should come from entropy; time
ripples are wobbles of local arrows; the matter excess comes from expansion.
No rule between arrow and entropy is assumed: each candidate is run and kept
only if it survives.

What "no big arrow" means here: the old model's fixed-length aether u and its
plus/minus label are removed. Spacetime is general relativity plus matter.
Any arrow must be read off matter.

Labels: Lean-proven, exact, numerical, estimate, published, model choice.
Code: `analysis/noarrow/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/NoLawArrow.lean` (core Lean 4.15, no Mathlib;
axioms propext and Quot.sound only).

## Part B first: which arrow rule survives

| Rule | Test | Verdict | Label | Where |
|---|---|---|---|---|
| 1a. Arrow = direction in which entropy density grows | Expanding universe, collapsing cloud, static star | Broken. Points to the past in the expanding universe (s falls as a^-3), and is not a time direction at all in a static star (the gradient is spatial) | Exact | `01` |
| 1b. Arrow = direction in which entropy is produced (along the entropy current, signed so div s > 0) | Same three | Survives. Never points the wrong way: div s >= 0 holds for expansion and collapse alike. Undefined where nothing is produced (empty space, equilibrium). Timelike unless heat flows near light speed (Sun: ratio 1e-6). Must be read in a causal form of dissipative hydrodynamics (Israel-Stewart), since first-order forms are unstable (Hiscock and Lindblom 1985) | Exact + estimate + published | `01`, `06` |
| 2. Arrow = its own field, pushed by entropy (coupling lam A.s) | Field in an expanding universe while the entropy frame changes | Collapses into something old. Strong push: on average a copy of rule 1b, plus ringing that is the aether's own waves. Weak push: ignores entropy, which is the big arrow again. In the dark-energy era every version lets go (omega/H ~ a^-1.5), so the big arrow returns by itself. A slaved field sits in the CMB frame, which the Sun crosses at ~370 km/s, so the PPN and GW170817 limits return (RT4), and a free-length version is ghostly (RT1) | Numerical + exact + model choice | `04` |
| 3a. Arrow = direction of local expansion | Collapsing cloud | Broken locally. It points to the past inside every collapsing cloud while entropy is made there. Almost all entropy that exists today (3.1e104 k in black holes vs 1.1e90 k in photons and neutrinos, Egan and Lineweaver 2010) came from collapse | Exact + published | `01` |
| 3b. Arrow set by a low-entropy boundary (one special moment) | Ehrenfest urn; driven chaotic gas: static, expanding, bounce, recollapse, equilibrium start | Survives and selects. Arrows point away from the low-entropy moment: with no expansion at all; on both sides of a bounce (two futures); straight through a recollapse; low at both ends gives an arrow that flips in the middle; an equilibrium start gives no arrow under the same expansion | Exact (urn) + numerical (gas) | `02` |
| Law alone | Any reversible, time-symmetric law and any entropy that reversal leaves unchanged | Cannot pick an arrow: the reverse of every allowed history is allowed, with every entropy step flipped | Lean-proven | `NoLawArrow.lean` |
| Do local arrows line up by themselves? | Exactly reversible cat map, a pocket prepared to run backward, small contact p with the surroundings | Yes. A forward pocket is indifferent to contact; a backward pocket survives only with probability (1-p)^(T-k) (k = 10.8 ticks here), e.g. 0.74 at p = 0.01 and 0.05 at p = 0.1 over 40 ticks. Air has p ~ 1 per collision | Numerical + exact | `03` |

Answer to Ali's question (is the arrow defined by entropy, or its own field
that entropy pushes?): defined by entropy, read as entropy *production*, not
entropy density, with its direction inherited from one low-entropy start. The
own-field version gives nothing new and brings back every cost of the big arrow.
The dynamics do the aligning: opposite arrows die, same-way arrows survive. The
law cannot do the choosing (Lean); the boundary does.

Correction to the proposal: expansion does not make the disorder. A perfect
fluid in an expanding universe makes no entropy at all (exact: div s = 0 gives
s a^3 constant), and bulk viscosity adds 1e-3 or less per Hubble time in every
era after reheating (estimate, generous inputs). Expansion cools things, which
lets reactions freeze out and matter clump; clumping makes nearly all the
entropy. Local arrows are strongest where matter contracts.

## Part A: earlier verdicts with no big arrow

"Stays" means the verdict and its reason are unchanged. "Changes" means the
verdict or its reason is different. "No longer applies" means the thing tested
does not exist without the big arrow.

| Earlier result | Without the big arrow | Reason |
|---|---|---|
| 1, 12 Seam theorem (Lean) | Stays true, meaning changes | Any continuous timelike arrow still needs a seam to flip. With arrow = entropy production, the seam is a layer where nothing is produced (equilibrium): no membrane, no energy cost |
| 2 Membrane bubble collapse | No longer applies | No membrane |
| 3 Only odd couplings see a flip (Lean) | Stays true, moot | No arrow field for matter to couple to |
| 4 Gradient switch | No longer applies | No field gradient |
| 5 "Standing still" only inside the seam (Lean) | Stays | Zero projection needs a non-timelike arrow: only where there is no matter or hydrodynamics fails |
| 6 Flipped interior looks like antimatter | Stays broken | Nothing flips the contents |
| 7, 8 Constant arrow-baryon coupling | Stays broken, new reason | With u = matter's frame it is a baryon/antibaryon mass gap 2 lam; BASE 2022 (16 ppt) caps lam near 8e-3 eV vs ~400 eV needed (estimate) |
| 9, 10, RT9 Form B matter excess | Changes: easier | The sign is the time orientation of spacetime, which agrees with local entropy production wherever any is made. Aether tuning no longer needed: four conditions instead of five |
| Form A matter excess | Stays, survives | Arrow-blind; with u = matter frame its effect today is 1e-37 eV (Hubble flow) to 1e-13 eV (an explosion), and baryon number is conserved today (estimate) |
| 11a-c Entropy, fragile reversal | Stays, now central | The arrow is now this entropy |
| 13 No quantized swirls | Changes | Swirls of the local arrow are swirls of matter's flow; in a superfluid they are quantized in units of h/m (helium-4: 9.97e-8 m^2/s, measured). Quantized by quantum mechanics, not by time |
| RT1 Free-length vector ghost | No longer applies | No vector field. Returns under rule 2 |
| RT2 No static wall (Lean) | No longer applies | No field wall |
| RT3 Smooth flip ill-posed (Lean) | Changes form | A region running backward obeys dissipative equations run backward, which are ill-posed (the backward heat equation: short-scale ripples grow as exp(D k^2 t)). Still no stable smooth reversal |
| RT4 Aether tuning (GW170817, PPN, Cherenkov, BBN) | Relaxes completely | No new field: GR plus the Standard Model pass all four exactly. All return under rule 2 |
| RT5, RT5b Line plus label | Replaced | The line is the entropy current's direction (matter's frame); the label is the sign of entropy production. A jump is a shock, and only shocks that make entropy are allowed (the standard entropy condition), so no reverse shock |
| RT6 Antimatter domains, wall tension | No longer applies | No walls; one orientation for the whole spacetime |
| RT7 Membrane stability | No longer applies | No membrane |
| RT8 Contents reversal | Stays broken, sharper | A backward pocket survives contact only as (1-p)^(T-k) (script 03); no mechanism prepares one |
| Phase 3 egg rewind (Lean ZTurn) | Stays broken | The proof uses only the metric. The "Z against u only" branch is gone |
| Phase 3 quantum rewinding | Stays | Never used the field |
| Phase 3 teleport | Stays broken | No seam zone; the rescue (an arrow-set speed limit) can no longer be written |
| Phase 3 time travel | Stays broken | Metric-based (Hawking 1992) |
| Phase 3 time quanta | Changes | The aether's waves are gone. Ripples are now: entropy-production fluctuations, quantized swirls in superfluids, and gravitational waves (clock-rate ripples) |
| Phase 4 Compton C1-C3, C5, C10, C11, C14 | Stay | Never used the field |
| Phase 4 record in the field (C4, C6-C9, C12) | Changes | No field to hold a record; records live in the environment (ordinary decoherence). C6 (Lean) still says a reset leaves a record somewhere |
| Phase 4 C13 flip coupling too weak | No longer applies | No flip coupling; handing back means reversing the environment, the fragile case above |

Einstein point (Ali): yes. Every surviving piece is local and frame-free. The
shared cosmic time we see is the frame of the matter and radiation, set by how
the universe is laid out, not by a law.

## Ripples (tie-in)

| Ripple | What it is | Label | Where |
|---|---|---|---|
| Wobble of the arrow's strength, including brief reversals | Fluctuation of entropy production. Fluctuation theorem: P(+A)/P(-A) = exp(A); checked here (slope 1.00) and measured in 2002 (Wang et al., PRL 89, 050601). Common for one bead over short runs; for 1 mL of water cooling 1 K the chance is exp(-3.4e18) | Exact + numerical + published | `05` |
| Swirl of the arrow's direction | Vortex of matter's flow; quantized h/m in superfluids (lab helium, neutron stars) | Exact + published | `05` |
| Ripple of the clock rate | Gravitational wave. A sea of them shows up as correlated pulsar timing noise (NANOGrav 15-yr, ApJL 951, L8, 2023). One graviton alone is undetectable | Published | `05` |

## Does it form one picture?

Yes, with two corrections to the proposal.

1. Expansion is the only universe-wide fact, but it does not make disorder; it
   cools the universe, which lets reactions freeze out and matter clump.
2. Local arrows are the direction of entropy production. They agree because they
   share one low-entropy start and because opposite pockets die on contact, not
   because of expansion. They are strongest where matter collapses.
3. Ripples are fluctuations of entropy production, quantized matter swirls, and
   gravitational waves.
4. The matter excess comes from form A (arrow-blind, unchanged) or form B (now
   with one fewer condition).

Honest reading: without the big arrow, the picture is consistent and passes
every data test, and it is close to mainstream physics (general relativity,
thermodynamics, and a low-entropy beginning). The new ingredient left is the
expansion-tied matter coupling (form A or B), which predicts nothing distinctive
yet. The open question the picture now rests on is why the beginning had low
entropy, which is where a new idea would matter most.

## Fork map

| Fork | Taken | Untaken | Where the untaken one lands |
|---|---|---|---|
| Big arrow | dropped | kept | Survives only with tuning (RT4) and no reversal (RT6) |
| Arrow from entropy | production | density | Broken (wrong way, or spacelike) |
| Defined by entropy, or own field | defined | own field | Collapses to a copy (plus aether waves) or to the big arrow; costs return |
| Direction set by | low-entropy boundary | expansion | Broken locally (collapsing regions) |
| Direction set by | boundary | the law | Impossible (Lean) |
| Two-time boundary (low at both ends) | not needed | taken | Arrow flips in the middle (exact, urn); no sign of a future boundary is known |
