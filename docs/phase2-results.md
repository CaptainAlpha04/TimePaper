# Phase 2 results: time as a directed field that can flip

This file lists every result from phase 2, with one label each, so a reader can
see how firm it is. Code and proofs sit next to it in `proofs/lean/` and
`analysis/`.

Labels:

- **Lean-proven**: machine-checked in Lean 4 with Mathlib. No `sorry`; only
  the standard axioms (propext, Classical.choice, Quot.sound).
- **Exact**: a closed-form derivation, checked symbolically or numerically.
- **Numerical**: a simulation result, valid for the model simulated.
- **Estimate**: order of magnitude, with inputs taken from published bounds.
- **Model choice**: an assumption we picked. It is not derived.

## Starting point

Phase 1 (`analysis/torsion/`) checked the old torsion route. Torsion is forced
to zero once a sign error is fixed, and the theory reduces to ordinary general
relativity there. None of the 14 original claims held as a positive result.
Phase 2 rebuilt the idea from the premise: time is a real field u (a timelike
direction at every point), and "reversal" means u flips inside a region.

## Results

| # | Result | Label | Where |
|---|--------|-------|-------|
| 1 | Flipping u inside a region forces a seam where u stops being timelike (null or spacelike). A unit-norm field (Einstein-aether style) cannot flip at all. | Lean-proven (flat) | `proofs/lean/TimeFlip.lean` |
| 2 | With a membrane seam of tension sigma, a bubble at rest collapses in 1.311 R/c and releases 4 pi sigma R^2. A 1 m bubble collapses in about 4 ns. Energy for 1 m: about 12 kt at a (1 MeV)^3 tension, about 490 Mt at nuclear tension. | Exact (dynamics); the tension value is unknown | `analysis/membrane/` |
| 2a | The seam is a real membrane with Nambu-Goto dynamics. | Model choice | |
| 3 | Couplings even in u cannot detect a flip; only odd couplings can. The electron-spin coupling to a preferred direction is bounded near 1e-22 eV (Heckel et al. 2008). | Lean-proven (algebra); bound is published data | `proofs/lean/FlipBlindness.lean` |
| 4 | A matter switch that turns on with the field gradient fires only in the seam shell (about 1% of the volume for a thin wall). The inside is locally identical to the outside. | Numerical | `analysis/coupling/` |
| 4a | Matter's arrow tag is reset when it passes the seam ("portal" picture). | Model choice | |
| 5 | Nothing timelike or null has zero projection on a timelike u. "Standing still" happens only where u is spacelike, which is inside the seam, not for light. | Lean-proven | `proofs/lean/ThreeModes.lean` |
| 6 | From outside, a flipped interior looks like CP-mirrored antimatter (Feynman-Stueckelberg plus CPT). Baryon number then changes (about 5e30 for a 1 m water ball) or must be stored on the seam. | Hypothesis | |
| 7 | A constant arrow-baryon coupling needs about 400 eV per nucleon to give the observed matter excess, while gravity tests cap it near 0.01 eV. | Estimate | `analysis/baryogenesis/arrow_baryogenesis.py` |
| 8 | The constant coupling passes proton decay and lab tests and fails gravity tests. | Estimate | same |
| 9 | A bonus that tracks the expansion of u, (1/M*) d_mu(div u) J_B^mu, gives the observed excess with M* near the Planck mass and fades to about 1e-93 eV today, which passes gravity. It works in the radiation era (unlike gravitational baryogenesis, 2004) and flips sign inside a flipped bubble. | Estimate | `analysis/baryogenesis/expansion_bonus.py` |
| 10 | Temperature window for result 9: reheating must lie between about 1.6e13 and 5.8e15 GeV (ceiling from BICEP/Keck 2021). It needs about 1e15 GeV. Passes narrowly; fails if supersymmetry forces a cool start. | Estimate | `analysis/baryogenesis/temperature_window.py` |
| 11a | Entropy inside and outside a flipped region agree up to the direction of the arrow. | Exact | `analysis/entropy/` |
| 11b | A reversed history is fragile: in a chaotic test map an error grows about 2.6x per step, and a 1e-30 nudge survives 68 steps. | Numerical | `analysis/entropy/reversal_echo.py` |
| 11c | Real air would lose its reversal within nanoseconds unless sealed. Opposite arrows can coexist only with weak coupling (Schulman 1999), so the seam must be a near-perfect insulator. | Estimate | |
| 12 | Result 1 holds in curved spacetime along any path, for any continuous frame. | Lean-proven (along paths) | `proofs/lean/CurvedSeam.lean` |
| 13 | u alone gives no quantized swirls: the space of unit timelike directions has no loops that cannot be shrunk (pi_1 = 0). | Exact (topology) | |

## Red-team (hostile referee pass)

Each item tries to break the theory. Verdicts: broken, survives, or survives
only with a stated condition.

| # | Attack | Verdict | Label | Where |
|---|--------|---------|-------|-------|
| RT1 | Free-length vector field (sigma-model or general kinetic terms) | Broken: tachyonic ghost; Maxwell form has negative energy at short scales (matches Carroll et al. 2009) | Exact | `analysis/redteam/01_norm_mode_stability.py` |
| RT2 | Can the seam be the field's own static wall? | Broken: no sourceless static wall; a seam needs a charged double layer with charge at least sqrt(2 V(0)) | Lean-proven + numerical | `proofs/lean/NoStaticWall.lean`, `analysis/redteam/02_seam_double_layer.py` |
| RT3 | Is a smooth flip a well-posed evolution? | Broken: every continuous flip crosses a band with no unique future (also Maxwell form) | Lean-proven + exact | `proofs/lean/FlipIllPosed.lean`, `analysis/redteam/03_hyperbolicity.py` |
| RT4 | Fixed-length aether vs GW170817, PPN, Cherenkov, BBN | Survives only with tuned couplings: abs(c13) below about 1e-15, 0 < c14 below about 2.5e-5 | Exact formulas, numerical scan | `analysis/redteam/04_aether_data_tests.py` |
| RT5 | Cost of a jump flip in the fixed-length bulk | Zero only in the line (director) reading below | Exact | `analysis/redteam/05_jump_invisible.py` |
| RT5b | Vector reading vs line reading | Vector reading: broken, no thin-wall solution for any wall motion because data force c1 > 0. Line reading: jump costs nothing, but the bulk carries no arrow; the arrow is a separate plus/minus label with no stiffness, and a finite flip cost needs a separate membrane tension | Exact | `analysis/redteam/06_vector_vs_director.py` |
| RT6 | Antimatter domains from flipped regions during baryogenesis (Cohen, De Rujula, Glashow 1998) | The arrow-driven matter excess (results 9-10) needs one arrow across the whole visible universe, so a wall tension of at least about (1.6e13 GeV)^3. Walls today must be below about (1.3 MeV)^3 (CMB). With the high tension any flip larger than about 3e-19 m is a black hole, so lab reversal is broken. Lab flips survive only if the arrow did not make the matter excess | Estimate (exact sign rule) | `analysis/redteam/07_antimatter_domains.py` |
| RT7 | Can the membrane hold a flipped region open? (reversal model) | Membrane is consistent (weak and null energy conditions hold, gravity negligible at lab scale). A flipped region cannot be held: with no pressure difference it collapses in 1.31 R/c (4.4 ns for 1 m); a constant push gives only an unstable balance; matter can push at most about 5e-12 Pa. Reversal survives only as a brief event | Exact + estimate | `analysis/redteam/08_membrane_stability.py` |
| RT8 | Does a flip reverse, and seal off, what is inside? | As built, nothing inside is reversed (matter feels the arrow only at 1e-22 eV). Running the contents backward needs either a negative-energy region, which any coupling including gravity destabilizes (Cline, Jeon, Moore 2004), or a one-time time-reversal operation, which quantum mechanics forbids (anti-unitary). Even granted, the retrace lasts nanoseconds and the closing membrane crushes it. Broken as a physical reversal. Also states the condition behind RT6: a lab-usable coupling would let the early plasma make membranes | Exact + estimate | `analysis/redteam/09_reversal_contents.py` |

Consequences of RT5 and RT5b for the results above: 4a (portal) and 6
(antimatter inside a lab bubble) are broken in the surviving version; the
direction of time is no longer part of the field's geometry.

Ali chose to keep reversal after RT6, so results 9 and 10 (arrow-driven matter
excess) are marked excluded by the antimatter-domain bound.

## Red-team of the untaken branches

Ali asked for every fork to be tested both ways, not only the branch he picked.
Script: `analysis/redteam/10_matter_excess_branch.py` (RT9 and the form A check).

### RT9: the matter-excess branch (one arrow, never flipped, form B bonus)

| Piece | Label | Verdict |
|---|---|---|
| Bonus on the line field plus a label | exact | Survives if the label is one global sign. The line field cannot supply the sign, a time-orientable spacetime can. |
| Wall tension | exact | No wall is needed: a constant sign has no domains, so the RT6 wall bound does not apply. A freely varying label would give antimatter domains (excluded, RT6). Reversal is then impossible by construction. |
| Chemical potential | exact | mu = -3 Hdot / M* = 6 H^2 / M* in the radiation era. |
| Effect today, PPN, gravity waves | exact | Zero: with a conserved current the bonus is a boundary term. The aether itself still needs the RT4 tuning. |
| Washout | estimate | Coupling to baryon number alone is erased by sphalerons (mu/T at 130 GeV is 2e-48 against 4e-9 needed). Coupling to B-L survives and converts with 28/79. |
| Decoupling temperature | estimate | T_D = 9.6e14 GeV for M* = reduced Planck mass; reheating ceiling 5.8e15 GeV (r < 0.036). Inside, but needs a B-L violating interaction in equilibrium up to ~1e15 GeV (new heavy states, about 5e15 GeV). |
| Standard-model neutrino route | estimate | Weinberg operator freezes at ~5e12 GeV and needs M* ~ 4e11 GeV, below T_D. Marginal; not relied on. |
| Isocurvature, CMB | estimate | Adiabatic: H at fixed T_D is the same everywhere; aether tilt enters as (k/aH) ~ 5e-24 on CMB scales. Passes. |
| Overall | | Survives under five conditions: constant global arrow, B-L coupling, B-L violation active to ~1e15 GeV, reheating above ~1e15 GeV, tuned aether couplings. No distinctive prediction found. Same family as gravitational baryogenesis (Davoudiasl et al. 2004) and Lorentz-violating vector baryogenesis (Sakstein and Solomon 2017, arXiv 1705.10695). |

Reading: the arrow here is the cosmic direction of time, the one the expansion picks. The link "the arrow decides matter over antimatter" survives in that sense, with the sign fixed by one constant.

### Branch map

| Fork | Taken | Untaken | Where the untaken one lands |
|---|---|---|---|
| What flips | the time field, carrying clocks | matter's own laws | Broken: negative-energy sector, gravity destabilizes it (RT8, Cline-Jeon-Moore 2004) |
| Field length | fixed | free | Broken: ghost and tachyon (RT1) |
| Flip shape | jump | smooth | Broken: loses a unique future (RT3, Lean) |
| Seam | real membrane | the field's own wall | Broken: no sourceless static wall (RT2, Lean) |
| Arrow or line | line plus label (forced by RT5b when flips exist) | arrow (vector) | Broken when flips exist (RT5b). Survives, tuned, when nothing flips (RT4) |
| Matter follows the flip | only under strong disturbance (moot) | always | Full following broken (RT8). Partial following survives only below 1e-22 eV, unobservable (result 3) |
| Crossing the seam | portal reset (broken, 4a) | seam holds the tag | Survives, but nothing observable changes (result 3) |
| Baryon count | changes only in extreme conditions | never changes | Survives as standard physics, but then this model explains no matter excess |
| Bonus | fading with expansion | constant | Broken: fails gravity tests (results 7, 8) |
| Bonus form | B, odd in the arrow | A, c (div u)(u.J), even | Survives under conditions: B-L coupling and c ~ 2e-4 with standard-model Majorana neutrinos (T_D ~ 5e12 GeV), today 8e-37 eV. Flip-blind, so it coexists with flips, but the arrow plays no part |
| Reversal or matter excess | reversal (RT6 to RT8) | matter excess (RT9) | Reversal of contents broken on every route. Matter excess survives under five conditions |

Surviving endpoints:

1. Matter excess, form B: survives under five conditions; arrow = cosmic time direction; no reversal ever.
2. Matter excess, form A: survives under two conditions; arrow-blind; compatible with membrane flips.
3. Membrane flips as brief events: survive (collapse in 1.31 R/c, energy tension times area, tension below (1.3 MeV)^3, so at most ~26 kt for a 1 m bubble), but they reverse nothing inside.

Every path that reverses the contents of a region is broken.

## Phase 3: new ideas (egg rewind, rewinding, teleport, time travel, time quanta)

Labels as before: Lean-proven, exact, numerical, estimate, published, model choice.
Scripts in `analysis/newideas/`, proof in `proofs/lean/ZTurn.lean`.

| Idea | Result | Label | Verdict |
|---|---|---|---|
| Egg rewind (Z-shaped history) | A massive worldline with a continuously turning tangent can never turn back in time, so a Z needs sharp corners. Each corner is pair creation or annihilation, with invariant mass at least 2m (60 g egg: 1.1e16 J, 2.6 Mt). The final egg is a new egg, not the old one rewound; chance the corner radiation forms an intact egg ~ exp(-1.5e30) | Lean (`massive_worldline_cannot_turn`, `corner_costs_two_masses`), exact, estimate | Broken as a rewind of objects. Survives only as ordinary pair creation for particles. A Z measured only against u is free but invisible (<= 1.5e-22 eV) |
| Quantum rewinding | Rewinding unknown small systems works: Navascues PRX 8, 031008 (2018); Trillo-Dive-Navascues arXiv:2205.01131 (qubits, success probability made arbitrarily high); Schiansky et al. Optica 2023, doi:10.1364/OPTICA.469109 (photons, fidelity > 95%); Lesovik et al. Sci. Rep. 9, 4396 (2019) (85.3% for 2 qubits, 49.1% for 3). Needs an outside controller; effort grows with state-space size, exponential in particle count | published, estimate | Real for 1 to 3 particles; broken for macroscopic objects by scaling. Independent of the time field |
| Teleport (move where the arrow is zero) | Zero projection only where u is not timelike, i.e. inside the seam. Jump model: zone has zero thickness. Smooth model: zone is ill-posed (red-team 3). Matter speed is set by the metric, so zero u-time is a label, not a speed. Rescue needs an arrow-dependent speed limit for matter and a seam tube built along the route at light speed first. A signed, arrow-following fast travel plus flips would close loops | Lean (earlier), exact, model choice | Broken in the surviving model; survives only with the added speed rule and a prebuilt tunnel. Fast signals ordered by the unsigned field are paradox-free if the field has a global time (no twist) |
| Time travel (time component negative or zero) | Negative against the metric = result 1 (antimatter, 2 m c^2 per corner); negative against u = invisible flip; zero = teleport zone. u flips leave light cones unchanged; Hawking, PRD 46, 603 (1992): causality violation from a noncompact start needs the averaged weak energy condition violated on the Cauchy horizon; the membrane obeys energy conditions (red-team 7) | exact, published | Travel to the past broken unless negative-energy matter is added. Forward time dilation is standard |
| Time quanta (small swirls) | Unit timelike field lives on the contractible hyperboloid: all homotopy groups vanish, so no topologically locked swirls (only Z_2 walls with flips). Derrick scaling: gradient-only swirls shrink. Energy ~ (c_i c^4 / 4G) R: 1 m swirl 1e39 to 1e43 J, Planck size 1e4 to 5e7 J. Small twists and tilts are the aether's spin-1 and spin-0 waves; their quanta couple at gravitational strength | exact, estimate | Lasting swirls broken. Quantized ripples survive, undetectable individually. Lasting twist everywhere would remove the global time that keeps fast signals paradox-free |

## Phase 4: the Compton box rewind

Idea: the time field stores the change of each event (which values changed and
what they did) and a flip hands that record back to matter. First test: one
Compton scattering in a sealed mirrored box, whole box flipped. Full model,
14 results and the fork map: `analysis/compton/README.md`.

| # | Result | Label |
|---|---|---|
| C1 | One collision run on reversed momenta gives the reversed start | Lean-proven (Newtonian 1D, `proofs/lean/BoxRewind.lean`), numerical (relativistic 1D) |
| C2 | A mirrored box undoes the event by itself at the next meeting (momenta exact; position exact only for x0 = L/(1+v)) | Lean-proven (algebra) + numerical |
| C3 | Quantum version: vacuum Rabi oscillation returns one emission to its start (Brune et al. 1996) | Exact + published |
| C6 | A process that resets every outcome to one state leaves an orthogonal record in the field; it cannot be handed back with the field blank | Lean-proven (`proofs/lean/RecordLeftBehind.lean`) |
| C8 | A record able to rewind is a which-path detector; >98% single-photon visibility caps it at D <= 0.20, so a record-driven reset succeeds at most 60% vs 50% blind | Exact + published |
| C9 | Recording virtual events would spoil the electron magnetic moment by ~1e10 times its error | Estimate |
| C11 | Holding a state so the change never happens = quantum Zeno effect: real, but done by measurement, and it prevents rather than rewinds | Exact + published |
| C12 | A recording field breaks the box's own rewind | Numerical |
| C13 | The flip's coupling (<= 1e-22 eV) is ~1e15 too weak to deliver a record | Estimate |
| C14 | A sealed box cannot hold real Compton photons (X-ray mirrors are narrow-band) | Estimate |

Verdict: undoing one event is allowed and a sealed box does it by itself. A
field that stores the change adds nothing and is broken on every route tested.

## What is still open

- A full action (time field, membrane and matter coupling) on a general curved
  background, with field equations and Israel junction conditions.
- Bubble dynamics in Schwarzschild, stability, and energy conditions.
- Weak-field gravity tests (PPN alpha1 and alpha2) and the gravitational-wave
  speed bound from GW170817.
- How the seam seals the inside from the outside.
- The membrane tension, which sets every energy scale above.

## Reproducing

- Lean: Lean 4 with a recent Mathlib. Run `lake env lean <file>` for each file
  in `proofs/lean/`. See `proofs/lean/README.md`.
- Python: each script in `analysis/` runs alone with numpy (and sympy where
  used). Its printed output is saved next to it as `*_output.txt`.
