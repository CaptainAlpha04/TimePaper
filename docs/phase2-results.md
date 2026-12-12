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
