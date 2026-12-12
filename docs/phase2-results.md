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
