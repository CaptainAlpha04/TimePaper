# Phase 11: the two-sided squeeze on the number of space directions

Builds on Phase 10 (`analysis/birth/`, PR #11). Each script runs alone with numpy, numba and
scipy (`python3 <script>`); its output is saved next to it as `<script>_output.txt`.
Write-up: `docs/phase11-squeeze.md`. Proofs: `proofs/lean/RippleSqueeze.lean`.

| Script | Question | Runtime (4 CPU) |
|---|---|---|
| `sqtools.py` | Shared tools: Phase 10's pole race in numba, the ripple gates and the three rulers (extent, spectral, ball) | - |
| `01_ripple_counting.py` | Ripple modes by dimension, Kaluza-Klein split, a label-free Regge count, the window by pole dimension | ~5 s |
| `02_squeeze_race.py` | Poles alone, ripples alone, and both (6 versions of the gate) over 16 settings | ~45 s |
| `03_robustness.py` | Growth-rate scan over D = 5..10, wavelength factor, start width, leaks, ripples alone, long runs to 10^9 blocks | ~2 min |
| `03b_followups.py` | Do stalled universes end at 3 if run long enough? Does Phase 10's "4th opens later" survive? | ~2 min |
| `04_wild_rules.py` | 400 random rules from the whole family, and what decides the outcome | ~5 min |
| `05_seed_and_tilt.py` | Ali's one-block seed, poles made at births, the tensor tilt, scales at Phase 10's block sizes | ~10 min |
| `06_rate_from_ripples.py` | The growth rate Phase 10's ripple size implies, and the outcome there | ~3 min |
| `07_which_side_sets_three.py` | Control with made-up thresholds: which side sets the number? | ~2 min |
