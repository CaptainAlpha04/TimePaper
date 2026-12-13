# Phase 12: where "space grows only where ripples fit" comes from

Builds on Phase 11 (`analysis/squeeze/`, PR #12) and Phase 10 (`analysis/birth/`). Each script
runs alone with numpy, numba, scipy and sympy (`python3 <script>`); its output is saved next to it
as `<script>_output.txt`. Write-up: `docs/phase12-growth-law.md`. Proof:
`proofs/lean/GrowthLaw.lean`.

| Script | Question | Runtime (4 CPU) |
|---|---|---|
| `dtools.py` | Shared tools: Phase 11's pole race with the derived noise rule as a growth gate (hard, soft, tolerance, reach, leak), pole creation at births | - |
| `01_constraint_check.py` | Ripples carry no volume; smooth GR expands 2D; the linearised curvature of births; least-squares check that the counting rule matches the exact constraint on 500 random geometries | ~10 s |
| `02_race.py` | Phase 11's race: poles, Phase 11 postulate, a ruler-based derivation, the noise rule and 5 referee variants | ~10 min |
| `03_breaks.py` | Phase 10's growth window over D = 5..10, a control on the number 3, single-block and random starts, leaks, long runs | ~10 min |
| `04_wild.py` | 300 random universes, each run with poles only, the Phase 11 postulate and the noise rule on the same seed | ~6 min |
