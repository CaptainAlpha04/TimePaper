# Phase 13: must the cancellation be exact?

Builds on Phase 12 (`analysis/derive/`, PR #13). Each script runs alone with numpy, numba, scipy
and python-flint (`python3 <script>`); its output is saved next to it as `<script>_output.txt`.
Write-up: `docs/phase13-exact-cancellation.md`. Proof: `proofs/lean/ExactCancel.lean`.

| Script | Question | Runtime (4 CPU) |
|---|---|---|
| `etools.py` | Phase 12's universe with two new gates: the full-constraint ripple rule (gate 7, with reach and a soft variant) and axis-only births (gate 8) | - |
| `01_whole_blocks.py` | Slice identity; exact whole-number cancellation on periodic grids (Hermite normal form); fewest births that cancel one birth in an open region, 3 vs 2 open directions; cost of a leftover block | ~2 min |
| `02_full_constraint.py` | Momentum constraint implies the energy constraint; ripple counts per number of unwound directions; axis-only births; momentum budget | ~10 s |
| `03_race.py` | Phase 11/12 race: poles, Phase 12 rule, ripple rule (exact, reach 2 and 3, soft, leaks), axis-only | ~1-2 min |
| `04_breaks.py` | Phase 10 window D = 5..10, single-block and random starts, leaks down to 1e-12, long runs, slow growth | ~3 min |
