# Phase 14: what stops a 4th direction, besides the poles?

Builds on Phase 13 (`analysis/exact/`, PR #14). Each script runs alone with numpy, numba and scipy
(`python3 <script>`); its output is saved next to it as `<script>_output.txt`.
Write-up: `docs/phase14-ceiling.md`. Proof: `proofs/lean/Ceiling.lean`.

| Script | Question | Runtime (4 CPU) |
|---|---|---|
| `ctools.py` | Phase 13's toy universe with a ceiling factor (shared budget, ripple-shape budget, Casimir-like cost, collapse feedback, isotropising control, ripple budget on wide directions) | - |
| `01_smooth_gr.py` | Smooth gravity: released directions, shear times volume, volume rate for m directions, Kasner | ~10 s |
| `02_cancel_above3.py` | Exact cancellation in 3, 4, 5 open directions: free patterns, fewest whole partners, fractional totals, reach | ~1 h |
| `03_ripple_energy.py` | Ripple energy of the cheapest cancellation; ripple-shape budget race | ~5 min |
| `04_collapse_entropy_poles.py` | Collapse feedback, entropy versus number of directions, poles from the tensor | ~1 min |
| `05_wild_scan.py` | 480 random ceiling rules; single-block start and slow growth | ~5 min |
| `06_budget_is_three_by_hand.py` | The one rule that gives 3 without poles, and why its constant is 3 in disguise | ~1 min |
| `07_breaks.py` | Unequal starting sizes against the symmetry lemma | ~1 min |
