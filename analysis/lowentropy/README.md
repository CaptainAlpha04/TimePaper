# Phase 9c scripts: why the start was low-entropy

Write-up: `docs/phase9c-low-entropy-start.md`. Lean proofs: `proofs/lean/LowEntropyStart.lean`.

Each script runs on its own with Python 3 and numpy (03 also needs sympy), is seeded, and
writes the same numbers as the saved `*_output.txt` next to it. Runtime on 4 CPUs is a few
minutes each.

| Script | What it tests |
|---|---|
| `tools.py` | Shared helpers: coarse entropy per patch (8 bins, 16x16 patches, small-sample corrected), birth of new lines (blank, vacuum, copy, random), reuses the Phase 6 content rule from `analysis/grid/grid_content.py` |
| `01_entropy_gap.py` | Edge growth, fixed box, and growth inside space at rate h: does the gap between actual and maximum entropy grow, and how strong is the arrow |
| `02_real_universe_gap.py` | Real-universe estimates: Penrose, holographic and volume-law maxima over cosmic history; de Sitter horizon |
| `03_point_seed.py` | Random blocks grown from one seed in 1+1 and 2+1: is the count the same for all blocks at equal proper time; regular-grid comparison; Weyl tensor of an open universe; lumpiness and flatness estimates |
| `04_gravity_clumping.py` | 1D self-gravitating sheets: is a smooth start the low-entropy state when gravity acts |
| `05_alternatives.py` | Hot seed, hot start without growth, many seeds, uniform nonzero start, shrinking, two-sided growth, bounce |
| `06_smuggling_redteam.py` | Birth rules, renamed and tailored coarse-grainings, exact and perturbed backward runs |

Run from the repository root, for example `python3 analysis/lowentropy/01_entropy_gap.py`.
