# Phase 15: every new block is one flip of Ali's two-state pole

Builds on Phase 14 (`analysis/ceiling/`, PR #15). Each script runs alone with numpy, numba and
scipy (`python3 <script>`); its output is saved next to it as `<script>_output.txt`.
Write-up: `docs/phase15-pole-flip.md`. Proof: `proofs/lean/PoleFlip.lean`.

| Script | Question | Runtime (4 CPU) |
|---|---|---|
| `ftools.py` | Linear algebra of a flip feeding ripples; the Phases 10-14 toy universe with two flip gates | - |
| `01_flip_channels.py` | How many ripple shapes one flip can feed; which sources a rotation-respecting law allows for each reading of the pole | ~1 s |
| `02_handedness_pattern.py` | Left and right screws in 3 versus 4+ directions; what one pole radiates; alternation | ~20 s |
| `03_growth.py` | Growth with the flip gates: one-block and bigger starts, slow growth, ruler, Phase 10 poles | ~10 s |
| `04_branches.py` | 14 alternate branches (states, flips and poles per birth, what polarity means, tension) | ~5 s |
| `05_prediction.py` | Effect on the tilt link, r, circular polarisation and anisotropy | ~1 s |
