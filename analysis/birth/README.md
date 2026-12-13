# Phase 10: the block birth rule

Each script runs alone with numpy (`python3 <script>`); its output is saved next to it as
`<script>_output.txt`. Write-up: `docs/phase10-birth-rule.md`. Proofs: `proofs/lean/BirthRule.lean`.

| Script | Question | Runtime (4 CPU) |
|---|---|---|
| `btools.py` | Shared tools: TM-gas reversible diffusion on Margolus squares, patch coarse-graining | - |
| `01_conserved_birth.py` | Does energy conservation give "born empty" and keep the arrow? 6 named birth rules + 40 random conserving + 40 random energy-creating | ~20 s |
| `02_pole_competition.py` | Do wound poles let exactly 3 directions open when every direction competes? | ~25 min |
| `03_dark_energy.py` | Which dark energy branches survive (everpresent Lambda vs CMB, block size, energy leak, swerves) | < 1 s |
| `04_birth_ripples.py` | Birth noise as the source of the early ripples: scale invariance, tilt, non-Gaussianity, tensor tilt and r vs block size | ~70 s |
