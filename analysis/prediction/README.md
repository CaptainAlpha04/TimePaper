# Phase 9b: a testable prediction?

Run any script from this folder with `python3 <script>`; outputs are saved next to each script.
Needs numpy, scipy and numba (02). `05` reads `results_clock_noise.json` written by `02`.
Write-up: `docs/phase9b-prediction.md`. Lean: `proofs/lean/Prediction.lean`.

| Script | Question |
|---|---|
| `01_regular_grid_light.py` | Regular grid: how much does light speed depend on energy and direction? Fermi, LHAASO, and the loop leak into low-energy physics |
| `02_clock_noise.py` | Random blocks: how much does a clock's block count jitter (longest chain spread in 1+1, 2+1, 3+1)? Do two interferometer arms share their jitter? |
| `03_swerves.py` | Random blocks: do moving particles pick up random kicks (swerves)? Size against neutrino bounds |
| `04_everpresent_lambda.py` | Growing blocks: does counting noise in the number of blocks give a wandering dark energy? Size, recollapse, DESI, the CMB |
| `05_clock_noise_tests.py` | Clock jitter from 02 against optical clocks, atom and molecule interferometers, LIGO |
| `06_tensor_per_block.py` | Tensor per block: extra gravity modes, graviton mass, light bending |
| `07_nonlocality_and_dimension.py` | Random blocks need a non-local rule: bounds on its scale; dimension at short distances |
