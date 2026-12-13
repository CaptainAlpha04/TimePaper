# Second referee review: checks on Phase 16

Write-up: `docs/referee-review-2.md`.

* `01_placement_hidden_choice.py`: does the pole's two-state gate depend on which directions are
  wide, not only how many? (Yes.)
* `02_fixed_pole_growth.py`: grows the Phase 16 toy with a gate computed from the actual wide set,
  for a pole that stays on fixed directions, against Phase 16's count-only table.
* `03_wider_start_ruler.py`: wider starts with rulers of 1, 7 and 10 blocks.

Scripts 01 and 02 import `analysis/shapes/stools.py`, which needs scipy and numba. This review did
not install them; it ran with the exact brute-force stand-ins in `standins/` (nearest neighbour by
full distance matrix; numba's `njit` as a no-op), for example:

    PYTHONPATH=analysis/referee2/standins python3 analysis/referee2/02_fixed_pole_growth.py

With scipy and numba installed, run the scripts directly. Outputs are saved next to each script.
