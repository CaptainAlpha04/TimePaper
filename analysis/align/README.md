# Phase 17: does the pole line up with the growing directions?

See `docs/phase17-pole-alignment.md` for the write-up and `PREREGISTRATION.md` for the test fixed
before the runs.

* `atools.py`: pole body, closed-form gate for any orientation (branches A and B), growth toy with
  the pole-moving rules (fixed, turns, stretch, tension, follow, followfixed).
* `01_gate_check.py`: gate checked against Phase 16's orbit search and the second review's table.
* `02_growth.py`: the pre-registered sweep (528 settings, 48 universes each, about 55 minutes on 4
  CPUs). Results in `02_growth_output.txt` and `02_growth_results.json`.
* `03_branches.py`: branch B, generic handed body, births follow the pole, other shapes, several
  poles (about 1 minute).
* `04_why_stretching.py`: why stretching stalls (ratios and tilt freeze).

Run from the repo root: `python3 analysis/align/02_growth.py` and so on (numpy, scipy).
