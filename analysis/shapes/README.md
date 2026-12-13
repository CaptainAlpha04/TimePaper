# Phase 16: which pole shapes cap space at 3

Write-up: `docs/phase16-pole-shapes.md`. Each script runs alone and saves its output next to it.

* `stools.py`: shapes, mirror image, orbit search (nearest-point matching plus best rotation from
  1,000 random starts), gate tables, and the Phase 10-15 toy universe with a computed gate.
* `01_mirror_orbit.py`: which shapes are distinct from their mirror in m big directions (part A).
* `02_turn_charge.py`: turn charges around a p-dimensional pole, and the thread's charged flips
  (part B).
* `03_gate_tables.py`: the birth gate each shape implies for D = 5, 9, 12 (part C). Writes
  `gate_tables.npz` and `gate_tables_keys.txt`. Takes about 25 minutes on 4 CPUs.
* `04_growth.py`: toy universes grown with each shape's own gate (part D). Needs the tables.

Needs numpy, scipy, numba. No dimension number is written into any gate: gate 8 of
`analysis/flip/ftools.py` (the hand-written cap the referee found) is not used.
