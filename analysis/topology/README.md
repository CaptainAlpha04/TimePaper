# Phase 18: the global shape of space

See `docs/phase18-global-shape.md` for the write-up and `PREREGISTRATION.md` for the bars fixed
before the runs. Run from the repo root (numpy, scipy, sympy).

* `ttools.py`: quaternions, the binary icosahedral group, shapes as graphs of blocks with their
  own transport (ball, 3-torus, half-turn space, Klein bottle x circle, 3-sphere, Poincare space),
  frame-field relaxation, region graphs.
* `01_exact_facts.py`: group checks, which Hopf frame survives the Poincare gluing, vector fields on
  spheres (seconds).
* `02_pole_on_shapes.py`: can one pole live on each shape, from many local poles (about 20 minutes).
* `03_births_on_shapes.py`: births along the pole with 125 local poles on each shape (about 30
  minutes).
* `04_free_growth.py`: no shape put in; three gluing rules (under a minute). Uses `cubes.py`
  (regular cube complexes, zipping) and `slots.py` (any face gluing, vertex-link check).
* `05_s3_twist_sense.py`: why the 3-sphere fails (two twist senses), and Poincare's single sense
  (about 15 minutes).
