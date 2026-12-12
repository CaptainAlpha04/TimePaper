# Phase 9a: what could make space come out 3D?

Run any script from this folder with `python3 <script>`; output is saved next to each script.
Needs numpy, scipy. Rulers are reused from `analysis/dimensions/dimtools.py` (Phase 8).
Write-up: `docs/phase9a-why-3d.md`. Lean: `proofs/lean/WhyThree.lean`.

| Script | Question |
|---|---|
| `01_gravity_steered.py` | Phase 7 gravity steers where blocks are born and which blocks they link to (270 rules) |
| `02_wild_rule_search.py` | 400 random local growth rules (degree, age, gravity, room, tidying): does any settle at 3? |
| `03_cdt_vs_dt.py` | Gluing triangles with a time order (CDT) vs without (DT): what dimension comes out, and who chose it? |
| `04_stability_selection.py` | Star clusters in 2D-6D with horizons; does collapse feeding back into growth select 3? |
| `05_entanglement_geometry.py` | Space from entanglement (free fermions): does the mutual-information network choose a dimension? |
| `06_spectral_flow.py` | Spectral dimension vs scale on Ali's grid, with modified dispersion, and the published UV rules |
| `07_tensor_rank.py` | Does the size or symmetry of the per-block tensor force a dimension? Swirl axes, coincidences |
| `08_thread_annihilation.py` | Wound threads that must meet to annihilate (Brandenberger-Vafa type): how many directions can grow? |
| `s3tools.py` | Shared helpers (verdict rule, printing) |
