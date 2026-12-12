# Phase 5: no big arrow

Write-up: `docs/phase5-no-big-arrow.md`. Proof: `proofs/lean/NoLawArrow.lean`.

| Script | What it tests |
|---|---|
| `01_arrow_rules_three_spacetimes.py` | Density, production and expansion rules in an expanding universe, a collapsing cloud and a static star; how much entropy expansion itself makes; where today's entropy is |
| `02_who_picks_the_arrow.py` | Ehrenfest urn (exact) and a driven chaotic gas (static, expanding, bounce, recollapse, equilibrium start) |
| `03_reversed_pocket_survival.py` | A pocket running backward inside forward surroundings, exactly reversible cat map |
| `04_arrow_field_pushed_by_entropy.py` | Arrow as its own field coupled to the entropy current, through radiation, matter and dark-energy eras |
| `05_ripples_of_the_arrow.py` | Fluctuation theorem (moving optical trap), superfluid swirl quantum, pulsar timing |
| `06_old_results_without_big_arrow.py` | Numbers behind the rerun of earlier verdicts |

Run: `python3 <script>` (numpy, scipy, sympy). Lean: `lean proofs/lean/NoLawArrow.lean` with Lean 4.15 core.
