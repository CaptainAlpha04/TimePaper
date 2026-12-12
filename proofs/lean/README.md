# Lean proofs for the time-field postulates

Checked with Lean 4.37.0-rc2 against Mathlib (master, Dec 2026):

    lake env lean proofs/lean/TimeFlip.lean

## TimeFlip.lean

* `flip_needs_seam`: a continuous time field that points to the future at one
  end of a path and to the past at the other is spacelike or zero somewhere in
  between.
* `unit_field_cannot_flip`: if the time field has fixed unit timelike norm (as
  in Einstein-aether theory), it can never flip direction continuously.

Both depend only on Lean's standard axioms (propext, Classical.choice,
Quot.sound); no `sorry`.
