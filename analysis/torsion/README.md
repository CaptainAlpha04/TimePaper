# Torsion check for the Plebanski / "becoming connection" step

This folder checks the last step of the theory notes: solving D B = 0 for the
torsion when B^{IJ} is built from the tetrad, splitting torsion into its
vector (4), axial (4) and tensor (16) parts, and reading off the field
equations of the Plebanski action.

Run it with plain Python 3 (no dependencies, exact rational arithmetic):

    python3 analysis/torsion/torsion_check.py

Saved output: `torsion_check_output.txt`.

## Result

* The correct identity is D(e^I ∧ e^J) = T^I ∧ e^J − T^J ∧ e^I (minus sign,
  graded Leibniz rule for 1-forms). With it, D B = 0 is 24 equations in 24
  torsion components at full rank, so **T = 0 is the only solution**, for both
  B = e∧e and B = *(e∧e). Each irreducible piece is ruled out separately.
* The earlier claim that only vector torsion survives came from using a plus
  sign. That expression is symmetric in I, J, so it cannot be D of the
  antisymmetric B^{IJ}.
* The corrected simplicity constraint needs normalization −1/24 in Lorentzian
  signature (ε·ε = −24). Its solution surface has 16 dimensions, matching the
  tetrad.
* With T = 0: the branch B = e∧e allows every Riemann tensor (topological, no
  field equation); the branch B = *(e∧e) forces Ricci-flat curvature, i.e.
  vacuum Einstein gravity (Λ = 0 for the action as written, Λ ≠ 0 if the
  trace of φ is kept).

So in vacuum this construction reproduces general relativity and produces no
time-flow field. A nonzero torsion would have to come from spinning matter, a
Holst term with fermions, or added torsion-squared terms.
