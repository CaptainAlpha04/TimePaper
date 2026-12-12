import Mathlib.LinearAlgebra.BilinearMap

/-!
# Which couplings can feel a flipped time field

Matter can only notice that the time field u flipped (u ↦ -u) through a coupling
that is odd in u. Every coupling that is even in u, such as a bilinear coupling
u^μ u^ν T_μν, gives exactly the same value before and after the flip.
-/

variable {R M : Type*} [CommRing R] [AddCommGroup M] [Module R M]

/-- A bilinear (even) coupling cannot tell u from -u. -/
theorem bilinear_blind_to_flip (B : M →ₗ[R] M →ₗ[R] R) (u : M) :
    B (-u) (-u) = B u u := by
  simp

/-- A linear (odd) coupling changes sign under the flip, so it can detect it,
unless it vanishes. -/
theorem linear_sees_flip (f : M →ₗ[R] R) (u : M) : f (-u) = -f u := by
  simp
