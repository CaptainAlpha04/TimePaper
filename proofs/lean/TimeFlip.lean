import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Instances.Real.Lemmas

/-!
# Flipping the time field needs a seam

Signature (-,+,+,+). A vector u = (u0, u1, u2, u3) is
* future-timelike when  -u0^2 + u1^2 + u2^2 + u3^2 < 0  and  u0 > 0,
* past-timelike   when  the same norm is < 0  and  u0 < 0.

We follow the time field along any continuous path through spacetime
(parameter s in [a, b]). If it starts future-pointing and ends past-pointing,
then somewhere on the path it is not timelike at all (spacelike or zero).
-/

/-- Minkowski norm of a 4-vector given by components. -/
def mnorm (u0 u1 u2 u3 : ℝ) : ℝ := -u0 ^ 2 + u1 ^ 2 + u2 ^ 2 + u3 ^ 2

/-- A timelike vector has nonzero time component. -/
lemma timelike_u0_ne_zero {u0 u1 u2 u3 : ℝ} (h : mnorm u0 u1 u2 u3 < 0) : u0 ≠ 0 := by
  intro h0
  unfold mnorm at h
  subst h0
  nlinarith [sq_nonneg u1, sq_nonneg u2, sq_nonneg u3]

/-- **Seam theorem.** A continuous time field that is future-pointing at one end
of a path and past-pointing at the other is non-timelike (norm ≥ 0) somewhere
in between. -/
theorem flip_needs_seam (a b : ℝ) (hab : a ≤ b)
    (u0 u1 u2 u3 : ℝ → ℝ) (hc : Continuous u0)
    (hstart : 0 < u0 a) (hend : u0 b < 0) :
    ∃ s ∈ Set.Icc a b, 0 ≤ mnorm (u0 s) (u1 s) (u2 s) (u3 s) := by
  have hzero : (0 : ℝ) ∈ Set.Icc (u0 b) (u0 a) := ⟨hend.le, hstart.le⟩
  obtain ⟨s, hs, hs0⟩ :=
    intermediate_value_Icc' hab hc.continuousOn hzero
  refine ⟨s, hs, ?_⟩
  unfold mnorm
  rw [hs0]
  nlinarith [sq_nonneg (u1 s), sq_nonneg (u2 s), sq_nonneg (u3 s)]

/-- **Corollary (fixed-norm time field).** If the time field is held at unit
timelike norm everywhere (as in Einstein-aether), it can never flip from future
to past along a continuous path. -/
theorem unit_field_cannot_flip (a b : ℝ) (hab : a ≤ b)
    (u0 u1 u2 u3 : ℝ → ℝ) (hc : Continuous u0)
    (hunit : ∀ s, mnorm (u0 s) (u1 s) (u2 s) (u3 s) = -1)
    (hstart : 0 < u0 a) : 0 < u0 b := by
  by_contra hneg
  replace hneg := not_lt.mp hneg
  rcases hneg.lt_or_eq with hlt | heq
  · obtain ⟨s, -, hs⟩ := flip_needs_seam a b hab u0 u1 u2 u3 hc hstart hlt
    have := hunit s
    linarith
  · exact timelike_u0_ne_zero (u1 := u1 b) (u2 := u2 b) (u3 := u3 b)
      (by rw [hunit b]; norm_num) heq
