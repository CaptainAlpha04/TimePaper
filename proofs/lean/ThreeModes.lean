import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Instances.Real.Lemmas

/-! Ali's three modes: forward, standing still, backward, read as the sign of
`mdot u v` (velocity v measured against the time arrow u). -/

def mnorm (u0 u1 u2 u3 : ℝ) : ℝ := -u0 ^ 2 + u1 ^ 2 + u2 ^ 2 + u3 ^ 2
def mdot (u0 u1 u2 u3 v0 v1 v2 v3 : ℝ) : ℝ := -u0 * v0 + u1 * v1 + u2 * v2 + u3 * v3

/-- A nonzero light ray has nonzero time component. -/
lemma null_time_ne_zero {k0 k1 k2 k3 : ℝ} (hk : mnorm k0 k1 k2 k3 = 0)
    (hne : ¬ (k1 = 0 ∧ k2 = 0 ∧ k3 = 0)) : k0 ≠ 0 := by
  intro h0; unfold mnorm at hk; subst h0
  apply hne
  refine ⟨?_, ?_, ?_⟩ <;> nlinarith [sq_nonneg k1, sq_nonneg k2, sq_nonneg k3]

/-- Light is never "standing still" against a time arrow: a nonzero light ray
always has a nonzero projection on any timelike arrow u. -/
theorem light_not_still (u0 u1 u2 u3 k0 k1 k2 k3 : ℝ)
    (hu : mnorm u0 u1 u2 u3 < 0) (hk : mnorm k0 k1 k2 k3 = 0)
    (hne : ¬ (k1 = 0 ∧ k2 = 0 ∧ k3 = 0)) :
    mdot u0 u1 u2 u3 k0 k1 k2 k3 ≠ 0 := by
  have hk0 := null_time_ne_zero hk hne
  unfold mnorm at hu hk; unfold mdot
  intro h
  have hs : u1 * k1 + u2 * k2 + u3 * k3 = u0 * k0 := by linarith
  have hk0sq : 0 < k0 ^ 2 := by positivity
  -- Cauchy-Schwarz (Lagrange identity) on the spatial parts
  have cs : (u1 * k1 + u2 * k2 + u3 * k3) ^ 2 ≤
      (u1 ^ 2 + u2 ^ 2 + u3 ^ 2) * (k1 ^ 2 + k2 ^ 2 + k3 ^ 2) := by
    nlinarith [sq_nonneg (u1 * k2 - u2 * k1), sq_nonneg (u1 * k3 - u3 * k1),
      sq_nonneg (u2 * k3 - u3 * k2)]
  rw [hs] at cs
  have hk' : k1 ^ 2 + k2 ^ 2 + k3 ^ 2 = k0 ^ 2 := by linarith
  rw [hk'] at cs
  have : (u1 ^ 2 + u2 ^ 2 + u3 ^ 2) * k0 ^ 2 < u0 ^ 2 * k0 ^ 2 :=
    mul_lt_mul_of_pos_right (by linarith) hk0sq
  nlinarith

/-- The same holds for any massive (timelike) velocity: also never "still". -/
theorem massive_not_still (u0 u1 u2 u3 v0 v1 v2 v3 : ℝ)
    (hu : mnorm u0 u1 u2 u3 < 0) (hv : mnorm v0 v1 v2 v3 < 0) :
    mdot u0 u1 u2 u3 v0 v1 v2 v3 ≠ 0 := by
  unfold mnorm at hu hv; unfold mdot
  intro h
  have hs : u1 * v1 + u2 * v2 + u3 * v3 = u0 * v0 := by linarith
  have cs : (u1 * v1 + u2 * v2 + u3 * v3) ^ 2 ≤
      (u1 ^ 2 + u2 ^ 2 + u3 ^ 2) * (v1 ^ 2 + v2 ^ 2 + v3 ^ 2) := by
    nlinarith [sq_nonneg (u1 * v2 - u2 * v1), sq_nonneg (u1 * v3 - u3 * v1),
      sq_nonneg (u2 * v3 - u3 * v2)]
  rw [hs] at cs
  have h1 : u1 ^ 2 + u2 ^ 2 + u3 ^ 2 < u0 ^ 2 := by linarith
  have h2 : v1 ^ 2 + v2 ^ 2 + v3 ^ 2 < v0 ^ 2 := by linarith
  have := mul_lt_mul'' h1 h2 (by positivity) (by positivity)
  nlinarith

/-- "Standing still" does happen where the arrow itself is not timelike,
which the seam theorem says is exactly inside the seam. -/
example : mnorm 0 1 0 0 = 1 ∧ mnorm 1 0 0 0 = -1 ∧ mdot 0 1 0 0 1 0 0 0 = 0 := by
  unfold mnorm mdot; norm_num
