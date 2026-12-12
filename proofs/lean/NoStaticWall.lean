import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Instances.Real.Lemmas

/-!
Red-team 2: can the seam be the time field's own static wall?

For a static planar configuration the time component a(z) of the field obeys
  a'' = -V'(a)
for every kinetic term in the family (c1 > 0), because a's gradient term has the same
sign as its time-derivative term (the ghost sign). We prove: if the field sits in a
vacuum somewhere (a = v, a' = 0, V v = 0), V 0 > 0 (the zero vector is not a
vacuum), then a never reaches 0, so it can never cross over to -v. No static wall exists.
-/

theorem first_integral_const
    (V V' a a' a'' : ℝ → ℝ)
    (hV : ∀ x, HasDerivAt V (V' x) x)
    (ha : ∀ z, HasDerivAt a (a' z) z)
    (ha' : ∀ z, HasDerivAt a' (a'' z) z)
    (heom : ∀ z, a'' z = -V' (a z)) :
    ∀ z w, (a' z * a' z / 2 + V (a z)) = (a' w * a' w / 2 + V (a w)) := by
  have hE : ∀ z, HasDerivAt (fun z => a' z * a' z / 2 + V (a z))
      (a' z * a'' z + V' (a z) * a' z) z := by
    intro z
    have h1 := ((ha' z).mul (ha' z)).div_const 2
    have h2 := (hV (a z)).comp z (ha z)
    have := h1.add h2
    convert this using 1
    · rfl
    · ring
  have hdiff : Differentiable ℝ (fun z => a' z * a' z / 2 + V (a z)) :=
    fun z => (hE z).differentiableAt
  have hzero : ∀ z, deriv (fun z => a' z * a' z / 2 + V (a z)) z = 0 := by
    intro z
    rw [(hE z).deriv, heom z]; ring
  intro z w
  exact is_const_of_deriv_eq_zero hdiff hzero z w

theorem no_static_wall
    (V V' a a' a'' : ℝ → ℝ) (v : ℝ) (z1 : ℝ)
    (hV : ∀ x, HasDerivAt V (V' x) x)
    (ha : ∀ z, HasDerivAt a (a' z) z)
    (ha' : ∀ z, HasDerivAt a' (a'' z) z)
    (heom : ∀ z, a'' z = -V' (a z))
    (hvac : a z1 = v) (hrest : a' z1 = 0) (hVv : V v = 0)
    (hV0 : 0 < V 0) :
    ∀ z, a z ≠ 0 := by
  intro z hz
  have hc := first_integral_const V V' a a' a'' hV ha ha' heom z z1
  rw [hvac, hrest, hVv, hz] at hc
  have : 0 ≤ a' z * a' z / 2 := by have := mul_self_nonneg (a' z); linarith
  linarith

/-- So a field that is in the forward vacuum somewhere stays forward everywhere:
it can never reach the flipped side. -/
theorem static_field_cannot_flip
    (V V' a a' a'' : ℝ → ℝ) (v : ℝ) (z1 z2 : ℝ) (hv : 0 < v)
    (hV : ∀ x, HasDerivAt V (V' x) x)
    (ha : ∀ z, HasDerivAt a (a' z) z)
    (ha' : ∀ z, HasDerivAt a' (a'' z) z)
    (heom : ∀ z, a'' z = -V' (a z))
    (hvac : a z1 = v) (hrest : a' z1 = 0) (hVv : V v = 0)
    (hV0 : 0 < V 0) :
    0 < a z2 := by
  have hne := no_static_wall V V' a a' a'' v z1 hV ha ha' heom hvac hrest hVv hV0
  have hcont : Continuous a := continuous_iff_continuousAt.2 fun z => (ha z).continuousAt
  by_contra h
  have h2 : a z2 < 0 := lt_of_le_of_ne (not_lt.mp h) (hne z2)
  rcases le_total z1 z2 with hle | hle
  · obtain ⟨c, hc, hc0⟩ := intermediate_value_Icc' hle hcont.continuousOn
      (show (0:ℝ) ∈ Set.Icc (a z2) (a z1) by rw [hvac]; constructor <;> linarith)
    exact hne c hc0
  · obtain ⟨c, hc, hc0⟩ := intermediate_value_Icc hle hcont.continuousOn
      (show (0:ℝ) ∈ Set.Icc (a z2) (a z1) by rw [hvac]; constructor <;> linarith)
    exact hne c hc0

#print axioms static_field_cannot_flip
