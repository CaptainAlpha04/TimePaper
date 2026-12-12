import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Instances.Real.Lemmas

/-!
Red-team 3: a continuous flip passes through a region with no unique future.

For L = -(1/4)F^2 - V(A.A) the characteristic cone is g^{mu nu} + (2V''/V') A^mu A^nu
(derived and checked in analysis/redteam/03_hyperbolicity.py). In the rest frame of A,
with W(a0) = V(-a0^2), the cone is Lorentzian (evolution hyperbolic) iff W'(a0) W''(a0) > 0,
for a0 > 0. Here we prove: if the forward vacuum a0 = v is a nondegenerate minimum
(W'(v) = 0, W'' > 0 near v), then just below v we get W' < 0 < W'', so W' W'' < 0
(elliptic), and every continuous path from v to -v visits that band. The potential
is otherwise arbitrary.
-/

theorem elliptic_band_below_vacuum
    (W' W'' : ℝ → ℝ) (v ε : ℝ) (hε : 0 < ε)
    (hd : ∀ x, HasDerivAt W' (W'' x) x)
    (hvac : W' v = 0)
    (hpos : ∀ x ∈ Set.Icc (v - ε) v, 0 < W'' x) :
    ∀ x ∈ Set.Ico (v - ε) v, W' x * W'' x < 0 := by
  intro x hx
  obtain ⟨hx1, hx2⟩ := hx
  have hcont : ContinuousOn W' (Set.Icc x v) :=
    fun y _ => (hd y).continuousAt.continuousWithinAt
  obtain ⟨c, hc, hslope⟩ := exists_hasDerivAt_eq_slope W' W'' hx2 hcont
    (fun y _ => hd y)
  have hcpos : 0 < W'' c := hpos c ⟨by linarith [hc.1], le_of_lt hc.2⟩
  have hxpos : 0 < W'' x := hpos x ⟨hx1, le_of_lt hx2⟩
  have hvx : 0 < v - x := by linarith
  rw [hvac] at hslope
  have hW'x : W' x < 0 := by
    have h := hslope
    rw [eq_div_iff (ne_of_gt hvx)] at h
    nlinarith
  nlinarith

theorem flip_crosses_elliptic_band
    (W' W'' : ℝ → ℝ) (v ε : ℝ) (hε : 0 < ε) (hεv : ε < v)
    (hd : ∀ x, HasDerivAt W' (W'' x) x)
    (hvac : W' v = 0)
    (hpos : ∀ x ∈ Set.Icc (v - ε) v, 0 < W'' x)
    (a : ℝ → ℝ) (ha : Continuous a) (s1 s2 : ℝ) (hs : s1 ≤ s2)
    (hstart : a s1 = v) (hend : a s2 = -v) :
    ∃ s ∈ Set.Icc s1 s2, 0 < a s ∧ W' (a s) * W'' (a s) < 0 := by
  have hmid : v - ε / 2 ∈ Set.Icc (a s2) (a s1) := by
    rw [hstart, hend]; constructor <;> linarith
  obtain ⟨s, hsI, hseq⟩ := intermediate_value_Icc' hs ha.continuousOn hmid
  refine ⟨s, hsI, by rw [hseq]; linarith, ?_⟩
  rw [hseq]
  exact elliptic_band_below_vacuum W' W'' v ε hε hd hvac hpos _ ⟨by linarith, by linarith⟩

#print axioms flip_crosses_elliptic_band
