import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Topology.Algebra.Monoid

/-! Ali's "egg rewind": an object's own history runs forward, turns back, then
runs forward again (a Z-shaped worldline).

The tangent of a worldline is a vector field along a path, so the seam theorem
applies to it directly. Frame components are taken in an arbitrary continuous
orthonormal frame e(s) along the path (curved spacetime allowed); "future"
means the frame time component is positive. -/

def mnorm (u0 u1 u2 u3 : ℝ) : ℝ := -u0 ^ 2 + u1 ^ 2 + u2 ^ 2 + u3 ^ 2

def frameComp (e : ℝ → Fin 4 → Fin 4 → ℝ) (v : ℝ → Fin 4 → ℝ) (s : ℝ) (i : Fin 4) : ℝ :=
  ∑ j, e s i j * v s j

def gnorm (e : ℝ → Fin 4 → Fin 4 → ℝ) (v : ℝ → Fin 4 → ℝ) (s : ℝ) : ℝ :=
  mnorm (frameComp e v s 0) (frameComp e v s 1) (frameComp e v s 2) (frameComp e v s 3)

lemma frameComp_continuous (e : ℝ → Fin 4 → Fin 4 → ℝ) (v : ℝ → Fin 4 → ℝ)
    (he : ∀ i j, Continuous fun s => e s i j) (hv : ∀ j, Continuous fun s => v s j) (i : Fin 4) :
    Continuous fun s => frameComp e v s i := by
  unfold frameComp
  exact continuous_finsetSum _ fun j _ => (he i j).mul (hv j)

/-- A worldline whose tangent changes continuously and turns from running
forward in time to running backward must have a tangent that is not timelike
(spacelike, light-like or zero) at some point of the turn. -/
theorem z_turn_needs_nontimelike (a b : ℝ) (hab : a ≤ b)
    (e : ℝ → Fin 4 → Fin 4 → ℝ) (v : ℝ → Fin 4 → ℝ)
    (he : ∀ i j, Continuous fun s => e s i j) (hv : ∀ j, Continuous fun s => v s j)
    (hstart : 0 < frameComp e v a 0) (hend : frameComp e v b 0 < 0) :
    ∃ s ∈ Set.Icc a b, 0 ≤ gnorm e v s := by
  have hc := frameComp_continuous e v he hv 0
  have hzero : (0 : ℝ) ∈ Set.Icc (frameComp e v b 0) (frameComp e v a 0) := ⟨hend.le, hstart.le⟩
  obtain ⟨s, hs, hs0⟩ := intermediate_value_Icc' hab hc.continuousOn hzero
  refine ⟨s, hs, ?_⟩
  unfold gnorm mnorm
  simp only at hs0
  rw [hs0]
  nlinarith [sq_nonneg (frameComp e v s 1), sq_nonneg (frameComp e v s 2),
    sq_nonneg (frameComp e v s 3)]

/-- A massive object's worldline is timelike at every point. If its tangent
changes continuously, it can never turn back in time: a Z-shaped history of a
massive object must have a corner (a jump in the tangent). -/
theorem massive_worldline_cannot_turn (a b : ℝ) (hab : a ≤ b)
    (e : ℝ → Fin 4 → Fin 4 → ℝ) (v : ℝ → Fin 4 → ℝ)
    (he : ∀ i j, Continuous fun s => e s i j) (hv : ∀ j, Continuous fun s => v s j)
    (htl : ∀ s, gnorm e v s < 0) (hstart : 0 < frameComp e v a 0) :
    0 < frameComp e v b 0 := by
  by_contra hneg
  replace hneg := not_lt.mp hneg
  rcases hneg.lt_or_eq with hlt | heq
  · obtain ⟨s, -, hs⟩ := z_turn_needs_nontimelike a b hab e v he hv hstart hlt
    have := htl s; linarith
  · have h := htl b
    unfold gnorm mnorm at h
    rw [heq] at h
    nlinarith [sq_nonneg (frameComp e v b 1), sq_nonneg (frameComp e v b 2),
      sq_nonneg (frameComp e v b 3)]

/-- Reverse Cauchy-Schwarz for two future-pointing unit timelike vectors:
p0 q0 - p·q ≥ 1. -/
lemma reverse_cs (p0 p1 p2 p3 q0 q1 q2 q3 : ℝ)
    (hp : p0 ^ 2 - (p1 ^ 2 + p2 ^ 2 + p3 ^ 2) = 1) (hq : q0 ^ 2 - (q1 ^ 2 + q2 ^ 2 + q3 ^ 2) = 1)
    (hp0 : 0 < p0) (hq0 : 0 < q0) :
    1 ≤ p0 * q0 - (p1 * q1 + p2 * q2 + p3 * q3) := by
  set d := p1 * q1 + p2 * q2 + p3 * q3 with hd
  have hpos : 0 < p0 * q0 := mul_pos hp0 hq0
  -- (p0 q0)^2 - (1 + d)^2 = |p - q|^2 + (|p|^2 |q|^2 - d^2) ≥ 0
  have cs : d ^ 2 ≤ (p1 ^ 2 + p2 ^ 2 + p3 ^ 2) * (q1 ^ 2 + q2 ^ 2 + q3 ^ 2) := by
    rw [hd]
    nlinarith [sq_nonneg (p1 * q2 - p2 * q1), sq_nonneg (p1 * q3 - p3 * q1),
      sq_nonneg (p2 * q3 - p3 * q2)]
  have key : (1 + d) ^ 2 ≤ (p0 * q0) ^ 2 := by
    have e1 : (p0 * q0) ^ 2 = (1 + (p1 ^ 2 + p2 ^ 2 + p3 ^ 2)) * (1 + (q1 ^ 2 + q2 ^ 2 + q3 ^ 2)) := by
      rw [mul_pow]; nlinarith [hp, hq]
    rw [e1]
    nlinarith [sq_nonneg (p1 - q1), sq_nonneg (p2 - q2), sq_nonneg (p3 - q3), cs]
  nlinarith [key, hpos, abs_le_of_sq_le_sq' key hpos.le]

/-- The corner of a Z-history read as a meeting of the object (4-velocity p)
and its backward leg (whose energy-momentum, read forward, is q, also future
pointing). The radiation made or used at the corner has invariant mass at least
2m: (p + q)^2 in units of m^2 is at least 4. -/
theorem corner_costs_two_masses (p0 p1 p2 p3 q0 q1 q2 q3 : ℝ)
    (hp : p0 ^ 2 - (p1 ^ 2 + p2 ^ 2 + p3 ^ 2) = 1) (hq : q0 ^ 2 - (q1 ^ 2 + q2 ^ 2 + q3 ^ 2) = 1)
    (hp0 : 0 < p0) (hq0 : 0 < q0) :
    4 ≤ (p0 + q0) ^ 2 - ((p1 + q1) ^ 2 + (p2 + q2) ^ 2 + (p3 + q3) ^ 2) := by
  have h := reverse_cs p0 p1 p2 p3 q0 q1 q2 q3 hp hq hp0 hq0
  nlinarith [h, hp, hq]

#print axioms massive_worldline_cannot_turn
#print axioms corner_costs_two_masses
