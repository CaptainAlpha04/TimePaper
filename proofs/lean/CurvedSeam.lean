import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Topology.Algebra.Monoid

/-! Seam theorem in curved spacetime, along any path.

In a curved, time-orientable spacetime, along any continuous path s ↦ x(s) we can
pick a continuous orthonormal frame (vierbein) e(s): the metric at x(s) reads
g(v,v) = η(e v, e v) with η = diag(-1,1,1,1), and "future" means the frame's
time component (e v)₀ is positive. Nothing below assumes the metric is flat:
e(s) is an arbitrary continuous matrix field. -/

def mnorm (u0 u1 u2 u3 : ℝ) : ℝ := -u0 ^ 2 + u1 ^ 2 + u2 ^ 2 + u3 ^ 2

/-- frame components of a vector field u along the path -/
def frameComp (e : ℝ → Fin 4 → Fin 4 → ℝ) (u : ℝ → Fin 4 → ℝ) (s : ℝ) (i : Fin 4) : ℝ :=
  ∑ j, e s i j * u s j

/-- the curved metric's norm of u at path point s -/
def gnorm (e : ℝ → Fin 4 → Fin 4 → ℝ) (u : ℝ → Fin 4 → ℝ) (s : ℝ) : ℝ :=
  mnorm (frameComp e u s 0) (frameComp e u s 1) (frameComp e u s 2) (frameComp e u s 3)

lemma frameComp_continuous (e : ℝ → Fin 4 → Fin 4 → ℝ) (u : ℝ → Fin 4 → ℝ)
    (he : ∀ i j, Continuous fun s => e s i j) (hu : ∀ j, Continuous fun s => u s j) (i : Fin 4) :
    Continuous fun s => frameComp e u s i := by
  unfold frameComp
  exact continuous_finsetSum _ fun j _ => (he i j).mul (hu j)

/-- Curved-spacetime seam theorem: if a continuous time field points to the
future at one end of a path and to the past at the other, it stops being
timelike somewhere in between (norm ≥ 0 in the curved metric). -/
theorem curved_flip_needs_seam (a b : ℝ) (hab : a ≤ b)
    (e : ℝ → Fin 4 → Fin 4 → ℝ) (u : ℝ → Fin 4 → ℝ)
    (he : ∀ i j, Continuous fun s => e s i j) (hu : ∀ j, Continuous fun s => u s j)
    (hstart : 0 < frameComp e u a 0) (hend : frameComp e u b 0 < 0) :
    ∃ s ∈ Set.Icc a b, 0 ≤ gnorm e u s := by
  have hc := frameComp_continuous e u he hu 0
  have hzero : (0 : ℝ) ∈ Set.Icc (frameComp e u b 0) (frameComp e u a 0) := ⟨hend.le, hstart.le⟩
  obtain ⟨s, hs, hs0⟩ := intermediate_value_Icc' hab hc.continuousOn hzero
  refine ⟨s, hs, ?_⟩
  unfold gnorm mnorm
  simp only at hs0
  rw [hs0]
  nlinarith [sq_nonneg (frameComp e u s 1), sq_nonneg (frameComp e u s 2),
    sq_nonneg (frameComp e u s 3)]

/-- A unit time field (g(u,u) = -1 everywhere, as in Einstein-aether) can never
flip along any path in a curved spacetime. -/
theorem curved_unit_field_cannot_flip (a b : ℝ) (hab : a ≤ b)
    (e : ℝ → Fin 4 → Fin 4 → ℝ) (u : ℝ → Fin 4 → ℝ)
    (he : ∀ i j, Continuous fun s => e s i j) (hu : ∀ j, Continuous fun s => u s j)
    (hunit : ∀ s, gnorm e u s = -1) (hstart : 0 < frameComp e u a 0) :
    0 < frameComp e u b 0 := by
  by_contra hneg
  replace hneg := not_lt.mp hneg
  rcases hneg.lt_or_eq with hlt | heq
  · obtain ⟨s, -, hs⟩ := curved_flip_needs_seam a b hab e u he hu hstart hlt
    have := hunit s; linarith
  · have h := hunit b
    unfold gnorm mnorm at h
    rw [heq] at h
    nlinarith [sq_nonneg (frameComp e u b 1), sq_nonneg (frameComp e u b 2),
      sq_nonneg (frameComp e u b 3)]

