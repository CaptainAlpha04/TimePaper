import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
# A mirrored box undoes a single collision by itself (1D)

Newtonian 1D elastic collision of masses `m₁ m₂ > 0` with velocities `v₁ v₂`.
Mirrors reverse each velocity and keep its size.

* `collide_twice`: colliding twice gives back the original velocities.
* `reverse_collision`: run the collision on the reversed outgoing velocities
  and you get the reversed incoming velocities. So once both particles have
  bounced off their mirrors, their next meeting is the exact reverse event.
* `meeting_point` and `returns_to_start_iff`: for the photon-electron layout
  (units c = 1, electron speed v after the event, box [0, L], event at x0),
  the second meeting is at y = 2L/(1+v) - x0, which equals x0 exactly when
  x0 = L/(1+v).

The relativistic 1D collision is checked numerically in
`analysis/compton/01_box_classical.py` (to about 1e-16).
-/

noncomputable def c1 (m₁ m₂ v₁ v₂ : ℝ) : ℝ := ((m₁ - m₂) * v₁ + 2 * m₂ * v₂) / (m₁ + m₂)
noncomputable def c2 (m₁ m₂ v₁ v₂ : ℝ) : ℝ := ((m₂ - m₁) * v₂ + 2 * m₁ * v₁) / (m₁ + m₂)

theorem momentum_conserved (m₁ m₂ v₁ v₂ : ℝ) (h : m₁ + m₂ ≠ 0) :
    m₁ * c1 m₁ m₂ v₁ v₂ + m₂ * c2 m₁ m₂ v₁ v₂ = m₁ * v₁ + m₂ * v₂ := by
  unfold c1 c2; field_simp; ring

theorem collide_twice (m₁ m₂ v₁ v₂ : ℝ) (h : m₁ + m₂ ≠ 0) :
    c1 m₁ m₂ (c1 m₁ m₂ v₁ v₂) (c2 m₁ m₂ v₁ v₂) = v₁ ∧
    c2 m₁ m₂ (c1 m₁ m₂ v₁ v₂) (c2 m₁ m₂ v₁ v₂) = v₂ := by
  unfold c1 c2
  constructor <;> (field_simp; ring)

theorem reverse_collision (m₁ m₂ v₁ v₂ : ℝ) (h : m₁ + m₂ ≠ 0) :
    c1 m₁ m₂ (-c1 m₁ m₂ v₁ v₂) (-c2 m₁ m₂ v₁ v₂) = -v₁ ∧
    c2 m₁ m₂ (-c1 m₁ m₂ v₁ v₂) (-c2 m₁ m₂ v₁ v₂) = -v₂ := by
  unfold c1 c2
  constructor <;> (field_simp; ring)

/-- Photon leaves x0 going left, reflects at 0: position t - x0.
Electron leaves x0 going right at speed v, reflects at L: position 2L - x0 - v t.
They meet when these agree. -/
theorem meeting_point (L v x0 t : ℝ) (hv : 1 + v ≠ 0)
    (hmeet : t - x0 = 2 * L - x0 - v * t) :
    t - x0 = 2 * L / (1 + v) - x0 := by
  have ht : t = 2 * L / (1 + v) := by
    field_simp
    linarith
  rw [ht]

theorem returns_to_start_iff (L v x0 : ℝ) (hv : 1 + v ≠ 0) :
    2 * L / (1 + v) - x0 = x0 ↔ x0 = L / (1 + v) := by
  constructor
  · intro h
    field_simp at h ⊢
    linarith
  · intro h
    rw [h]
    field_simp
    ring
