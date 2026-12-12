import Mathlib.Basic.Complex.Basic

/-!
# A record that resets every outcome cannot be handed back

The Compton box idea: the field stores the change of an event and, on the flip,
returns matter to its pre-event state whatever the outcome was.

Unitarity says every physical process preserves overlaps between states. We
state only that: `ip` is the overlap of joint (matter + field) states, `U` the
process, and `hU` says `U` keeps overlaps. A joint state "matter in `φ`, field
in `f`" has overlap with "matter in `φ`, field in `g`" equal to the field
overlap `fip f g` when `φ` is normalized (`hprod`).

* `record_left_behind`: if two outcomes with zero overlap are both sent to the
  same matter state `φ`, the field states they leave must also have zero
  overlap. The record stays in the field.
* `no_blank_reset`: so no process can send two different outcomes to the same
  matter state and leave the field blank (the same field state both times).
-/

variable {E F : Type*}

theorem record_left_behind
    (ip : E → E → ℂ) (fip : F → F → ℂ) (U : E → E)
    (hU : ∀ x y, ip (U x) (U y) = ip x y)
    (pair : F → E)   -- "matter in φ, field in f"
    (hprod : ∀ f g, ip (pair f) (pair g) = fip f g)
    (out₁ out₂ : E) (h_orth : ip out₁ out₂ = 0)
    (f₁ f₂ : F) (h₁ : U out₁ = pair f₁) (h₂ : U out₂ = pair f₂) :
    fip f₁ f₂ = 0 := by
  rw [← hprod, ← h₁, ← h₂, hU, h_orth]

theorem no_blank_reset
    (ip : E → E → ℂ) (fip : F → F → ℂ) (U : E → E)
    (hU : ∀ x y, ip (U x) (U y) = ip x y)
    (pair : F → E)
    (hprod : ∀ f g, ip (pair f) (pair g) = fip f g)
    (blank : F) (hblank : fip blank blank = 1)
    (out₁ out₂ : E) (h_orth : ip out₁ out₂ = 0)
    (h₁ : U out₁ = pair blank) (h₂ : U out₂ = pair blank) : False := by
  have h := record_left_behind ip fip U hU pair hprod out₁ out₂ h_orth blank blank h₁ h₂
  rw [hblank] at h
  exact one_ne_zero h
