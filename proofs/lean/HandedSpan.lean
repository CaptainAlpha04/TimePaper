/-
  HandedSpan.lean  (Phase 16)

  What this file proves, in plain words, and only this:

  1. `flip_flip_of_zero`: take a body (a list of points, each a vector of integer coordinates).
     If the body never uses axis b (every point has coordinate 0 there), then flipping axis b
     and then axis a does exactly what flipping axis a alone does. Flipping one axis is the
     mirror image. Flipping two axes is a rotation (that last step is a standard fact about
     rotations, not proved here). So a body that leaves one axis unused can be turned into
     its own mirror image: it is not handed in that space.

  2. `mirror_reached`: the same statement for the whole body at once.

  3. `floor_and_cap`: if births need at least 3 open directions (Phase 13's floor) and the
     pole's handedness stops them past the shape's span s, the only number of directions
     both allow is s itself, and that number is 3 exactly when s = 3. This is arithmetic.

  4. `turn_span`: a 1-dimensional thread plus the 2-plane its turn needs spans 3; a point
     plus that plane spans 2, a sheet 4. Arithmetic again.

  Honest label: items 1-2 are Lean-proven statements about coordinate flips; the physics
  reading (pole states are distinct only in the shape's own span) also needs the numerical
  orbit search in analysis/shapes/01_mirror_orbit.py and the rotation fact above.
  Items 3-4 are Lean-proven arithmetic; their physics content is in the assumptions.
  Checked with Lean 4.15.0 core, no Mathlib.
-/

/-- Flip axis `i` of a point with `n` integer coordinates. -/
def flipAx {n : Nat} (i : Fin n) (v : Fin n → Int) : Fin n → Int :=
  fun j => if j = i then -v j else v j

theorem flip_flip_of_zero {n : Nat} (a b : Fin n) (hab : a ≠ b) (v : Fin n → Int)
    (hb : v b = 0) : flipAx a (flipAx b v) = flipAx a v := by
  funext j
  unfold flipAx
  by_cases hja : j = a
  · subst hja
    simp [hab]
  · by_cases hjb : j = b
    · subst hjb
      simp [hja, hb]
    · simp [hja, hjb]

/-- A body is a list of points. -/
def flipBody {n : Nat} (i : Fin n) (P : List (Fin n → Int)) : List (Fin n → Int) :=
  P.map (flipAx i)

theorem mirror_reached {n : Nat} (a b : Fin n) (hab : a ≠ b) (P : List (Fin n → Int))
    (hP : ∀ v ∈ P, v b = 0) : flipBody a (flipBody b P) = flipBody a P := by
  unfold flipBody
  rw [List.map_map]
  apply List.map_congr_left
  intro v hv
  exact flip_flip_of_zero a b hab v (hP v hv)

theorem floor_and_cap (s k : Nat) : (3 ≤ k ∧ k ≤ s ∧ s ≤ k) → (k = 3 ↔ s = 3) := by
  intro ⟨_, h2, h3⟩
  constructor
  · intro hk; omega
  · intro hs; omega

theorem turn_span (p : Nat) : p + 2 = 3 ↔ p = 1 := by omega
