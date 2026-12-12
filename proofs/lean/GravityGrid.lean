/-
  GravityGrid.lean  (core Lean 4, no Mathlib)

  Clean facts behind Phase 7 (gravity in the growing grid).

  * `gauss_telescope`: on a line of blocks, adding up the "imbalance" of every block
    (what the clock-rate rule calls the source) gives exactly the outward flow at the
    two ends. Total source inside = flow through the boundary (Gauss's law). In 3D the
    boundary of a ball grows as r^2, which is why the pull falls as 1/r^2.
  * `wave_rule_moves_at_c`: with Ali's second-order rule
        f(t+2, i) = f(t+1, i-1) + f(t+1, i+1) - f(t, i)
    any left-moving plus right-moving shape g(i - t) + h(i + t) is a solution.
  * `wave_rule_determined`: two solutions that agree on two slices agree forever.
    Together: a change in the clock rates moves exactly one block per tick, unchanged.
  * `pulse_moves_rigidly`: the special case of a single shape moving right.
  * `diffusion_leaves_tail`: with a first-order (diffusion-type) rule a spike does not
    move rigidly: after 2 ticks part of it is still at the start (value 2), where a
    light-speed pulse would have left (value 0).
-/

/-! ### Gauss's law on a line -/

/-- Sum of `f 0 + ... + f (n-1)`. -/
def sumUpTo (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => sumUpTo f n + f n

/-- Imbalance at block i+1: (flow out to the right) minus (flow in from the left). -/
def imbalance (u : Nat → Int) (i : Nat) : Int :=
  (u (i + 2) - u (i + 1)) - (u (i + 1) - u i)

theorem gauss_telescope (u : Nat → Int) (n : Nat) :
    sumUpTo (imbalance u) n = (u (n + 1) - u n) - (u 1 - u 0) := by
  induction n with
  | zero => simp [sumUpTo]
  | succ n ih =>
    simp only [sumUpTo, ih, imbalance]
    have : n + 1 + 1 = n + 2 := rfl
    rw [this]
    omega

/-! ### Ali's second-order rule carries changes at light speed -/

/-- A history `f t i` obeys the second-order rule. -/
def Obeys (f : Nat → Int → Int) : Prop :=
  ∀ t i, f (t + 2) i = f (t + 1) (i - 1) + f (t + 1) (i + 1) - f t i

theorem wave_rule_moves_at_c (g h : Int → Int) :
    Obeys (fun t i => g (i - t) + h (i + t)) := by
  intro t i
  have e1 : i - 1 - ((t + 1 : Nat) : Int) = i - ((t + 2 : Nat) : Int) := by omega
  have e2 : i - 1 + ((t + 1 : Nat) : Int) = i + (t : Int) := by omega
  have e3 : i + 1 - ((t + 1 : Nat) : Int) = i - (t : Int) := by omega
  have e4 : i + 1 + ((t + 1 : Nat) : Int) = i + ((t + 2 : Nat) : Int) := by omega
  simp only [e1, e2, e3, e4]
  omega

theorem wave_rule_determined (f g : Nat → Int → Int) (hf : Obeys f) (hg : Obeys g)
    (h0 : ∀ i, f 0 i = g 0 i) (h1 : ∀ i, f 1 i = g 1 i) :
    ∀ t i, f t i = g t i := by
  have key : ∀ t, (∀ i, f t i = g t i) ∧ (∀ i, f (t + 1) i = g (t + 1) i) := by
    intro t
    induction t with
    | zero => exact ⟨h0, h1⟩
    | succ t ih =>
      refine ⟨ih.2, ?_⟩
      intro i
      rw [hf t i, hg t i, ih.2 (i - 1), ih.2 (i + 1), ih.1 i]
  intro t i
  exact (key t).1 i

/-- A shape g that starts at slice 0 and has moved one block by slice 1 stays exactly
    g (i - t) forever: it moves one block per tick and never changes shape. -/
theorem pulse_moves_rigidly (f : Nat → Int → Int) (g : Int → Int) (hf : Obeys f)
    (h0 : ∀ i, f 0 i = g i) (h1 : ∀ i, f 1 i = g (i - 1)) :
    ∀ t i, f t i = g (i - t) := by
  have hs : Obeys (fun t i => g (i - t) + (fun _ => (0 : Int)) (i + t)) :=
    wave_rule_moves_at_c g (fun _ => 0)
  have hs' : Obeys (fun t i => g (i - t)) := by
    intro t i
    have := hs t i
    simpa using this
  have := wave_rule_determined f (fun t i => g (i - t)) hf hs'
    (by intro i; simp [h0 i]) (by intro i; simp [h1 i])
  intro t i
  exact this t i

/-! ### A first-order (diffusion-type) rule leaves a tail -/

/-- Unnormalised first-order spreading from a single spike at block 0. -/
def spread : Nat → Int → Int
  | 0, i => if i = 0 then 1 else 0
  | t + 1, i => spread t (i - 1) + spread t (i + 1)

theorem diffusion_leaves_tail : spread 2 0 = 2 := by
  simp [spread]

theorem diffusion_leaves_tail_4 : spread 4 0 = 6 := by
  simp [spread]

#print axioms gauss_telescope
#print axioms wave_rule_moves_at_c
#print axioms wave_rule_determined
#print axioms pulse_moves_rigidly
#print axioms diffusion_leaves_tail
