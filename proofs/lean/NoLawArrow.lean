/-
  NoLawArrow.lean  (core Lean 4, no Mathlib)

  Claim: a time-symmetric law cannot choose the direction of time.
  For any reversible law with a time-reversal symmetry T, and any
  "entropy" h that T leaves unchanged, the time-reverse of every allowed
  history is also an allowed history, and its entropy steps are the
  original steps with the sign flipped and the order reversed.
  So for every history in which h rises, the same law allows one in
  which h falls. Only the choice of history (a boundary condition)
  can pick an arrow; the law cannot.

  This is the formal reason behind "let the dynamics pick the rule":
  the law alone never picks; stability and boundary conditions do.
-/

structure ReversibleLaw (S : Type) where
  step : S → S
  back : S → S
  back_step : ∀ s, back (step s) = s
  step_back : ∀ s, step (back s) = s
  T : S → S
  T_invol : ∀ s, T (T s) = s
  /-- reverse velocities then step forward = step back then reverse -/
  T_sym : ∀ s, T (step s) = back (T s)

variable {S : Type}

/-- A history: one state per tick, each obtained from the last by the law. -/
def IsHistory (L : ReversibleLaw S) (x : Int → S) : Prop :=
  ∀ n : Int, x (n + 1) = L.step (x n)

/-- The time-reversed history: read the old one backward, reversing each state. -/
def rev (L : ReversibleLaw S) (x : Int → S) : Int → S :=
  fun n => L.T (x (-n))

/-- The time-reverse of an allowed history is an allowed history. -/
theorem rev_isHistory (L : ReversibleLaw S) (x : Int → S)
    (hx : IsHistory L x) : IsHistory L (rev L x) := by
  intro n
  unfold rev
  have e1 : -(n + 1) + 1 = -n := by omega
  have hstep : x (-n) = L.step (x (-(n + 1))) := by
    have := hx (-(n + 1))
    rw [e1] at this
    exact this
  rw [hstep, L.T_sym, L.step_back]

/-- Reversing twice gives back the original history. -/
theorem rev_rev (L : ReversibleLaw S) (x : Int → S) : rev L (rev L x) = x := by
  funext n
  unfold rev
  rw [L.T_invol]
  have : -(-n) = n := by omega
  rw [this]

/-- Entropy step at tick n. -/
def dS (h : S → Int) (x : Int → S) (n : Int) : Int := h (x (n + 1)) - h (x n)

/-- If h does not see the reversal, every entropy step of the reversed
    history is minus a step of the original. -/
theorem rev_flips_arrow (L : ReversibleLaw S) (h : S → Int)
    (hT : ∀ s, h (L.T s) = h s) (x : Int → S) (n : Int) :
    dS h (rev L x) n = - dS h x (-(n + 1)) := by
  unfold dS rev
  rw [hT, hT]
  have e1 : -(n + 1) + 1 = -n := by omega
  rw [e1]
  omega

/-- Main statement: whenever the law allows a history whose entropy rises at
    every tick, it also allows one whose entropy falls at every tick. -/
theorem law_cannot_pick_arrow (L : ReversibleLaw S) (h : S → Int)
    (hT : ∀ s, h (L.T s) = h s) (x : Int → S) (hx : IsHistory L x)
    (rising : ∀ n, dS h x n > 0) :
    ∃ y : Int → S, IsHistory L y ∧ ∀ n, dS h y n < 0 := by
  refine ⟨rev L x, rev_isHistory L x hx, ?_⟩
  intro n
  rw [rev_flips_arrow L h hT x n]
  have := rising (-(n + 1))
  omega

#print axioms law_cannot_pick_arrow
#print axioms rev_rev
