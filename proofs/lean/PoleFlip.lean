/-
  PoleFlip.lean  (core Lean 4, no Mathlib)

  Phase 15: every new block is one flip of Ali's two-state pole. docs/phase15-pole-flip.md.

  Counting (part A):
  * `two_state_channels`: a two-state pole has 2 real flip channels (n(n - 1) for n states).
  * `modes_ge_five`: in 4 or more large directions a ripple has at least 5 shapes per wave.
  * `exactly_three`: births need ripples (at least one shape, Phase 13) and one two-state flip feeds
    at most 2 shapes: 0 < modes m <= 2 iff m = 3.
  * `only_two_states`: among n-state poles, only n = 2 gives exactly 3 (modes 3 <= n(n-1) < modes 4).
  * `poles_per_birth`: with k two-state poles flipping per birth (2k channels), 3 needs k = 1 or 2.
  * `cap_examples`: 3 states give 4 large directions, 4 states give 5.

  Handedness (part B):
  * `turn_commutes`: a rotation about the thread (any c, s) commutes with the thread's turn J, so it
    keeps a right screw right.
  * `end_over_end`: turning the thread end over end (reflection in the plane, c^2 + s^2 = 1) sends
    the turn J to -J while the thread's direction reverses: the same screw (handedness = turn
    relative to direction is kept).
  * `mirror_in_four`: in m >= 4 large directions, the half-turn in the plane (e2, e3) keeps the
    thread e0 fixed and sends the turn X (e1 -> e2) to -X: left and right are one state.
  * `mirror_det_four`, `mirror_det_five`: that half-turn is a rotation (determinant +1).

  Prediction and start (parts C, D):
  * `net_two_values`, `net_bounded`: a toggling two-state pole hands out left and right ripples in
    strict turn; the net handedness after any number of births is 0 or one quantum.
  * `frozen_start`: births only add blocks, so if 4 or more directions are already wider than a
    birth's reach, every later state also has 4 or more, and the flip gate (at most 3) refuses
    every birth forever.

  Axioms: see the #print axioms lines at the end. No sorry.
-/

-- ---------------------------------------------------------------------------------------------
-- A. Counting
-- ---------------------------------------------------------------------------------------------

/-- Real flip channels of an n-state pole: the off-diagonal Hermitian operators. -/
def flipChannels (n : Nat) : Nat := n * (n - 1)

/-- Ripple shapes per wave in m large directions: (m - 2)(m + 1)/2. -/
def modes (m : Nat) : Nat := (m - 2) * (m + 1) / 2

theorem two_state_channels : flipChannels 2 = 2 := by decide

theorem modes_ge_five (m : Nat) (h : 4 ≤ m) : 5 ≤ modes m := by
  unfold modes
  have h1 : 2 * 5 ≤ (m - 2) * (m + 1) := Nat.mul_le_mul (by omega) (by omega)
  omega

theorem modes_small (m : Nat) (h : m ≤ 3) : modes m = if m = 3 then 2 else 0 := by
  match m, h with
  | 0, _ => decide
  | 1, _ => decide
  | 2, _ => decide
  | 3, _ => decide

theorem exactly_three (m : Nat) : (0 < modes m ∧ modes m ≤ flipChannels 2) ↔ m = 3 := by
  constructor
  · intro ⟨hpos, hle⟩
    rw [two_state_channels] at hle
    by_cases h : m ≤ 3
    · rw [modes_small m h] at hpos
      by_cases h3 : m = 3
      · exact h3
      · simp [h3] at hpos
    · have := modes_ge_five m (by omega)
      omega
  · intro h; subst h; decide

theorem only_two_states (n : Nat) :
    (modes 3 ≤ flipChannels n ∧ flipChannels n < modes 4) ↔ n = 2 := by
  have m3 : modes 3 = 2 := by decide
  have m4 : modes 4 = 5 := by decide
  rw [m3, m4]
  unfold flipChannels
  constructor
  · intro ⟨h1, h2⟩
    by_cases hn : n ≤ 2
    · match n, hn with
      | 0, _ => simp at h1
      | 1, _ => simp at h1
      | 2, _ => rfl
    · have : 3 * 2 ≤ n * (n - 1) := Nat.mul_le_mul (by omega) (by omega)
      omega
  · intro h; subst h; decide

theorem poles_per_birth (k : Nat) :
    (modes 3 ≤ 2 * k ∧ 2 * k < modes 4) ↔ (k = 1 ∨ k = 2) := by
  have m3 : modes 3 = 2 := by decide
  have m4 : modes 4 = 5 := by decide
  rw [m3, m4]; omega

/-- Largest m <= 20 whose ripple shapes fit a budget B. -/
def capFor (B : Nat) : Nat :=
  (List.range 21).foldl (fun acc m => if modes m ≤ B then m else acc) 0

theorem cap_examples :
    capFor (flipChannels 2) = 3 ∧ capFor (flipChannels 3) = 4 ∧ capFor (flipChannels 4) = 5 ∧
    capFor 1 = 2 := by decide

-- ---------------------------------------------------------------------------------------------
-- B. Handedness of a screw-like thread
-- ---------------------------------------------------------------------------------------------

/-- 2 x 2 integer matrices as (a, b, c, d) = [[a, b], [c, d]]. -/
abbrev M2 := Int × Int × Int × Int

def mul2 (x y : M2) : M2 :=
  let (a, b, c, d) := x
  let (e, f, g, h) := y
  (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)

def tr2 (x : M2) : M2 := let (a, b, c, d) := x; (a, c, b, d)

/-- The thread's turn in the plane across it: e1 -> e2. -/
def J : M2 := (0, -1, 1, 0)

/-- Rotation about the thread by (c, s) (c^2 + s^2 = 1 for a real rotation; not needed here). -/
def rot (c s : Int) : M2 := (c, -s, s, c)

/-- Turning the thread end over end acts on the plane as a reflection. -/
def refl (c s : Int) : M2 := (c, s, s, -c)

theorem turn_commutes (c s : Int) : mul2 (rot c s) J = mul2 J (rot c s) := by
  simp only [mul2, rot, J, Prod.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> omega

theorem end_over_end (c s : Int) (h : c * c + s * s = 1) :
    mul2 (mul2 (refl c s) J) (tr2 (refl c s)) = (0, 1, -1, 0) := by
  simp only [mul2, refl, J, tr2, Prod.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
  · simp only [Int.mul_zero, Int.mul_one, Int.zero_add, Int.add_zero, Int.mul_neg, Int.neg_mul,
      Int.add_mul, Int.neg_neg]
    try simp only [Int.mul_comm s c]
    omega

/-- The half-turn in the plane (e2, e3) in m >= 4 large directions (diagonal signs). -/
def halfTurn (i : Nat) : Int := if i = 2 ∨ i = 3 then -1 else 1

/-- The thread's turn e1 -> e2 as an m x m matrix (entries by index). -/
def turnX (i j : Nat) : Int :=
  if i = 2 ∧ j = 1 then 1 else if i = 1 ∧ j = 2 then -1 else 0

theorem mirror_in_four (i j : Nat) :
    halfTurn i * halfTurn j * turnX i j = - turnX i j ∧ halfTurn 0 = 1 := by
  refine ⟨?_, by decide⟩
  unfold halfTurn turnX
  by_cases a : i = 2 ∧ j = 1
  · obtain ⟨rfl, rfl⟩ := a; decide
  · by_cases b : i = 1 ∧ j = 2
    · obtain ⟨rfl, rfl⟩ := b; decide
    · simp [a, b]

def detDiag (m : Nat) : Int := (List.range m).foldl (fun acc i => acc * halfTurn i) 1

theorem mirror_det_four : detDiag 4 = 1 := by decide
theorem mirror_det_five : detDiag 5 = 1 := by decide

-- ---------------------------------------------------------------------------------------------
-- C, D. Alternation and the frozen start
-- ---------------------------------------------------------------------------------------------

/-- Handedness of the ripple a flip emits: +1 from the up state, -1 from the down state. -/
def emit (s : Bool) : Int := if s then 1 else -1

/-- Net handedness after N births, starting in state s; each birth toggles the pole. -/
def net : Bool → Nat → Int
  | _, 0 => 0
  | s, N + 1 => emit s + net (!s) N

theorem net_two_values (s : Bool) (N : Nat) : net s N = 0 ∨ net s N = emit s := by
  induction N generalizing s with
  | zero => left; rfl
  | succ N ih =>
    simp only [net]
    rcases ih (!s) with h | h
    · right; rw [h]; omega
    · left; rw [h]; cases s <;> decide

theorem net_bounded (s : Bool) (N : Nat) : -1 ≤ net s N ∧ net s N ≤ 1 := by
  rcases net_two_values s N with h | h <;> rw [h] <;> cases s <;> decide

/-- The flip gate: a birth is allowed only if at most 3 directions are wide after it. -/
def gateOK (wide : Nat) : Prop := wide ≤ 3

theorem frozen_start (w0 w : Nat) (h0 : 4 ≤ w0) (grow : w0 ≤ w) : ¬ gateOK w := by
  unfold gateOK; omega

#print axioms two_state_channels
#print axioms modes_ge_five
#print axioms exactly_three
#print axioms only_two_states
#print axioms poles_per_birth
#print axioms cap_examples
#print axioms turn_commutes
#print axioms end_over_end
#print axioms mirror_in_four
#print axioms mirror_det_four
#print axioms mirror_det_five
#print axioms net_two_values
#print axioms net_bounded
#print axioms frozen_start
