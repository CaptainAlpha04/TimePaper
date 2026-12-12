/-
Phase 9b: looking for a testable prediction of the growing grid.
Core Lean 4.15, no Mathlib:  lean proofs/lean/Prediction.lean

1. A mirror-symmetric grid rule has no odd moments, so its dispersion has only even powers
   of the wave number: no linear (n = 1) energy-dependent speed of light, only n = 2.
2. Free-running clocks: the count after n independent +1 or -1 steps has mean 0 and mean
   square exactly n (spread sqrt n). This is the counting noise behind Sorkin's
   fluctuating cosmological constant and behind the "independent Poisson clocks" variant.
3. Polarization counting for a tensor per block: a gauge-invariant rule leaves D(D-3)/2
   modes; dropping the gauge symmetry (a massive spin-2 field) adds exactly D - 1 more
   (3 extra polarizations in 3+1), which gravitational-wave data constrain.
-/

/-! ## 1. Symmetric stencils: no odd powers -/

/-- integer power, defined by hand so the proofs need no library lemmas -/
def ipow (x : Int) : Nat → Int
  | 0 => 1
  | n + 1 => x * ipow x n

theorem ipow_neg_even (j : Int) (m : Nat) : ipow (-j) (2 * m) = ipow j (2 * m) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    have h : 2 * (m + 1) = (2 * m + 1) + 1 := by omega
    rw [h]
    show (-j) * ((-j) * ipow (-j) (2 * m)) = j * (j * ipow j (2 * m))
    rw [ih, Int.neg_mul, Int.neg_mul, Int.mul_neg, Int.neg_neg]

theorem ipow_neg_odd (j : Int) (m : Nat) : ipow (-j) (2 * m + 1) = - ipow j (2 * m + 1) := by
  show (-j) * ipow (-j) (2 * m) = - (j * ipow j (2 * m))
  rw [ipow_neg_even, Int.neg_mul]

/-- A mirror-symmetric stencil, stored as pairs (offset j, weight c): weight c sits at both
    +j and -j. Its k-th moment is  sum over pairs of  c j^k + c (-j)^k. -/
def moment : List (Int × Int) → Nat → Int
  | [], _ => 0
  | (j, c) :: t, k => c * ipow j k + c * ipow (-j) k + moment t k

/-- Every odd moment of a mirror-symmetric stencil vanishes. The k-th Taylor coefficient of
    the stencil's symbol sum_j c_j e^{i k j} is proportional to the k-th moment, so the
    dispersion relation contains only even powers of the wave number. -/
theorem odd_moment_vanishes (s : List (Int × Int)) (m : Nat) : moment s (2 * m + 1) = 0 := by
  induction s with
  | nil => rfl
  | cons p t ih =>
    obtain ⟨j, c⟩ := p
    show c * ipow j (2 * m + 1) + c * ipow (-j) (2 * m + 1) + moment t (2 * m + 1) = 0
    rw [ih, ipow_neg_odd, Int.mul_neg]
    omega

/-- The leading speed change of a symmetric grid therefore starts at the second power
    (n = 2, quadratic): the linear term is the first moment, which is zero. -/
theorem no_linear_term (s : List (Int × Int)) : moment s 1 = 0 := odd_moment_vanishes s 0

/-! ## 2. Free-running clocks: spread sqrt n -/

/-- all sums of n steps of +1 or -1, one entry per sequence of steps -/
def step : List Int → List Int
  | [] => []
  | s :: t => (s + 1) :: (s - 1) :: step t

def walks : Nat → List Int
  | 0 => [0]
  | n + 1 => step (walks n)

def lsum : List Int → Int
  | [] => 0
  | x :: t => x + lsum t

def lsq : List Int → Int
  | [] => 0
  | x :: t => x * x + lsq t

def len : List Int → Int
  | [] => 0
  | _ :: t => 1 + len t

theorem step_len (l : List Int) : len (step l) = 2 * len l := by
  induction l with
  | nil => rfl
  | cons s t ih => show 1 + (1 + len (step t)) = 2 * (1 + len t); rw [ih]; omega

theorem step_sum (l : List Int) : lsum (step l) = 2 * lsum l := by
  induction l with
  | nil => rfl
  | cons s t ih => show (s + 1) + ((s - 1) + lsum (step t)) = 2 * (s + lsum t); rw [ih]; omega

theorem step_sq (l : List Int) : lsq (step l) = 2 * lsq l + 2 * len l := by
  induction l with
  | nil => rfl
  | cons s t ih =>
    show (s + 1) * (s + 1) + ((s - 1) * (s - 1) + lsq (step t)) = 2 * (s * s + lsq t) + 2 * (1 + len t)
    rw [ih]
    simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_one, Int.one_mul]
    omega

/-- number of step sequences of length n, written as a plain recursion: 2^n -/
def two_pow : Nat → Int
  | 0 => 1
  | n + 1 => 2 * two_pow n

theorem walks_len (n : Nat) : len (walks n) = two_pow n := by
  induction n with
  | zero => rfl
  | succ n ih => show len (step (walks n)) = 2 * two_pow n; rw [step_len, ih]

/-- the mean count change is zero -/
theorem walks_mean_zero (n : Nat) : lsum (walks n) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => show lsum (step (walks n)) = 0; rw [step_sum, ih]; rfl

/-- the mean square is exactly n: summed over all 2^n sequences, sum of squares = n 2^n.
    So independent ticking spreads the count by sqrt n (random walk, exponent 1/2). -/
theorem walks_mean_square (n : Nat) : lsq (walks n) = (n : Int) * two_pow n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    show lsq (step (walks n)) = ((n + 1 : Nat) : Int) * (2 * two_pow n)
    rw [step_sq, ih, walks_len]
    simp only [Int.natCast_add, Int.add_mul, Int.mul_add, Int.one_mul, Int.mul_one]
    have : (2 : Int) * two_pow n = two_pow n + two_pow n := by omega
    rw [Int.mul_comm 2 (↑n * two_pow n), Int.mul_assoc, Int.mul_comm (two_pow n) 2]
    omega

/-! ## 3. Polarizations of a tensor per block -/

/-- gauge-invariant (massless) spin-2 modes in D spacetime dimensions, doubled: D(D-3) -/
def massless2 (D : Int) : Int := D * (D - 3)
/-- massive spin-2 (no gauge symmetry, Fierz-Pauli) modes, doubled: (D+1)(D-2) -/
def massive2 (D : Int) : Int := (D + 1) * (D - 2)
/-- independent components of a symmetric tensor, doubled: D(D+1) -/
def components2 (D : Int) : Int := D * (D + 1)

/-- dropping the gauge symmetry adds exactly D - 1 modes -/
theorem extra_modes (D : Int) : massive2 D = massless2 D + 2 * (D - 1) := by
  unfold massive2 massless2
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_one, Int.one_mul]
  omega

/-- the gauge symmetry removes 2D of the D(D+1)/2 components (D gauge choices + D constraints) -/
theorem gauge_removes (D : Int) : components2 D = massless2 D + 2 * (2 * D) := by
  unfold components2 massless2
  simp only [Int.mul_add, Int.mul_sub, Int.mul_one]
  omega

/-- in 3+1: 10 components, 2 gravitational-wave polarizations, 5 without the gauge symmetry -/
theorem four_dims : components2 4 = 2 * 10 ∧ massless2 4 = 2 * 2 ∧ massive2 4 = 2 * 5 := by
  decide

#print axioms odd_moment_vanishes
#print axioms walks_mean_square
#print axioms extra_modes
