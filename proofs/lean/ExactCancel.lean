/-
  ExactCancel.lean  (core Lean 4, no Mathlib)

  Phase 13: must the cancellation between births be exact, and which births can cancel?
  docs/phase13-exact-cancellation.md.

  Part A (whole blocks):
  * `residual_quantum`: a whole-number residual that is not zero is at least one whole unit.
    There is no "almost cancelled" on a grid of whole blocks.
  * `sum_second_diff`, `periodic_second_diff_zero`: summed around a closed row, second
    differences add up to zero (telescoping).
  * `slice_sum`: summing a field's second difference along b over a row in a gives the second
    difference along b of the row sums. Together these give the slice identity: summing the
    residual R over a slice at fixed x_r leaves only Delta_r (sum of births along the other
    directions in that slice); births along r drop out.
  * `unit_birth_slices`, `unit_birth_leftover`: with two open directions, one birth along i gives
    slice sums 1, -2, 1 across j that births along j cannot touch, so at least 4 whole units of
    curvature are left over (`natAbs_sum_le`: |sum| <= sum of |.|).

  Part B (the full set of constraints, linearised GR, momentum constraint):
  * `no_ripple_2d`: in 2 open directions a symmetric, traceless stretch pattern that is
    transverse to a nonzero wave vector is zero: two open directions carry no ripple, for any
    wave direction. (`no_ripple_1d` is the trivial 1-direction case.)
  * `ripple_3d`: in 3 directions a nonzero one exists (diag(0, 1, -1) for a wave along the
    first axis). So births can be free only while at least 3 directions are open.
  * `axis_births_generic_zero3`, `axis_births_generic_zero4`, `all_equal_total_zero`: if births
    only stretch along the grid axes (a diagonal pattern), the momentum constraint for a wave
    with every component nonzero forces every axis birth to equal the total, hence zero.
    Births must carry the full tensor at each block (as Phase 7 found for gravity).
  * `axis_wave_is_phase12`: for a wave along one axis r, the momentum constraint on axis births
    is exactly Phase 12's condition (the sum over the other directions vanishes), so Phase 12's
    results stand for those waves.

  Axioms: see the #print axioms lines at the end. No sorry.
-/

/-! ## Part A -/

theorem residual_quantum (r : Int) (h : r ≠ 0) : 1 ≤ r.natAbs :=
  Int.natAbs_pos.mpr h

/-- sum of g 0, ..., g (n-1) -/
def sumTo (g : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => sumTo g n + g n

/-- second difference of a row -/
def d2 (f : Nat → Int) (i : Nat) : Int := f (i + 2) - 2 * f (i + 1) + f i

theorem sum_second_diff (f : Nat → Int) (n : Nat) :
    sumTo (d2 f) n = (f (n + 1) - f n) - (f 1 - f 0) := by
  induction n with
  | zero => simp [sumTo]
  | succ n ih =>
    simp only [sumTo, ih, d2]
    have : n + 1 + 1 = n + 2 := rfl
    rw [this]
    omega

theorem periodic_second_diff_zero (f : Nat → Int) (n : Nat)
    (hp : ∀ i, f (i + n) = f i) : sumTo (d2 f) n = 0 := by
  rw [sum_second_diff]
  have h0 := hp 0
  have h1 := hp 1
  simp only [Nat.zero_add] at h0
  rw [Nat.add_comm 1 n] at h1
  omega

/-- summing a 2-index field over a in a row, then taking the second difference along b,
    is the same as summing the second differences along b -/
theorem slice_sum (f : Nat → Nat → Int) (b n : Nat) :
    sumTo (fun a => f a (b + 2) - 2 * f a (b + 1) + f a b) n
      = sumTo (fun a => f a (b + 2)) n - 2 * sumTo (fun a => f a (b + 1)) n
        + sumTo (fun a => f a b) n := by
  induction n with
  | zero => simp [sumTo]
  | succ n ih =>
    simp only [sumTo, ih]
    omega

/-- one unit birth at slice 1 (rows 0..2 shown): its second difference across j -/
def unitRow (x : Nat) : Int := if x = 1 then 1 else 0

def d2c (f : Nat → Int) (x : Nat) : Int := f (x + 1) - 2 * f x + f (x - 1)

theorem unit_birth_slices :
    d2c unitRow 0 = 1 ∧ d2c unitRow 1 = -2 ∧ d2c unitRow 2 = 1 ∧ d2c unitRow 3 = 0 := by
  decide

theorem natAbs_sum_le (l : List Int) : l.sum.natAbs ≤ (l.map Int.natAbs).sum := by
  induction l with
  | nil => simp
  | cons x rest ih =>
    simp only [List.sum_cons, List.map_cons]
    have := Int.natAbs_add_le x rest.sum
    omega

/-- the slice sums 1, -2, 1 are fixed by the birth along i; whatever the residual inside each
    slice, its total absolute size is at least the size of the slice sum, so >= 1 + 2 + 1 -/
theorem unit_birth_leftover (s0 s1 s2 : List Int)
    (h0 : s0.sum = 1) (h1 : s1.sum = -2) (h2 : s2.sum = 1) :
    4 ≤ (s0.map Int.natAbs).sum + (s1.map Int.natAbs).sum + (s2.map Int.natAbs).sum := by
  have a := natAbs_sum_le s0
  have b := natAbs_sum_le s1
  have c := natAbs_sum_le s2
  rw [h0] at a; rw [h1] at b; rw [h2] at c
  simp at a b c
  omega

/-! ## Part B -/

theorem no_ripple_1d (h11 : Int) (htr : h11 = 0) : h11 = 0 := htr

theorem sq_sum_zero (a b : Int) (h : a * a + b * b = 0) : a = 0 ∧ b = 0 := by
  have ha : ((a.natAbs * a.natAbs : Nat) : Int) = a * a := Int.natAbs_mul_self
  have hb : ((b.natAbs * b.natAbs : Nat) : Int) = b * b := Int.natAbs_mul_self
  have hn : a.natAbs * a.natAbs + b.natAbs * b.natAbs = 0 := by omega
  have h1 : a.natAbs * a.natAbs = 0 := by omega
  have h2 : b.natAbs * b.natAbs = 0 := by omega
  have z1 : a.natAbs = 0 := by
    rcases Nat.mul_eq_zero.mp h1 with x | x <;> exact x
  have z2 : b.natAbs = 0 := by
    rcases Nat.mul_eq_zero.mp h2 with x | x <;> exact x
  exact ⟨Int.natAbs_eq_zero.mp z1, Int.natAbs_eq_zero.mp z2⟩

/-- 2 open directions: symmetric [[h11, h12], [h12, h22]], traceless, with h k = 0 for a
    nonzero wave vector k = (k1, k2): then h = 0 -/
theorem no_ripple_2d (h11 h12 h22 k1 k2 : Int)
    (hk : ¬ (k1 = 0 ∧ k2 = 0))
    (t1 : h11 * k1 + h12 * k2 = 0) (t2 : h12 * k1 + h22 * k2 = 0) (tr : h11 + h22 = 0) :
    h11 = 0 ∧ h12 = 0 ∧ h22 = 0 := by
  have h22e : h22 = -h11 := by omega
  subst h22e
  -- h11 (k1^2 + k2^2) = 0 and h12 (k1^2 + k2^2) = 0
  have e11 : h11 * (k1 * k1 + k2 * k2) = 0 := by
    have : h11 * (k1 * k1 + k2 * k2) = (h11 * k1 + h12 * k2) * k1 - (h12 * k1 + -h11 * k2) * k2 := by
      simp only [Int.mul_add, Int.add_mul, Int.sub_eq_add_neg, Int.neg_mul, Int.mul_neg,
        Int.mul_assoc, Int.mul_comm k2 k1]
      omega
    rw [this, t1, t2]; simp
  have e12 : h12 * (k1 * k1 + k2 * k2) = 0 := by
    have : h12 * (k1 * k1 + k2 * k2) = (h11 * k1 + h12 * k2) * k2 + (h12 * k1 + -h11 * k2) * k1 := by
      simp only [Int.mul_add, Int.add_mul, Int.neg_mul, Int.mul_assoc, Int.mul_comm k2 k1]
      omega
    rw [this, t1, t2]; simp
  have hs : k1 * k1 + k2 * k2 ≠ 0 := fun h0 => hk (sq_sum_zero k1 k2 h0)
  rcases Int.mul_eq_zero.mp e11 with a | a
  · rcases Int.mul_eq_zero.mp e12 with b | b
    · exact ⟨a, b, by omega⟩
    · exact absurd b hs
  · exact absurd a hs

/-- 3 directions: a nonzero ripple for a wave along the first axis -/
theorem ripple_3d :
    let h : Fin 3 → Fin 3 → Int := fun a b => if a = b then (if a = 1 then 1 else if a = 2 then -1 else 0) else 0
    let k : Fin 3 → Int := fun a => if a = 0 then 1 else 0
    (∀ a b, h a b = h b a) ∧ (h 0 0 + h 1 1 + h 2 2 = 0) ∧
    (∀ a, h a 0 * k 0 + h a 1 * k 1 + h a 2 * k 2 = 0) ∧ h 1 1 ≠ 0 := by
  decide

/-- axis-only births e = diag(e1, e2, e3), wave with every component nonzero: the momentum
    constraint k_a e_a = k_a (e1 + e2 + e3) gives e_a = total for each a, hence all zero -/
theorem axis_births_generic_zero3 (e1 e2 e3 : Int)
    (h1 : e1 = e1 + e2 + e3) (h2 : e2 = e1 + e2 + e3) (h3 : e3 = e1 + e2 + e3) :
    e1 = 0 ∧ e2 = 0 ∧ e3 = 0 := by
  omega

theorem axis_births_generic_zero4 (e1 e2 e3 e4 : Int)
    (h1 : e1 = e1 + e2 + e3 + e4) (h2 : e2 = e1 + e2 + e3 + e4)
    (h3 : e3 = e1 + e2 + e3 + e4) (h4 : e4 = e1 + e2 + e3 + e4) :
    e1 = 0 ∧ e2 = 0 ∧ e3 = 0 ∧ e4 = 0 := by
  omega

/-- any number n >= 2 of directions: if every axis birth equals the total T, then T = n T, so
    T = 0 and every axis birth is 0 -/
theorem all_equal_total_zero (n : Nat) (hn : 2 ≤ n) (T : Int) (h : T = (n : Int) * T) : T = 0 := by
  have h' : ((n : Int) - 1) * T = 0 := by
    rw [Int.sub_mul, Int.one_mul]; omega
  rcases Int.mul_eq_zero.mp h' with a | a
  · omega
  · exact a

/-- the momentum constraint component a reads k_a e_a = k_a (total); with k_a ≠ 0 it fixes e_a -/
theorem cancel_component (ka ea T : Int) (hk : ka ≠ 0) (h : ka * ea = ka * T) : ea = T :=
  Int.eq_of_mul_eq_mul_left hk h

/-- a wave along axis 1 of 3: only component 1 of the momentum constraint is nontrivial, and it
    says e2 + e3 = 0, Phase 12's condition; (0, 1, -1) satisfies it -/
theorem axis_wave_is_phase12 (e1 e2 e3 : Int) :
    (1 * e1 = 1 * (e1 + e2 + e3)) ↔ e2 + e3 = 0 := by
  omega

example : (1 : Int) * 0 = 1 * (0 + 1 + -1) := by decide

#print axioms residual_quantum
#print axioms periodic_second_diff_zero
#print axioms slice_sum
#print axioms unit_birth_slices
#print axioms unit_birth_leftover
#print axioms sq_sum_zero
#print axioms no_ripple_2d
#print axioms ripple_3d
#print axioms axis_births_generic_zero3
#print axioms axis_births_generic_zero4
#print axioms all_equal_total_zero
#print axioms cancel_component
#print axioms axis_wave_is_phase12
