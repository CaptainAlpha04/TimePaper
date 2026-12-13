/-
  RippleSqueeze.lean  (core Lean 4, no Mathlib)

  Phase 11: the two-sided squeeze on the number of space directions.

  * `modes`: graviton polarisations in n space directions, (n + 1)(n - 2)/2.
  * `modes_pos_iff`: there is at least one ripple mode exactly when n >= 3.
    (Lower side, Ali's "time's tensor needs room to ripple".)
  * `tt_eq_modes`: the count across one wave, n_T (n_T + 1)/2 - 1 with n_T = n - 1,
    equals (n + 1)(n - 2)/2. The growth rule uses this form.
  * `kk_split`: n large plus k compact directions split the graviton into the n-direction
    graviton, k vectors with n - 1 states and k(k+1)/2 scalars (all scaled by 2).
    Compact directions add no ripple modes of the large space.
  * `window_points`, `window_threads`, `window_membranes`: with the upper side
    "two k-dimensional poles generically meet only if 2(k + 1) >= n + 1", the window
    {n >= 3} and {n <= 2k + 1} is empty for points, exactly {3} for threads,
    {3, 4, 5} for membranes.
  * `walkers_window_empty`: random-walking points meet surely only for n <= 2, which also
    misses n >= 3.
  * `euler_surface`: on a closed triangulated surface (3F = 2E, V - E + F = chi),
    E - 3V = -3 chi: the Regge count of free edge lengths per vertex tends to 0 in 2D.

  Axioms: see the #print axioms lines at the end. No sorry.
-/

def modes (n : Nat) : Nat := (n + 1) * (n - 2) / 2

def tt (m : Nat) : Nat := m * (m + 1) / 2 - 1

theorem modes_small : modes 0 = 0 ∧ modes 1 = 0 ∧ modes 2 = 0 ∧ modes 3 = 2 ∧ modes 4 = 5 := by
  decide

theorem modes_pos_iff (n : Nat) : 0 < modes n ↔ 3 ≤ n := by
  constructor
  · intro h
    match n, h with
    | 0, h => exact absurd h (by decide)
    | 1, h => exact absurd h (by decide)
    | 2, h => exact absurd h (by decide)
    | m + 3, _ => omega
  · intro h
    obtain ⟨m, rfl⟩ : ∃ m, n = m + 3 := ⟨n - 3, by omega⟩
    unfold modes
    have h1 : m + 3 + 1 = m + 4 := rfl
    have h2 : m + 3 - 2 = m + 1 := by omega
    rw [h1, h2]
    have h4 : 4 ≤ (m + 4) * (m + 1) := by
      have := Nat.mul_le_mul (show 4 ≤ m + 4 by omega) (show 1 ≤ m + 1 by omega)
      simpa using this
    have : 2 ≤ (m + 4) * (m + 1) / 2 := (Nat.le_div_iff_mul_le (by decide)).2 (by omega)
    omega

/-- The algebra behind `tt_eq_modes`: (m+1)(m+2) = (m+3) m + 2. -/
theorem prod_shift (m : Nat) : (m + 1) * (m + 2) = (m + 3) * m + 2 := by
  simp only [Nat.add_mul, Nat.mul_add]
  omega

theorem tt_eq_modes (n : Nat) (h : 1 ≤ n) : tt (n - 1) = modes n := by
  match n, h with
  | 1, _ => decide
  | m + 2, _ =>
    unfold tt modes
    have e1 : m + 2 - 1 = m + 1 := by omega
    have e2 : m + 2 - 2 = m := by omega
    have e3 : m + 1 + 1 = m + 2 := rfl
    have e4 : m + 2 + 1 = m + 3 := rfl
    rw [e1, e2, e3, e4, prod_shift]
    have : ((m + 3) * m + 2) / 2 = (m + 3) * m / 2 + 1 := by
      rw [show (m + 3) * m + 2 = (m + 3) * m + 2 * 1 by rfl, Nat.add_mul_div_left _ _ (by decide)]
    rw [this]
    omega

/-- Kaluza-Klein split, scaled by 2 and written with n = m + 2 (n >= 2) to avoid subtraction:
    (n+k+1)(n+k-2) = (n+1)(n-2) + 2k(n-1) + k(k+1). -/
theorem kk_split (m k : Nat) :
    (m + k + 3) * (m + k) = (m + 3) * m + 2 * k * (m + 1) + k * (k + 1) := by
  simp only [Nat.add_mul, Nat.mul_add, Nat.mul_assoc, Nat.mul_comm k m]
  omega

/-- Upper side for k-dimensional poles: their (k+1)-dimensional histories generically meet in
    n + 1 spacetime directions only if 2 (k + 1) >= n + 1. -/
def meets (k n : Nat) : Prop := n + 1 ≤ 2 * (k + 1)

theorem window_points (n : Nat) : ¬ (0 < modes n ∧ meets 0 n) := by
  intro ⟨h1, h2⟩
  have := (modes_pos_iff n).1 h1
  unfold meets at h2
  omega

theorem window_threads (n : Nat) : (0 < modes n ∧ meets 1 n) ↔ n = 3 := by
  rw [modes_pos_iff]
  unfold meets
  omega

theorem window_membranes (n : Nat) : (0 < modes n ∧ meets 2 n) ↔ (n = 3 ∨ n = 4 ∨ n = 5) := by
  rw [modes_pos_iff]
  unfold meets
  omega

/-- Random-walking points meet surely only in n <= 2 space directions (Polya). -/
theorem walkers_window_empty (n : Nat) : ¬ (0 < modes n ∧ n ≤ 2) := by
  intro ⟨h1, h2⟩
  have := (modes_pos_iff n).1 h1
  omega

theorem euler_surface (V E F chi : Int) (h1 : 3 * F = 2 * E) (h2 : V - E + F = chi) :
    E - 3 * V = -3 * chi := by
  omega

#print axioms modes_small
#print axioms modes_pos_iff
#print axioms tt_eq_modes
#print axioms kk_split
#print axioms window_points
#print axioms window_threads
#print axioms window_membranes
#print axioms walkers_window_empty
#print axioms euler_surface
