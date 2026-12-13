/-
  WhyThree.lean  (Phase 9a: what could make space come out 3D?)

  Core Lean 4.15, no Mathlib:  lean proofs/lean/WhyThree.lean

  What is proved is the arithmetic and logic behind each candidate. The physics that feeds it
  (which objects must meet, what counts as a swirl, the published small-scale rules) is
  labelled in docs/phase9a-why-3d.md.

  1. swirl_axis_iff: a rotation in d dims has d(d-1)/2 numbers; it equals a vector (an axis,
     a pole) exactly when d = 0 or d = 3.
  2. neighbours_coincidence, owned_links_match: 2d cubic neighbours = d(d+1)/2 tensor numbers
     only at d = 3, but the d links a block owns match only at d = 1 (red team).
  3. selfdual_iff, maxwell_scale_free_iff: 2-forms dual to 2-forms, and a scale-free Maxwell
     coupling, both exactly at D = 4.
  4. forman_flat: the augmented Forman curvature of every edge of the cubic grid Z^d is 0 for
     every d, so 'flat space' (vacuum gravity on the network) selects no dimension.
  5. worldsheets_meet_iff, walkers_meet_iff: generic meeting of two 2D worldsheets in d+1
     dimensions needs d <= 3; walkers in K-1 large directions are sure to meet only for K <= 3.
  6. torus_triangles, strip_sum: a closed triangulated torus has F = 2V; a foliated (CDT)
     history with slice lengths l_t has exactly 2 * sum l_t triangles.
  7. calm_iff_le_three, collapse_filter_not_three: 'stable orbits or no pull at all' holds
     exactly for d <= 3, so the collapse filter keeps 1, 2 and 3 and cannot single out 3.
  8. structure_law_dominates: a patch that doubles each step overtakes any fixed multiple of a
     patch that does not grow.
  9. half_dimension_iff: asymptotic-safety halving D/2 equals 2 only for D = 4;
     horava_two: 1 + d/d = 2 for every d >= 1.
-/

/-! ## 1. Swirls with an axis -/

theorem swirl_axis_iff (d : Nat) : d * (d - 1) = 2 * d ↔ d = 0 ∨ d = 3 := by
  constructor
  · intro h
    rcases Nat.lt_or_ge d 4 with hd | hd
    · have : d = 0 ∨ d = 1 ∨ d = 2 ∨ d = 3 := by omega
      rcases this with rfl | rfl | rfl | rfl <;> simp_all
    · exfalso
      have h1 : 3 ≤ d - 1 := by omega
      have h2 : d * 3 ≤ d * (d - 1) := Nat.mul_le_mul_left d h1
      generalize d * (d - 1) = p at h h2
      omega
  · rintro (rfl | rfl) <;> rfl

/-! ## 2. The neighbours coincidence and its red team -/

theorem neighbours_coincidence (d : Nat) : d * (d + 1) = 2 * (2 * d) ↔ d = 0 ∨ d = 3 := by
  constructor
  · intro h
    rcases Nat.lt_or_ge d 4 with hd | hd
    · have : d = 0 ∨ d = 1 ∨ d = 2 ∨ d = 3 := by omega
      rcases this with rfl | rfl | rfl | rfl <;> simp_all
    · exfalso
      have h1 : 5 ≤ d + 1 := by omega
      have h2 : d * 5 ≤ d * (d + 1) := Nat.mul_le_mul_left d h1
      generalize d * (d + 1) = p at h h2
      omega
  · rintro (rfl | rfl) <;> rfl

theorem owned_links_match (d : Nat) : d * (d + 1) = 2 * d ↔ d = 0 ∨ d = 1 := by
  constructor
  · intro h
    rcases Nat.lt_or_ge d 2 with hd | hd
    · omega
    · exfalso
      have h1 : 3 ≤ d + 1 := by omega
      have h2 : d * 3 ≤ d * (d + 1) := Nat.mul_le_mul_left d h1
      generalize d * (d + 1) = p at h h2
      omega
  · rintro (rfl | rfl) <;> rfl

/-! ## 3. Four-dimensional coincidences -/

/-- The Hodge dual of a 2-form in D dimensions is a (D-2)-form. -/
theorem selfdual_iff (D : Nat) (h : 2 ≤ D) : D - 2 = 2 ↔ D = 4 := by omega

/-- Mass dimension of the Maxwell coupling e^2 is 4 - D. -/
theorem maxwell_scale_free_iff (D : Int) : 4 - D = 0 ↔ D = 4 := by omega

/-! ## 4. Flat grids in every dimension -/

/-- Augmented Forman curvature F(e) = 4 - deg u - deg v + 3 (triangles) + 2 (squares).
On Z^d: deg = 2d, no triangles, each edge lies in 2(d-1) squares. -/
theorem forman_flat (d : Int) : 4 - 2*d - 2*d + 3*0 + 2*(2*(d - 1)) = 0 := by omega

/-! ## 5. Meeting rules -/

/-- Two surfaces of dimension 2 generically meet in a space of dimension n iff 2 + 2 >= n;
worldsheets of strings in d space dimensions live in n = d + 1. -/
theorem worldsheets_meet_iff (d : Nat) : d + 1 ≤ 2 + 2 ↔ d ≤ 3 := by omega

/-- With K large directions, a thread wound around one of them moves in the other K - 1;
walkers there are sure to meet only when K - 1 <= 2 (Polya). -/
theorem walkers_meet_iff (K : Nat) (hK : 1 ≤ K) : K - 1 ≤ 2 ↔ K ≤ 3 := by omega

/-! ## 6. Counting in a foliated (CDT) history -/

theorem torus_triangles (V E F : Int) (euler : V - E + F = 0) (edges : 2*E = 3*F) : F = 2*V := by
  omega

def ssum (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => ssum f n + f n

theorem ssum_add (f g : Nat → Nat) (T : Nat) :
    ssum (fun t => f t + g t) T = ssum f T + ssum g T := by
  induction T with
  | zero => rfl
  | succ n ih => simp only [ssum]; omega

theorem shift_sum (l : Nat → Nat) (T : Nat) :
    ssum (fun t => l (t + 1)) T + l 0 = ssum l T + l T := by
  induction T with
  | zero => simp [ssum]
  | succ n ih => simp only [ssum]; omega

/-- Strip t between slices t and t+1 holds l_t + l_(t+1) triangles. With periodic time
(l_T = l_0) the whole history holds exactly 2 * (total slice length) triangles. -/
theorem strip_sum (l : Nat → Nat) (T : Nat) (hp : l T = l 0) :
    ssum (fun t => l t + l (t + 1)) T = 2 * ssum l T := by
  have h1 := ssum_add l (fun t => l (t + 1)) T
  have h2 := shift_sum l T
  simp only at h1
  omega

/-! ## 7. The collapse filter keeps 1, 2 and 3 -/

/-- 'Calm': no Newtonian pull at all (d <= 2 with the full tensor, Phase 8) or stable circular
orbits (curvature (d-2)(2-(d-2)) > 0, Phase 8). -/
def calm (d : Int) : Prop := d ≤ 2 ∨ 0 < (d - 2) * (2 - (d - 2))

theorem calm_iff_le_three (d : Int) : calm d ↔ d ≤ 3 := by
  unfold calm
  constructor
  · rintro (h | h)
    · omega
    · rcases (show d ≤ 3 ∨ d = 4 ∨ 5 ≤ d by omega) with h3 | h4 | h5
      · exact h3
      · subst h4; simp at h
      · exfalso
        have a : 0 < d - 2 := by omega
        have b : 2 - (d - 2) < 0 := by omega
        have c := Int.mul_neg_of_pos_of_neg a b
        omega
  · intro h
    rcases (show d ≤ 2 ∨ d = 3 by omega) with h2 | h3
    · exact Or.inl h2
    · subst h3; right; decide

theorem collapse_filter_not_three : ¬ (∀ d : Int, calm d ↔ d = 3) := by
  intro h
  have := (h 2).mp (Or.inl (by omega))
  omega

/-! ## 8. A growth law that rewards structure wins (and is put in by hand) -/

theorem lt_two_pow' (n : Nat) : n < 2 ^ n := by
  induction n with
  | zero => decide
  | succ k ih =>
    rw [Nat.pow_succ]
    omega

theorem structure_law_dominates (x y M : Nat) (hx : 0 < x) : ∃ n, M * y < 2 ^ n * x := by
  refine ⟨M * y, ?_⟩
  have h1 : M * y < 2 ^ (M * y) := lt_two_pow' (M * y)
  have h2 : 2 ^ (M * y) ≤ 2 ^ (M * y) * x := Nat.le_mul_of_pos_right _ hx
  omega

/-! ## 9. Published small-scale rules -/

theorem half_dimension_iff (D : Nat) : (D % 2 = 0 ∧ D / 2 = 2) ↔ D = 4 := by omega

theorem horava_two (d : Nat) (h : 1 ≤ d) : 1 + d / d = 2 := by
  rw [Nat.div_self (by omega)]

#print axioms swirl_axis_iff
#print axioms neighbours_coincidence
#print axioms owned_links_match
#print axioms forman_flat
#print axioms worldsheets_meet_iff
#print axioms torus_triangles
#print axioms strip_sum
#print axioms calm_iff_le_three
#print axioms collapse_filter_not_three
#print axioms structure_law_dominates
#print axioms half_dimension_iff
#print axioms horava_two
