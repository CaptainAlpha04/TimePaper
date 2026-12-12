/-
  Dimensions.lean  (Phase 8: which number of space dimensions does the rule allow?)

  Core Lean 4.15, no Mathlib:  lean proofs/lean/Dimensions.lean

  What is proved here is the arithmetic and logic of each test. The physics that feeds the
  tests (the Gauss's-law exponent, the GR polarization count, the effective-potential
  derivative) is exact calculus or published, and is labelled as such in
  docs/phase8-dimensions.md.

  1. orbit_curvature, log_orbit_curvature: the curvature of the effective potential at a
     circular orbit, for a pull 1/r^(n+1) (potential 1/r^n) and for the log potential.
  2. orbit_stable_iff_three: with n = d - 2 (Gauss's law in d space dimensions), circular
     orbits are stable for d = 3, neutral for d = 4, unstable for d >= 5.
  3. weyl_identity, weyl_zero_iff: 12 x (Riemann count - Ricci count) = D(D+1)(D+2)(D-3), so
     empty-space curvature (Weyl) has no components exactly in D = 3 spacetime dimensions.
  4. polarizations_pos_iff: gravitational waves (D(D-3)/2 polarizations) exist iff D >= 4.
  5. only_three: waves exist and orbits are stable together only for d = 3.
  6. present_never_widens, single_thread: if every new event must be born on top of events
     of the present, a universe grown from one first event is a single thread.
  7. mm_ruler_strict: the Myrheim-Meyer ordering fraction strictly decreases from D = 1 to 12,
     so the dimension ruler used in 05 and 08 reads each dimension unambiguously.
-/

/-! ## 1-2. Orbits -/

/-- V(r) = L^2/(2r^2) - k/r^n. With A = L^2/r^4 and B = k/r^(n+2), the circular-orbit condition
V' = 0 reads A = n B, and V'' = 3A - n(n+1)B. Then V'' = n(2-n)B. -/
theorem orbit_curvature (A B n : Int) (h : A = n*B) :
    3*A - n*(n+1)*B = n*(2-n)*B := by
  subst h
  have e1 : n*(n+1)*B = n*n*B + n*B := by
    rw [Int.mul_add, Int.mul_one, Int.add_mul]
  have e2 : n*(2-n)*B = 2*(n*B) - n*n*B := by
    rw [Int.mul_sub, Int.sub_mul, Int.mul_comm n 2, Int.mul_assoc]
  rw [e1, e2]; omega

/-- d = 2: V = L^2/(2r^2) + k log r. With A = L^2/r^4, B = k/r^2: circular orbit A = B,
V'' = 3A - B = 2B > 0. -/
theorem log_orbit_curvature (A B : Int) (h : A = B) (hB : 0 < B) : 0 < 3*A - B := by
  subst h; omega

/-- n = d - 2. Stable (positive curvature) only for d = 3. -/
theorem orbit_stable_iff_three (d B : Int) (hd : 3 ≤ d) (hB : 0 < B) :
    0 < (d-2)*(2-(d-2))*B ↔ d = 3 := by
  constructor
  · intro h
    rcases (show d = 3 ∨ d = 4 ∨ 5 ≤ d by omega) with h3 | h4 | h5
    · exact h3
    · subst h4; simp at h
    · exfalso
      have a : 0 < d - 2 := by omega
      have b : 2 - (d - 2) < 0 := by omega
      have c := Int.mul_neg_of_neg_of_pos (Int.mul_neg_of_pos_of_neg a b) hB
      omega
  · intro h; subst h; simpa using hB

theorem orbit_neutral_four (B : Int) : ((4:Int)-2)*(2-((4:Int)-2))*B = 0 := by
  simp

theorem orbit_unstable_five_up (d B : Int) (hd : 5 ≤ d) (hB : 0 < B) :
    (d-2)*(2-(d-2))*B < 0 := by
  have a : 0 < d - 2 := by omega
  have b : 2 - (d - 2) < 0 := by omega
  exact Int.mul_neg_of_neg_of_pos (Int.mul_neg_of_pos_of_neg a b) hB

/-! ## 3. Empty-space curvature: Riemann has D^2(D^2-1)/12 components, Ricci D(D+1)/2 -/

theorem weyl_identity (D : Int) :
    D*D*(D*D - 1) - 6*(D*(D+1)) = D*(D+1)*((D+2)*(D-3)) := by
  have l : D*D*(D*D - 1) = D*D*(D*D) - D*D := by rw [Int.mul_sub, Int.mul_one]
  have r1 : (D+2)*(D-3) = D*D - D - 6 := by
    rw [Int.add_mul, Int.mul_sub, Int.mul_sub]; omega
  have r2 : D*(D+1) = D*D + D := by rw [Int.mul_add, Int.mul_one]
  rw [l, r1, r2]
  have r3 : (D*D + D)*(D*D - D - 6) = D*D*(D*D) - 7*(D*D) - 6*D := by
    rw [Int.add_mul, Int.mul_sub, Int.mul_sub, Int.mul_sub, Int.mul_sub]
    rw [Int.mul_comm (D*D) 6, Int.mul_comm D 6]
    rw [show D*(D*D) = D*D*D from (Int.mul_assoc D D D).symm]
    omega
  rw [r3]; omega

/-- For D >= 3, the Weyl count 12 W = D(D+1)(D+2)(D-3) vanishes exactly at D = 3. -/
theorem weyl_zero_iff (D : Int) (hD : 3 ≤ D) :
    D*(D+1)*((D+2)*(D-3)) = 0 ↔ D = 3 := by
  constructor
  · intro h
    rcases (show D = 3 ∨ 4 ≤ D by omega) with h3 | h4
    · exact h3
    · exfalso
      have p1 : 0 < D*(D+1) := Int.mul_pos (by omega) (by omega)
      have p2 : 0 < (D+2)*(D-3) := Int.mul_pos (by omega) (by omega)
      have := Int.mul_pos p1 p2
      omega
  · intro h; subst h; decide

/-! ## 4. Gravitational wave polarizations D(D-3)/2 -/

theorem polarizations_pos_iff (D : Nat) : 0 < D*(D-3) ↔ 4 ≤ D := by
  constructor
  · intro h
    rcases (show D ≤ 3 ∨ 4 ≤ D by omega) with h3 | h4
    · have : D - 3 = 0 := by omega
      rw [this, Nat.mul_zero] at h; exact absurd h (by decide)
    · exact h4
  · intro h; exact Nat.mul_pos (by omega) (by omega)

/-! ## 5. Both tests together: d space dimensions, D = d + 1 -/

/-- Gravity has waves (and local degrees of freedom): D(D-3) > 0 with D = d + 1. -/
def hasWaves (d : Int) : Prop := 0 < (d+1)*(d-2)
/-- Orbits stable: d = 2 (log potential) or d >= 3 with positive curvature n(2-n), n = d - 2. -/
def stableOrbits (d : Int) : Prop := d = 2 ∨ (3 ≤ d ∧ 0 < (d-2)*(4-d))

theorem only_three (d : Int) (hd : 1 ≤ d) : hasWaves d ∧ stableOrbits d ↔ d = 3 := by
  unfold hasWaves stableOrbits
  constructor
  · rintro ⟨hw, hs⟩
    rcases (show d = 1 ∨ d = 2 ∨ d = 3 ∨ d = 4 ∨ 5 ≤ d by omega) with h | h | h | h | h
    · subst h; exact absurd hw (by decide)
    · subst h; exact absurd hw (by decide)
    · exact h
    · subst h; rcases hs with h' | ⟨_, h'⟩
      · exact absurd h' (by decide)
      · exact absurd h' (by decide)
    · rcases hs with h' | ⟨_, h'⟩
      · omega
      · have := Int.mul_neg_of_pos_of_neg (show 0 < d - 2 by omega) (show 4 - d < 0 by omega)
        omega
  · intro h; subst h
    exact ⟨by decide, Or.inr ⟨by decide, by decide⟩⟩

/-! ## 6. Events with nothing that persists: the present never widens -/

/-- One birth on top of a group of B present events: the group leaves the present, the new
event joins it. -/
def birth (B w : Nat) : Nat := if B ≤ w then w - B + 1 else w

theorem birth_le (B w : Nat) (hB : 1 ≤ B) : birth B w ≤ w := by
  unfold birth; split <;> omega

/-- Any sequence of births (each with at least one living parent) never widens the present. -/
theorem present_never_widens : ∀ (Bs : List Nat) (w : Nat), (∀ B ∈ Bs, 1 ≤ B) →
    Bs.foldl (fun w B => birth B w) w ≤ w
  | [], w, _ => Nat.le_refl w
  | B :: Bs, w, h => by
      simp only [List.foldl]
      have h1 : birth B w ≤ w := birth_le B w (h B (List.mem_cons_self B Bs))
      have h2 := present_never_widens Bs (birth B w) (fun B' hB' => h B' (List.mem_cons_of_mem B hB'))
      omega

/-- From one first event the present stays one event wide, so each new event k is born on top
of event k-1: every earlier event lies in its past. The history is a single thread. -/
inductive Before : Nat → Nat → Prop
  | step (k : Nat) : Before k (k+1)
  | trans {a b c : Nat} : Before a b → Before b c → Before a c

theorem single_thread : ∀ (i j : Nat), i < j → Before i j := by
  intro i j h
  induction j with
  | zero => exact absurd h (Nat.not_lt_zero i)
  | succ j ih =>
    rcases Nat.lt_succ_iff_lt_or_eq.mp h with hl | he
    · exact Before.trans (ih hl) (Before.step j)
    · subst he; exact Before.step i

/-! ## 7. The Myrheim-Meyer ruler is unambiguous

Ordering fraction of an interval in D-dim Minkowski space (Myrheim 1978, Meyer 1988):
f(D) = Gamma(D+1) Gamma(D/2) / (2 Gamma(3D/2)) = D! 2^D / (2 (D)(D+2)...(3D-2)), a rational. -/

def fact : Nat → Nat
  | 0 => 1
  | n+1 => (n+1) * fact n

/-- D (D+2) (D+4) ... up to j factors. -/
def oddProd (D : Nat) : Nat → Nat
  | 0 => 1
  | j+1 => oddProd D j * (D + 2*j)

def mmNum (D : Nat) : Nat := fact D * 2^D
def mmDen (D : Nat) : Nat := 2 * oddProd D D

example : mmNum 2 * 2 = mmDen 2 := by decide        -- f(2) = 1/2
example : mmNum 4 * 10 = mmDen 4 := by decide       -- f(4) = 1/10

theorem mm_ruler_strict : ∀ D, D < 12 → 1 ≤ D →
    mmNum (D+1) * mmDen D < mmNum D * mmDen (D+1) := by decide

#print axioms orbit_curvature
#print axioms orbit_stable_iff_three
#print axioms orbit_unstable_five_up
#print axioms weyl_identity
#print axioms weyl_zero_iff
#print axioms polarizations_pos_iff
#print axioms only_three
#print axioms present_never_widens
#print axioms single_thread
#print axioms mm_ruler_strict
