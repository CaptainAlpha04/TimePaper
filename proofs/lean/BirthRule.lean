/-
  BirthRule.lean  (core Lean 4, no Mathlib)

  Phase 10: the block birth rule. Clean facts behind `analysis/birth/`.

  * `vacuum_birth_empty`, `conserving_birth_empty`: if a birth conserves total
    energy and only the newborn block changes, the newborn carries zero energy.
    "Born empty" follows from conservation; it does not need to be assumed.
  * `copy_creates_energy`: a newborn that copies a block with positive energy
    raises the total. Copy births break conservation.
  * `even_split_most_states`: for a fixed total split between two patches,
    4ab <= (a + b)^2. Splitting evenly maximises the product (a stand-in for the
    number of arrangements), so a birth that leaves the energy unevenly spread
    lowers the coarse entropy below its maximum: room for an arrow.
  * `tilt_relation`: if n_s - 1 = -p eps and n_t = -2 eps (all scaled to integers),
    then p n_t = 2 (n_s - 1). This is the birth-noise relation n_t = (2/p)(n_s - 1).
  * `standard_relation_differs`: in units of 1e-4, with n_s - 1 = -351 and p = 3 the
    birth relation gives n_t = -234. Standard inflation's n_t = -r/8 would then need
    r = 0.187, above the measured bound r < 0.036. The two relations cannot both hold.

  Axioms: see the #print axioms lines at the end. No sorry.
-/

def lsum : List Nat → Nat
  | [] => 0
  | x :: xs => x + lsum xs

theorem lsum_append (xs ys : List Nat) : lsum (xs ++ ys) = lsum xs + lsum ys := by
  induction xs with
  | nil => simp [lsum]
  | cons x xs ih => simp [lsum, ih]; omega

/-- A birth appends one block to the universe and leaves the others as they were. -/
theorem conserving_birth_empty (old : List Nat) (newborn : Nat)
    (h : lsum (old ++ [newborn]) = lsum old) : newborn = 0 := by
  rw [lsum_append] at h
  simp [lsum] at h
  exact h

theorem vacuum_birth_empty (total newborn : Nat) (h : total + newborn = total) :
    newborn = 0 := by omega

theorem copy_creates_energy (old : List Nat) (e : Nat) (he : 0 < e) :
    lsum old < lsum (old ++ [e]) := by
  rw [lsum_append]; simp [lsum]; omega

theorem even_split_most_states (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  rcases Nat.le_total a b with hab | hba
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hab
    have e1 : (a + (a + d)) * (a + (a + d)) = 4 * (a * a) + 4 * (a * d) + d * d := by
      simp only [Nat.add_mul, Nat.mul_add, Nat.mul_comm d a]; omega
    have e2 : 4 * (a * (a + d)) = 4 * (a * a) + 4 * (a * d) := by
      simp only [Nat.mul_add]
    rw [e1, e2]; omega
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hba
    have e1 : (b + d + b) * (b + d + b) = 4 * (b * b) + 4 * (b * d) + d * d := by
      simp only [Nat.add_mul, Nat.mul_add, Nat.mul_comm d b]; omega
    have e2 : 4 * ((b + d) * b) = 4 * (b * b) + 4 * (b * d) := by
      simp only [Nat.add_mul, Nat.mul_comm d b, Nat.mul_add]
    rw [e1, e2]; omega

theorem tilt_relation (p eps ns1 nt : Int) (hs : ns1 = -(p * eps)) (ht : nt = -(2 * eps)) :
    p * nt = 2 * ns1 := by
  subst hs; subst ht
  rw [Int.mul_neg, Int.mul_neg, Int.mul_left_comm]

/-- Units of 1e-4. Birth relation with n_s - 1 = -351, p = 3 fixes n_t = -234;
    reading that n_t through n_t = -r/8 gives r = -8 n_t = 1872 > 360 (r > 0.036). -/
theorem birth_tilt_value (nt : Int) (h : 3 * nt = 2 * (-351)) : nt = -234 := by omega

theorem standard_relation_differs (nt : Int) (h : 3 * nt = 2 * (-351)) : -8 * nt > 360 := by
  omega

#print axioms conserving_birth_empty
#print axioms vacuum_birth_empty
#print axioms copy_creates_energy
#print axioms even_split_most_states
#print axioms tilt_relation
#print axioms birth_tilt_value
#print axioms standard_relation_differs
