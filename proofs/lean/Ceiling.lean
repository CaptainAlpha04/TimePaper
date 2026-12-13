/-
  Ceiling.lean  (core Lean 4, no Mathlib)

  Phase 14: is there a ceiling on the number of open directions besides Ali's poles?
  docs/phase14-ceiling.md.

  * `modes_strict_mono`: ripple shapes per block, (m - 2)(m + 1)/2, strictly increase with m
    (stated for twice the count, m = k + 2). More open directions loosen the exact-cancellation
    rule and add entropy; neither can cap growth.
  * `vol_rate_falls`: with a fixed energy shared by m growing directions, the squared volume
    growth rate is proportional to m / (m - 1), which falls with m:
    m / (m - 1) > (m + 1) / m  iff  m * m > (m + 1)(m - 1). A preference for few, not a stop.
  * `kasner_one`: if a sum of pairwise products of non-negative rates is zero (the Friedmann
    constraint with no energy), at most one rate is nonzero.
  * `perm_const`, `iterate_const`: a step rule that treats directions alike (commutes with every
    swap of two directions) maps a state with all directions equal to one with all equal, at
    every step. Without something that tells directions apart (the poles), all grow or none do.
  * `meet_iff`: p-dimensional objects keep meeting in d large directions iff 2(p+1) >= d+1,
    i.e. d <= 2p + 1 (Brandenberger-Vafa counting).
  * `threads_cap`: threads (p = 1) meet iff d <= 3.
  * `tensor_defects_meet`: the tensor's own swirl axes are (D - 2)-dimensional; for D >= 3 they
    meet in every d <= D, so they never hold a direction small.
  * `defect_thread_iff`: those axes are threads only when D = 3.
  * `winding_blocks`: a born-empty birth along a direction wound by a pole with energy w per
    block changes the energy by w; energy is conserved iff w = 0.
  * `selfdual`: with winding and momentum, E(L) = w L + p / L (cleared of fractions), a birth
    L -> L + 1 conserves energy iff p = w L (L + 1).
  * `floor_and_cap`: Phase 13's floor (>= 3) with a cap (<= 3) gives exactly 3.

  Axioms: see the #print axioms lines at the end. No sorry.
-/

theorem modes_strict_mono (k : Nat) : k * (k + 3) < (k + 1) * (k + 4) := by
  simp only [Nat.mul_add, Nat.add_mul, Nat.one_mul, Nat.mul_one]; omega

theorem vol_rate_falls (k : Nat) : (k + 2) * k < (k + 1) * (k + 1) := by
  simp only [Nat.mul_add, Nat.add_mul, Nat.one_mul, Nat.mul_one]; omega

/-- sum over pairs i < j of x_i * x_j -/
def pairSum : List Nat → Nat
  | [] => 0
  | x :: xs => x * xs.foldr (· + ·) 0 + pairSum xs

def nonzeros : List Nat → Nat
  | [] => 0
  | x :: xs => (if x = 0 then 0 else 1) + nonzeros xs

theorem sum_zero_all (xs : List Nat) (h : xs.foldr (· + ·) 0 = 0) : nonzeros xs = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.foldr] at h
    have hx : x = 0 := by omega
    have hs : xs.foldr (· + ·) 0 = 0 := by omega
    simp [nonzeros, hx, ih hs]

theorem kasner_one (xs : List Nat) (h : pairSum xs = 0) : nonzeros xs ≤ 1 := by
  induction xs with
  | nil => simp [nonzeros]
  | cons x xs ih =>
    simp only [pairSum] at h
    have h1 : x * xs.foldr (· + ·) 0 = 0 := by omega
    have h2 : pairSum xs = 0 := by omega
    rcases Nat.mul_eq_zero.mp h1 with hx | hs
    · simp [nonzeros, hx]; exact ih h2
    · have := sum_zero_all xs hs
      simp only [nonzeros, this]; split <;> omega

/-- swap of two directions -/
def sw {n : Nat} (i j : Fin n) (k : Fin n) : Fin n := if k = i then j else if k = j then i else k

theorem perm_const {n : Nat} (F : (Fin n → Nat) → (Fin n → Nat))
    (hF : ∀ (i j : Fin n) (v : Fin n → Nat), F (fun k => v (sw i j k)) = fun k => F v (sw i j k))
    (c : Nat) (i j : Fin n) : F (fun _ => c) i = F (fun _ => c) j := by
  have h := congrFun (hF i j (fun _ => c)) i
  simp only [sw, if_pos rfl] at h
  exact h

/-- t steps of a rule F -/
def iter {α : Type} (F : α → α) : Nat → α → α
  | 0, a => a
  | t + 1, a => iter F t (F a)

theorem iterate_const {n : Nat} (F : (Fin n → Nat) → (Fin n → Nat))
    (hF : ∀ (i j : Fin n) (v : Fin n → Nat), F (fun k => v (sw i j k)) = fun k => F v (sw i j k))
    (c : Nat) : ∀ t : Nat, ∃ c' : Nat, iter F t (fun _ => c) = fun _ => c' := by
  intro t
  induction t generalizing c with
  | zero => exact ⟨c, rfl⟩
  | succ t ih =>
    have hc : ∃ c1, F (fun _ => c) = fun _ => c1 := by
      cases n with
      | zero => exact ⟨0, funext (fun k => k.elim0)⟩
      | succ n =>
        refine ⟨F (fun _ => c) ⟨0, Nat.succ_pos n⟩, funext (fun k => ?_)⟩
        exact perm_const F hF c k ⟨0, Nat.succ_pos n⟩
    obtain ⟨c1, h1⟩ := hc
    obtain ⟨c', h'⟩ := ih c1
    refine ⟨c', ?_⟩
    show iter F t (F (fun _ => c)) = _
    rw [h1]; exact h'

theorem meet_iff (p d : Nat) : d + 1 ≤ 2 * (p + 1) ↔ d ≤ 2 * p + 1 := by omega

theorem threads_cap (d : Nat) : d + 1 ≤ 2 * (1 + 1) ↔ d ≤ 3 := by omega

theorem tensor_defects_meet (D d : Nat) (hD : 3 ≤ D) (hd : d ≤ D) :
    d + 1 ≤ 2 * ((D - 2) + 1) := by omega

theorem defect_thread_iff (D : Nat) : D - 2 = 1 ↔ D = 3 := by omega

theorem winding_blocks (w L e0 : Nat) : w * (L + 1) + e0 = w * L + e0 ↔ w = 0 := by
  rw [Nat.mul_succ]; omega

theorem selfdual (w L p : Nat) :
    w * L * (L * (L + 1)) + p * (L + 1) = w * (L + 1) * (L * (L + 1)) + p * L ↔
      p = w * (L * (L + 1)) := by
  rw [Nat.mul_succ p L, Nat.mul_succ w L, Nat.add_mul (w * L) w]
  omega

theorem floor_and_cap (m : Nat) : (3 ≤ m ∧ m ≤ 3) ↔ m = 3 := by omega

-- spot checks
example : pairSum [0, 5, 0, 0] = 0 := by decide
example : nonzeros [0, 5, 0, 0] = 1 := by decide
example : pairSum [1, 1, 0] = 1 := by decide

#print axioms modes_strict_mono
#print axioms vol_rate_falls
#print axioms kasner_one
#print axioms perm_const
#print axioms iterate_const
#print axioms meet_iff
#print axioms threads_cap
#print axioms tensor_defects_meet
#print axioms defect_thread_iff
#print axioms winding_blocks
#print axioms selfdual
#print axioms floor_and_cap
