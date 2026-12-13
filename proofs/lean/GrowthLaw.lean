/-
  GrowthLaw.lean  (core Lean 4, no Mathlib)

  Phase 12: where "space grows only where ripples fit" comes from (route 1, the noise rule).

  Setting (exact, linearised general relativity, docs/phase12-growth-law.md, part B):
  births along direction j form a pattern c_j(k). With no energy added (born empty), the
  sub-Hubble curvature they make must vanish:  sum_j (1 - khat_j^2) c_j(k) = 0  for k != 0.
  For a pattern varying along one direction r only, (1 - khat_j^2) is 0 for j = r and 1 for
  every other j, so the condition reads: c_i + (sum of c_j over birth-capable j other than i
  and r) = 0.

  * `axis_sum`: with k along r, the weighted sum drops exactly the r term.
  * `cancel_iff`: an arbitrary pattern a along i can be cancelled by m other directions
    exactly when m > 0.
  * `rule_three_D3` ... `rule_three_D6`: checked over every set U of birth-capable directions
    (D = 3..6, every direction wider than one birth's reach): births along i in U can be
    random exactly when U has at least 3 members.
  * `three_suffice`, `two_fail`: the same for any number of directions: three different
    birth-capable directions always leave a canceller; with two, a pattern along the partner
    has none.
  * `two_dirs_frozen`: with only i and j birth-capable, a pattern along j forces c_i = 0
    (the births along i must be identical in every slice across j).
  * `tt_trace`: a stretch-and-squeeze (c, -c) has zero trace: ripples carry no volume.

  Axioms: see the #print axioms lines at the end. No sorry.
-/

/-- weight (1 - khat_j^2) for a wave along axis r: 0 on r, 1 elsewhere -/
def axisWeight (r j : Nat) : Int := if j = r then 0 else 1

/-- weighted scalar part of births `cs` (pairs: direction, amount) for a wave along r -/
def scalarPart (r : Nat) : List (Nat × Int) → Int
  | [] => 0
  | (j, c) :: rest => axisWeight r j * c + scalarPart r rest

/-- the same sum with the r term dropped -/
def dropSum (r : Nat) : List (Nat × Int) → Int
  | [] => 0
  | (j, c) :: rest => (if j = r then 0 else c) + dropSum r rest

theorem axis_sum (r : Nat) (cs : List (Nat × Int)) : scalarPart r cs = dropSum r cs := by
  induction cs with
  | nil => rfl
  | cons p rest ih =>
    obtain ⟨j, c⟩ := p
    simp only [scalarPart, dropSum, axisWeight, ih]
    split <;> simp

theorem sum_replicate_zero (m : Nat) : (List.replicate m (0 : Int)).sum = 0 := by
  induction m with
  | zero => rfl
  | succ m ih => simp [List.replicate_succ, List.sum_cons, ih]

theorem cancel_iff (m : Nat) :
    (∀ a : Int, ∃ ws : List Int, ws.length = m ∧ a + ws.sum = 0) ↔ 0 < m := by
  constructor
  · intro h
    obtain ⟨ws, hl, hs⟩ := h 1
    cases ws with
    | nil => simp at hs
    | cons w rest => simp at hl; omega
  · intro hm a
    match m, hm with
    | m' + 1, _ =>
      refine ⟨(-a) :: List.replicate m' 0, by simp, ?_⟩
      simp [List.sum_cons, sum_replicate_zero]
      omega

/-- some birth-capable direction other than i and r exists -/
def canCancel (U : List Nat) (i r : Nat) : Bool := U.any (fun j => j != i && j != r)

/-- the noise rule when every direction is wider than one birth's reach -/
def ruleOK (D : Nat) (U : List Nat) (i : Nat) : Bool :=
  (List.range D).all (fun r => r == i || canCancel U i r)

def subsets : List Nat → List (List Nat)
  | [] => [[]]
  | x :: xs => let s := subsets xs; s ++ s.map (x :: ·)

theorem rule_three_D3 :
    (subsets (List.range 3)).all (fun U => U.all (fun i => ruleOK 3 U i == decide (3 ≤ U.length))) = true := by
  decide

theorem rule_three_D4 :
    (subsets (List.range 4)).all (fun U => U.all (fun i => ruleOK 4 U i == decide (3 ≤ U.length))) = true := by
  decide

theorem rule_three_D5 :
    (subsets (List.range 5)).all (fun U => U.all (fun i => ruleOK 5 U i == decide (3 ≤ U.length))) = true := by
  decide

theorem rule_three_D6 :
    (subsets (List.range 6)).all (fun U => U.all (fun i => ruleOK 6 U i == decide (3 ≤ U.length))) = true := by
  decide

/-- any D: three different birth-capable directions always leave a canceller -/
theorem three_suffice (a b c : Nat) (rest : List Nat) (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c)
    (i r : Nat) : canCancel (a :: b :: c :: rest) i r = true := by
  simp only [canCancel, List.any_cons, Bool.or_eq_true, Bool.and_eq_true, bne_iff_ne, ne_eq]
  by_cases h1 : a = i
  · by_cases h2 : b = r
    · subst h1; subst h2; exact Or.inr (Or.inr (Or.inl ⟨fun h => hac h.symm, fun h => hbc h.symm⟩))
    · by_cases h3 : b = i
      · subst h1; exact absurd h3.symm hab
      · exact Or.inr (Or.inl ⟨h3, h2⟩)
  · by_cases h2 : a = r
    · by_cases h3 : b = i
      · subst h2; subst h3; exact Or.inr (Or.inr (Or.inl ⟨fun h => hbc h.symm, fun h => hac h.symm⟩))
      · exact Or.inr (Or.inl ⟨h3, fun h => hab (h2.trans h.symm)⟩)
    · exact Or.inl ⟨h1, h2⟩

/-- any D: with only i and j birth-capable, a pattern along j cannot be cancelled -/
theorem two_fail (i j : Nat) : canCancel [i, j] i j = false := by
  simp [canCancel]

theorem two_dirs_frozen (i j : Nat) (hij : i ≠ j) (ci cj : Int)
    (h : scalarPart j [(i, ci), (j, cj)] = 0) : ci = 0 := by
  simp [scalarPart, axisWeight, hij] at h
  exact h

theorem tt_trace (c : Int) : c + (-c) = 0 := by omega

#print axioms axis_sum
#print axioms cancel_iff
#print axioms rule_three_D3
#print axioms rule_three_D4
#print axioms rule_three_D5
#print axioms rule_three_D6
#print axioms three_suffice
#print axioms two_fail
#print axioms two_dirs_frozen
#print axioms tt_trace
