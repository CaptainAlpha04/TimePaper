/-
  LowEntropyStart.lean  (core Lean 4, no Mathlib)

  Phase 9c: why did the universe start with low entropy?  Clean facts behind
  `analysis/lowentropy/`.

  A universe state is a list of block values (Int), so the number of blocks can grow.

  * `seed_fine_entropy_zero`: start from one known state; apply any sequence of
    one-to-one steps (content updates or growth). The number of microstates the
    universe could be in stays exactly 1, so the fine-grained entropy is 0 forever.
    More generally `possible_count_constant`: one-to-one steps never change the
    number of possible microstates. Any arrow must live in a coarse-grained entropy.
  * `max_states_grow`, `gap_grows`: with q >= 2 values per block, the number of
    states of n blocks, q^n, grows strictly with n, so the gap between the possible
    count (1) and the maximum count grows with every new block.
  * `small_start_low`: a start with k <= n blocks has at most q^k <= q^n states,
    whatever value it starts in. Small, not zero, is what makes the start low.
  * `grow_injective`, `grow_not_surjective`, `growth_has_no_inverse`: adding a blank
    block is one-to-one but not onto, so no law can undo it on every state. The
    growth step can never be the `step` of a `ReversibleLaw` (NoLawArrow.lean needs
    `step_back`). The growing model escapes the no-arrow theorem through its law,
    not through a boundary condition.
  * `delete_undoes_grow`, `delete_not_injective`: deleting a block undoes a birth, but
    deleting a block that is not blank merges different states: a shrinking (or
    bouncing) universe must destroy information unless the removed blocks are blank.
  * `back_fwd`, `past_is_swapped_future`: for Ali's rule next = F(now) - prev, the
    backward history from a state is the forward history from the swapped state.
    So a seed state has a past that is another forward-growing universe (Janus point).
  * `offset_invisible`: the light-speed tick rule only compares neighbours' counts,
    so adding the same number to every count changes nothing. "Zero" is a label.
  * `uniform_one_macrostate`: a uniform configuration falls in one class under any
    coarse-graining.

  Axioms: see the #print axioms lines at the end. No sorry.
-/

/-! ## Possible microstates and one-to-one steps -/

def Injective {α β : Type} (f : α → β) : Prop := ∀ a b, f a = f b → a = b

/-- A list with no repeated entries (core-only version of `Nodup`). -/
inductive Distinct {α : Type} : List α → Prop
  | nil : Distinct []
  | cons {a : α} {l : List α} : a ∉ l → Distinct l → Distinct (a :: l)

theorem distinct_map {α β : Type} {f : α → β} (hf : Injective f) :
    ∀ {l : List α}, Distinct l → Distinct (l.map f)
  | [], _ => Distinct.nil
  | a :: l, Distinct.cons ha hl => by
      apply Distinct.cons
      · intro hmem
        rw [List.mem_map] at hmem
        obtain ⟨b, hb, hfb⟩ := hmem
        have : b = a := hf b a hfb
        exact ha (this ▸ hb)
      · exact distinct_map hf hl

/-- Apply a sequence of steps, first to last. -/
def applyAll {α : Type} : List (α → α) → α → α
  | [], x => x
  | f :: fs, x => applyAll fs (f x)

theorem applyAll_injective {α : Type} :
    ∀ (fs : List (α → α)), (∀ f ∈ fs, Injective f) → Injective (applyAll fs)
  | [], _ => fun a b h => h
  | f :: fs, h => by
      intro a b hab
      have hf : Injective f := h f (List.mem_cons_self f fs)
      have hfs : Injective (applyAll fs) :=
        applyAll_injective fs (fun g hg => h g (List.mem_cons_of_mem f hg))
      exact hf a b (hfs (f a) (f b) hab)

/-- The possible microstates after the steps: the image of the possible list. -/
def possibleAfter {α : Type} (fs : List (α → α)) (l : List α) : List α :=
  l.map (applyAll fs)

/-- One-to-one steps keep the possible microstates distinct and equal in number:
    the fine-grained (Gibbs/von Neumann-type) entropy log(count) never changes. -/
theorem possible_count_constant {α : Type} (fs : List (α → α))
    (h : ∀ f ∈ fs, Injective f) (l : List α) (hl : Distinct l) :
    Distinct (possibleAfter fs l) ∧ (possibleAfter fs l).length = l.length :=
  ⟨distinct_map (applyAll_injective fs h) hl, List.length_map _ _⟩

/-- A known seed: exactly one possible microstate at every later time. -/
theorem seed_fine_entropy_zero {α : Type} (fs : List (α → α)) (seed : α) :
    (possibleAfter fs [seed]).length = 1 := by
  simp [possibleAfter]

/-! ## Growth: one-to-one but not onto -/

/-- A universe is a list of block values; growth adds one blank block. -/
def grow (c : List Int) : List Int := c ++ [0]

theorem grow_injective : Injective grow := by
  intro a b h
  unfold grow at h
  exact List.append_cancel_right h

theorem grow_not_surjective : ∃ c : List Int, ∀ d, grow d ≠ c := by
  refine ⟨[1], ?_⟩
  intro d h
  unfold grow at h
  have hlen := congrArg List.length h
  simp at hlen
  subst hlen
  simp at h

/-- No map undoes growth on every state, so growth is not a bijection and cannot be
    the step of a time-symmetric reversible law (the premise of NoLawArrow.lean). -/
theorem growth_has_no_inverse : ¬ ∃ back : List Int → List Int, ∀ c, grow (back c) = c := by
  intro ⟨back, hb⟩
  obtain ⟨c, hc⟩ := grow_not_surjective
  exact hc (back c) (hb c)

/-- Each growth step adds exactly one block (while, being one-to-one, it leaves the
    possible count unchanged). -/
theorem grow_length (c : List Int) : (grow c).length = c.length + 1 := by
  simp [grow]

/-! ## The maximum grows, so the gap grows -/

theorem max_states_grow (q n : Nat) (hq : 2 ≤ q) : q ^ n < q ^ (n + 1) := by
  have hpos : 0 < q ^ n := Nat.pos_pow_of_pos n (by omega)
  rw [Nat.pow_succ]
  have : q ^ n * 2 ≤ q ^ n * q := Nat.mul_le_mul_left _ hq
  omega

theorem gap_grows (q n : Nat) (hq : 2 ≤ q) : q ^ n - 1 < q ^ (n + 1) - 1 := by
  have h1 := max_states_grow q n hq
  have hpos : 0 < q ^ n := Nat.pos_pow_of_pos n (by omega)
  omega

theorem small_start_low (q k n : Nat) (hq : 1 ≤ q) (hk : k ≤ n) : q ^ k ≤ q ^ n :=
  Nat.pow_le_pow_right hq hk

/-! ## Shrinking destroys information -/

def delete (c : List Int) : List Int := c.dropLast

theorem delete_undoes_grow (c : List Int) : delete (grow c) = c := by
  simp [delete, grow]

/-- Deleting a block that may be non-blank merges two different universes. -/
theorem delete_not_injective : ¬ Injective delete := by
  intro h
  have : ([0] : List Int) = [1] := h [0] [1] (by simp [delete])
  simp at this

/-- Deleting is one-to-one on universes whose last block is blank. -/
theorem delete_injective_on_blank (c d : List Int)
    (h : delete (c ++ [0]) = delete (d ++ [0])) : c ++ [0] = d ++ [0] := by
  simp [delete] at h
  rw [h]

/-! ## The seed's past is another forward universe -/

variable {ι : Type}

def fwd (F : (ι → Int) → (ι → Int)) (s : (ι → Int) × (ι → Int)) : (ι → Int) × (ι → Int) :=
  (s.2, fun i => F s.2 i - s.1 i)

def bwd (F : (ι → Int) → (ι → Int)) (s : (ι → Int) × (ι → Int)) : (ι → Int) × (ι → Int) :=
  (fun i => F s.1 i - s.2 i, s.1)

def swap2 (s : (ι → Int) × (ι → Int)) : (ι → Int) × (ι → Int) := (s.2, s.1)

theorem back_fwd (F : (ι → Int) → (ι → Int)) (s : (ι → Int) × (ι → Int)) :
    bwd F (fwd F s) = s := by
  obtain ⟨p, n⟩ := s
  simp only [fwd, bwd]
  congr 1
  funext i
  omega

theorem fwd_back (F : (ι → Int) → (ι → Int)) (s : (ι → Int) × (ι → Int)) :
    fwd F (bwd F s) = s := by
  obtain ⟨p, n⟩ := s
  simp only [fwd, bwd]
  congr 1
  funext i
  omega

theorem bwd_eq_swap (F : (ι → Int) → (ι → Int)) (s : (ι → Int) × (ι → Int)) :
    bwd F s = swap2 (fwd F (swap2 s)) := by
  obtain ⟨p, n⟩ := s
  rfl

def iterN {α : Type} (f : α → α) : Nat → α → α
  | 0, x => x
  | k + 1, x => iterN f k (f x)

theorem swap2_swap2 (s : (ι → Int) × (ι → Int)) : swap2 (swap2 s) = s := by
  obtain ⟨p, n⟩ := s
  rfl

/-- k steps into the past of a state = k steps into the future of the swapped state,
    read back swapped. -/
theorem past_is_swapped_future (F : (ι → Int) → (ι → Int)) :
    ∀ (k : Nat) (s : (ι → Int) × (ι → Int)),
      iterN (bwd F) k s = swap2 (iterN (fwd F) k (swap2 s))
  | 0, s => (swap2_swap2 s).symm
  | k + 1, s => by
      simp only [iterN]
      rw [past_is_swapped_future F k (bwd F s), bwd_eq_swap, swap2_swap2]

/-! ## Labels: offsets and uniform states -/

/-- Light-speed tick rule: block i may tick if no neighbour is behind it. -/
def canTick (nbrs : ι → List ι) (c : ι → Int) (i : ι) : Prop :=
  ∀ j ∈ nbrs i, c i ≤ c j

theorem offset_invisible (nbrs : ι → List ι) (c : ι → Int) (k : Int) (i : ι) :
    canTick nbrs (fun j => c j + k) i ↔ canTick nbrs c i := by
  unfold canTick
  constructor
  · intro h j hj; have := h j hj; dsimp only at this; omega
  · intro h j hj; have := h j hj; dsimp only; omega

theorem uniform_one_macrostate {β : Type} (cg : Int → β) (u : ι → Int) (v : Int)
    (hu : ∀ i, u i = v) : ∀ i j, cg (u i) = cg (u j) := by
  intro i j
  rw [hu i, hu j]

#print axioms seed_fine_entropy_zero
#print axioms possible_count_constant
#print axioms growth_has_no_inverse
#print axioms gap_grows
#print axioms small_start_low
#print axioms delete_not_injective
#print axioms delete_injective_on_blank
#print axioms past_is_swapped_future
#print axioms back_fwd
#print axioms offset_invisible
#print axioms uniform_one_macrostate
