/-
  GrowingGrid.lean  (core Lean 4, no Mathlib)

  Clean facts behind the growing grid model (Phase 6).

  * `swap_rewind`: with Ali's rule  next = F(now) - prev  ("multiply by a negative
    and add"), going forward k steps, swapping the last two slices, and going
    forward k more steps lands exactly on the swapped start. Rewind by going forward.
  * `grid_swap_rewind`: the same for a whole grid of integer blocks (any shape,
    any local or non-local F).
  * `log_never_repeats`: if every step adds one to the block counts, the full state
    (counts + content) never comes back, even after a perfect rewind. The log grows.
  * `path_lag_bound`: if neighbouring counts never differ by more than one, two
    blocks a path of m hops apart never differ by more than m. So on a fixed grid,
    long-run clock rates are equal: no gravitational time dilation.
  * `nothing_from_nothing`: if F maps the blank state to blank, a blank start stays
    blank forever. The first +1 cannot come from the rule itself.
-/

/-- A type where "subtract" undoes itself the way it does for numbers. -/
structure SubLaw (S : Type) where
  sub : S → S → S
  cancel : ∀ x a : S, sub x (sub x a) = a

variable {S : Type}

def iter (f : S → S) : Nat → S → S
  | 0, x => x
  | k + 1, x => iter f k (f x)

theorem iter_succ' (f : S → S) (k : Nat) (x : S) :
    iter f (k + 1) x = f (iter f k x) := by
  induction k generalizing x with
  | zero => rfl
  | succ k ih =>
    show iter f (k + 1) (f x) = f (iter f (k + 1) x)
    rw [ih (f x)]
    rfl

/-- One tick of Ali's rule on a pair (prev, now). -/
def gstep (L : SubLaw S) (F : S → S) (p : S × S) : S × S := (p.2, L.sub (F p.2) p.1)

def swap (p : S × S) : S × S := (p.2, p.1)

theorem step_swap_step (L : SubLaw S) (F : S → S) (p : S × S) :
    gstep L F (swap (gstep L F p)) = swap p := by
  cases p with
  | mk a b =>
    show (b, L.sub (F b) (L.sub (F b) a)) = (b, a)
    rw [L.cancel]

/-- Rewind by going forward: k steps out, one swap, k steps on = swapped start. -/
theorem swap_rewind (L : SubLaw S) (F : S → S) (k : Nat) (p : S × S) :
    iter (gstep L F) k (swap (iter (gstep L F) k p)) = swap p := by
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [iter_succ' (gstep L F) k p]
    show iter (gstep L F) k (gstep L F (swap (gstep L F (iter (gstep L F) k p)))) = swap p
    rw [step_swap_step]
    exact ih

/-- Integers obey the law. -/
def intLaw : SubLaw Int := ⟨fun x y => x - y, by intro x a; show x - (x - a) = a; omega⟩

/-- A whole grid of integer blocks (indexed by any type of positions) obeys it too. -/
def gridLaw (Pos : Type) : SubLaw (Pos → Int) :=
  ⟨fun x y i => x i - y i, by intro x a; funext i; show x i - (x i - a i) = a i; omega⟩

theorem grid_swap_rewind (Pos : Type) (F : (Pos → Int) → (Pos → Int)) (k : Nat)
    (p : (Pos → Int) × (Pos → Int)) :
    iter (gstep (gridLaw Pos) F) k (swap (iter (gstep (gridLaw Pos) F) k p)) = swap p :=
  swap_rewind (gridLaw Pos) F k p

/-- Full state: a count (the log) plus the content pair. Every tick adds one to the count. -/
def tick (L : SubLaw S) (F : S → S) (s : Nat × (S × S)) : Nat × (S × S) :=
  (s.1 + 1, gstep L F s.2)

theorem count_after (L : SubLaw S) (F : S → S) (k : Nat) (s : Nat × (S × S)) :
    (iter (tick L F) k s).1 = s.1 + k := by
  induction k generalizing s with
  | zero => rfl
  | succ k ih =>
    show (iter (tick L F) k (tick L F s)).1 = s.1 + (k + 1)
    rw [ih]
    show s.1 + 1 + k = s.1 + (k + 1)
    omega

/-- After any positive number of ticks (including a perfect rewind), the full state differs:
    the content may return, but the log never does. -/
theorem log_never_repeats (L : SubLaw S) (F : S → S) (k : Nat) (hk : 0 < k)
    (s : Nat × (S × S)) : iter (tick L F) k s ≠ s := by
  intro h
  have h1 := count_after L F k s
  rw [h] at h1
  omega

/-- Counts along a path of blocks 0, 1, ..., m: neighbours differ by at most one. -/
theorem path_lag_bound (n : Nat → Int)
    (hstep : ∀ i, n (i + 1) - n i ≤ 1 ∧ n i - n (i + 1) ≤ 1) :
    ∀ m : Nat, n m - n 0 ≤ m ∧ n 0 - n m ≤ m := by
  intro m
  induction m with
  | zero => constructor <;> omega
  | succ m ih =>
    have := hstep m
    constructor <;> omega

/-- A blank start stays blank if the rule maps blank to blank. -/
theorem nothing_from_nothing (L : SubLaw S) (F : S → S) (z : S)
    (hF : F z = z) (hz : L.sub z z = z) (k : Nat) :
    iter (gstep L F) k (z, z) = (z, z) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    show iter (gstep L F) k (gstep L F (z, z)) = (z, z)
    have : gstep L F (z, z) = (z, z) := by
      show (z, L.sub (F z) z) = (z, z)
      rw [hF, hz]
    rw [this, ih]

#print axioms swap_rewind
#print axioms grid_swap_rewind
#print axioms log_never_repeats
#print axioms path_lag_bound
#print axioms nothing_from_nothing
