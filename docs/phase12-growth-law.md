# Phase 12: where "space grows only where ripples fit" comes from

Builds on Phase 11 (PR #12, merged) and Phase 10 (PR #11, merged).

The question: Phase 11 got exactly 3 large space directions out of a two-sided squeeze, but its
lower side, "a direction grows only where a ripple of time's tensor has room to shake", was a new
law added by hand. Does that law follow from something the model already has? Secondarily: does
the answer rescue Ali's single-block start, and do Phase 11's other failures (slow growth, the
ruler choice, leaks above 1 in 1,000) improve?

Labels: Lean-proven, exact, numerical, estimate, published, assumption.
Code: `analysis/derive/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/GrowthLaw.lean` (core Lean 4.15, no Mathlib, no sorry).

## Short answer

**Mostly yes.** The law follows from three things the model already has, plus one sharpened
assumption:

1. new blocks are born empty, because births conserve energy (Phase 10, Lean);
2. on large scales the grid obeys general relativity (Phase 7), whose constraint equation says
   that curvature below the Hubble scale needs energy to pay for it;
3. births are local random events (Phase 6: random sprinkling is what keeps Lorentz symmetry);
4. new assumption: the constraint holds exactly, block by block, below the Hubble scale.

Put together: an empty birth adds no energy, so the uneven pattern that random births make along
one direction must be cancelled by births along other directions. A pattern that varies along a
direction r can only be cancelled by directions other than r. Directions still wound by Ali's
poles take no births and cannot help. So random births along a direction need two partners: one
direction for the pattern to vary along, and one more to cancel it. **An unwound direction can
grow only while at least 3 directions are unwound.** That is Phase 11's lower side, now with no
width ruler in it at all, and the 3 is the number of directions a tensor ripple uses (the
direction it travels, the one it stretches, the one it squeezes).

In the simulations the derived rule does about as well as Phase 11's postulate, never lets 1 or
2 directions win, is 10 to 50 times more tolerant of leaks, and does better from a random start.
It does not fix the single-block start or slow growth, and it is a floor, not a ceiling: with
few small directions (5 to 7) a 4th often opens.

What this means for the theory: 3D is now one step closer to coming out of the model rather than
being put in. The chain is "births conserve energy, so newborn blocks are empty, so their uneven
pattern must cancel, so growth needs 3 open directions". The weakest link is the new assumption
that the cancellation is exact at the scale of single blocks; a referee will push there.

## The derivation

### A. Smooth general relativity alone cannot give the law (exact)

* A ripple (the transverse traceless part of the metric) has zero trace: it never changes
  volume, in any number of directions. Net growth is set by the Friedmann equation.
* The Friedmann equation H^2 = 16 pi G rho / (n(n-1)) is finite and positive for n = 2.
  General relativity happily expands a 2D universe (Barrow, Burd and Lancaster 1986, published).
* So "growth needs ripples" cannot come from smooth GR. It has to come from the grain: the
  blocks and how they are born. (Script 01, parts A1, A2; Lean `tt_trace`.)

### B. Births that add no energy must cancel each other (exact, given its inputs)

* Births along direction j make a pattern c_j(x): more blocks here, fewer there. A stretch
  c e_j e_j has linearised curvature R = -(sum over the other directions of d^2/dx^2) c, checked
  symbolically for n = 2, 3, 4 (exact). In Fourier space the births add up to
  sum_j k^2 (1 - khat_j^2) c_j(k) = 16 pi G delta rho(k).
* An empty newborn block is a small hole in the energy density. The curvature it can pay for is
  about n(n-1) (H/k)^2 of what the stretch needs (estimate): negligible below the Hubble length.
  So below the Hubble length the births must satisfy sum_j (1 - khat_j^2) c_j(k) = 0.
  Above it the condition lapses, and uneven births freeze into Phase 10's ripples.
* For a pattern that varies only along one direction r, the weight (1 - khat_j^2) is 0 for
  j = r and 1 for every other j. So only directions other than r can cancel it (Lean
  `axis_sum`), and any one such direction can cancel any pattern (Lean `cancel_iff`).
* Wound directions take no births (Phase 10), so they cannot cancel.
* Result (Lean `rule_three_D3` to `rule_three_D6` over every case, `three_suffice` and `two_fail`
  for any D): births along i can be random exactly when, for every direction r wider than one
  birth's reach, a birth-capable direction other than i and r exists. With directions at least
  2 blocks wide and a reach of 1 block, that is "at least 3 unwound directions". With only two,
  births along each must be identical in every slice across the other (`two_dirs_frozen`):
  coherent sheets, not random births, which the model does not allow.
* Check against the exact constraint by least squares on 500 random geometries (D = 3..6,
  random widths and wound sets): the counting rule matches "uncancellable share = 0" in 500 of
  500 (numerical, script 01 part C2).

### C. Other routes tried

* **Route 2, a ruler from the size of the small directions.** A small direction's size can only
  shake if it is wider than wavelength / (2 pi), which gives Phase 11's gate with c = 1/(2 pi)
  (assumption about the modulus mass). In the race it often lets no direction win (D = 9: 3 in
  54 to 67 percent, 0 large in the rest). Weaker than route 1, and it keeps a ruler.
* **Route 3, counting states (entropy).** Counting the birth patterns allowed by the constraint
  gives zero random patterns below 3 open directions and the same count as route 1 above. It is
  the same argument seen from the entropy side, so it was not simulated separately.
* **Route 0, smooth GR.** Fails (part A).

## Results

### Phase 11's race (script 02, 24 universes per setting, numerical)

| Arm | Mean share ending with 3 | Settings where 3 is usual |
|---|---|---|
| Poles only (Phase 10) | 0.14 | 0 of 16 |
| Phase 11 postulate | 0.72 | 12 of 16 |
| Route 2 ruler | 0.58 | 12 of 16 |
| **Noise rule (derived)** | **0.60** | **12 of 16** |
| Noise rule, soft reading | 0.23 | 1 of 16 |
| Noise rule, 1 percent tolerance | 0.36 | 5 of 16 |
| Noise rule, reach 2 blocks | 0.60 | 12 of 16 |
| Noise rule, reach 3 blocks | 0.39 | 6 of 16 |

* In 323 of 384 universes, growth started exactly when the 3rd direction unwound (numerical).
* The soft readings fail by letting 2 directions win: the constraint has to be exact (see
  referee points). A reach of 3 blocks lets 1 direction win.

### Phase 10's growth window, D = 5 to 10 (script 03 part A, numerical)

Growth h = 0.003 to 0.012, the rate Phase 10's block size implies. 36 settings, 16 universes
each:

| Arm | Mean share ending with 3 | 3 usual | Share at least 0.9 |
|---|---|---|---|
| Poles only | 0.16 | 2 of 36 | 0 |
| Phase 11 postulate | 0.78 | 29 of 36 | 16 |
| **Noise rule** | **0.72** | **29 of 36** | **13** |

At D = 8 to 10 the noise rule gives 3 in 0.69 to 1.00 of universes (most settings 0.94 to 1.00).
At D = 5 to 7 it often ends with 4 or 5: the rule is a floor, and with few small directions the
poles are too few to hold a 4th back. It never ends with 1 or 2.

### Control on the number 3 (script 03 part B, numerical)

Changing how many cancelling directions a birth needs moves the outcome exactly:
q = 0 gives 1 or 2 large directions, q = 1 (the real constraint) gives 3 in 63 of 64, q = 2
gives 4 in 64 of 64, q = 3 gives 5 in 64 of 64. So the rule is what sets the number.

### Phase 11's failures, revisited (script 03, numerical)

| Failure in Phase 11 | Phase 12 |
|---|---|
| The law was a new postulate | Derived from born-empty births + GR constraint + local births, with one new assumption (exact cancellation below the Hubble scale) |
| Ruler choice (c) changed the answer | No ruler: the rule only counts open directions |
| Leaks above 1e-3 broke it | D = 9: 3 in all 16 at leaks 1e-4 to 1e-2, 9 of 16 at 0.05 (Phase 11 postulate: 11 of 16 at 1e-2, 1 of 16 at 0.05) |
| Random start | Random 2 to 6 blocks: 3 in 13 of 16 and 12 of 16 (Phase 11: 6 and 8 of 16) |
| Single-block start | Still fails: every direction opens (16 of 16 end with 6 or more) |
| Slow growth | Still fails: at h = 0.0005 and D = 6 every universe ends with 4 or more |
| Long runs | Mostly stable; at h = 0.003, 2 of 12 opened a 4th by 240,000 ticks |

Why the single-block start still fails: with every direction 1 block wide, all of Ali's pole
pairs sit on top of each other and cancel at once (as in Phase 11), and a 1-block direction is
inside one birth's reach so it needs no cancelling anyway. Letting births create new pole pairs
helps a little (3 in 4 of 16 and 2 of 16), and a 2-block start with pole creation gives 3 in 8
of 16 and 6 of 16. The start has to be a few blocks wide.

### Let it run wild (script 04, 300 random universes, numerical)

Random D = 4 to 12, 1 to 8 pole pairs per direction, growth 1e-4 to 0.05, random start width,
reach 1 or 2, leaks 0 to 1e-3, each run three times on the same seed. Counting only universes
where something grew within the run:

| Arm | Share ending with 3 | In Phase 10's window |
|---|---|---|
| Poles only | 32 of 235 (0.14) | 11 of 53 |
| Phase 11 postulate | 111 of 203 (0.55) | 28 of 45 |
| Noise rule | 92 of 181 (0.51) | 24 of 41 |

The noise rule never ended with 2; the 5 universes that ended with 1 all had a 2-block reach
and started with directions 2 blocks wide, which then count as inside one birth's reach (the
reach loophole below). The noise rule waits for 3 open directions, so more of its universes are still frozen
at the end of the run (119 against 97).

## Referee points (the red team)

1. **Exact or approximate?** The rule needs the constraint to hold exactly, block by block. If
   "most of the noise cancels" is good enough (soft reading, or 1 percent tolerance), the rule
   lets 2 directions win: with one partner most of a random pattern can be cancelled, and the
   uncancellable part can be as small as 0.5 percent. So the result rests on exactness
   (assumption). In GR the constraint is exact; whether the grid keeps it exact at block scale
   is not shown.
2. **Small directions as partners.** In full general relativity with extra directions, small
   unwound directions can still change size and shape and could absorb the pattern. The rule
   already counts small unwound directions as partners; it only excludes wound ones, which take
   no births by Phase 10's own rule. The radion and shape modes of wound directions are not
   modelled (assumption).
3. **No hidden scalar field.** The rule assumes nothing else at block scale can soak up the
   uneven births (no field like everpresent Lambda's). If such a field exists, the rule
   disappears (assumption).
4. **Births are correlated below the Hubble scale.** Cancellation means births in different
   directions are not independent there. That is a tension with Phase 10's plain Poisson births,
   resolved if births are Poisson only at the Hubble scale and correlated below it
   (assumption). The same cancellation is what stops born-empty births from making scalar
   curvature noise, which Phase 10's tensor estimate implicitly assumed (estimate).
5. **Birth reach.** The rule ignores directions narrower than one birth's reach. Reach 1 or 2
   blocks works; reach 3 lets a single direction win in most universes at D = 9. The reach is
   not derived (assumption).
6. **Floor, not ceiling.** The rule forbids fewer than 3 but does not stop a 4th; that still
   needs Ali's poles, which fail with few small directions or slow growth.
7. **Toy model.** Births in the toy are whole slices, coherent by construction, and the
   constraint enters as a gate, not as a solved field equation (numerical toy, not a lattice GR
   simulation).

## Published or possibly new

* Linearised constraint, Friedmann equation in n dimensions, 2+1 cosmology: standard, published.
* Brandenberger-Vafa winding cap: published (1989).
* "Gravity has no propagating modes below 3 space directions": standard; Ehrenfest and Tegmark
  argue for 3D from stability, published.
* Using the constraint on energy-conserving random births to forbid growth with fewer than 3
  open directions: I found no published version. Possibly new; needs a literature check before
  any claim.

## Open

* Show the cancellation is exact at block scale from the grid's own rules (the weakest link).
* A cap on the 4th direction that works with few small directions and slow growth.
* The single-block start: a mechanism that makes the first few blocks before the poles cancel.
