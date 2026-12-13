# Second referee review (Dec 13, 2026): Phase 16 and the first review's fixes

Reviewed: main at 9b15b91 (pull request 18, Phase 16, merged). First review: `docs/referee-review.md`.
Code for this review: `analysis/referee2/` (each script runs alone; output saved next to it).
Labels: Lean (statement checked in Lean, usually arithmetic), exact, numerical, estimate,
published, assumption, by construction (true because of how the code or rule was written).

## The big picture

Phase 16 removed the number 3 from the code, which the first review asked for, and its
write-up is honest that the pole's shape is still an input. But the cap at 3 rests on one more
assumption that the write-up does not name: **the pole always lies along the big directions.**
Phase 16's gate is a single number for each count of wide directions, computed with the pole's
twist plane placed on the wide directions first. When the pole instead stays where it is and the
gate is computed from which directions are actually wide, a twisted thread no longer caps space at
3: with 9 possible directions, 71% of toy universes end with 7 large directions (numerical, test 2).
The "fixed placement" check in Phase 16 did not catch this, because the wide directions it used
happened to be the pole's own.

So, as the theory stands, the claim is: **3 big directions follow if (a) the pole is a 1D thread
whose two states are a left and right twist, (b) a birth needs a real flip of the pole, (c) the
pole lies along whichever directions grow, and (d) the small directions have no mirror symmetry.**
Each of (a) to (d) is an assumption. (a) and (b) are named in the docs; (c) and (d) are new costs.
The math under it is sound and mostly known: a handed body can be mirrored by a rotation once one
spare direction exists (Möbius 1827). Phase 16's 48 of 48 runs restate that fact through the toy:
with a count-only gate, any other result is impossible.

None of the first review's five must-fix items is fully done. Four are partly done and one is open
(table below). The lower side of 3D (Phase 13) still needs exactly cancelling births, and the only
distinct prediction (the tilt) still needs random ones.

The theory's no-go results (Phases 2 to 5) still hold. The constructive picture is consistent as a
set of hypotheses, but it is not yet a derivation of 3D and has no prediction that is both distinct
and measurable with planned instruments.

## 1. Attack on Phase 16

### 1a. Is a cap still hidden in the code?

Not as a number. `stools.py` has no direction count in any gate; the gate is whatever the orbit
search returns. The number lives in the shape: the helix is written as three coordinate columns
(`np.c_[0.5 t, cos t, sin t]`), so its span of 3 is a definition, not a result. Phase 16 says this.

The hidden choice is placement. `gate_table` computes one value per (number of wide directions, is
the thread's own direction wide), using the lowest-numbered directions as the wide ones. Under the
main "wide-first" rule the pole's other axes move onto the wide directions first, so the pole always
lies along the big directions. The toy then applies that value whatever directions are actually wide.

**Test 1** (`01_placement_hidden_choice.py`, numerical, Phase 16's own orbit search). Pole fixed on
directions 0, 1, 2 (thread on 0), D = 5, every subset of wide directions:

| wide directions | share where the two states stay distinct (births allowed) |
| --- | --- |
| 2 | 6 of 10 |
| 3 | 2 of 10 |
| 4 | 0 of 5 |

The answer depends on which directions are wide, not only on how many. For example {0, 3}
(2 wide) blocks births, while {1, 3, 4} (3 wide) allows them. A count-only table cannot represent
this.

**Test 2** (`02_fixed_pole_growth.py`, numerical). The same toy loop as `stools.universe` with no
wound poles (where its particle code does nothing), one-block start, 24 universes per line:

| possible directions | Phase 16 count-only gate | pole stays on fixed directions, gate from the actual wide set |
| --- | --- | --- |
| 5 | 3 in 24/24 | 3 in 24/24 |
| 7 | 3 in 24/24 | 3 in 38%, 5 in 62% |
| 9 | 3 in 24/24 | 3 in 29%, 7 in 71% |

With a pole that stays put, growth runs on in the directions the pole does not touch, as Phase 16
already found for the thread end. The cap at 3 needs the pole to turn so that its twist plane lies
along the big directions. Phase 16's "fixed" line (3 in 48/48) agrees with wide-first only because
its wide directions were numbered to be the pole's own (`wide = range(1, nw+1)`, pole on 0, 1, 2).

What would rescue it: a reason for the pole to align with the growing directions. One candidate
with known physics behind it is passive stretching: a thread carried by an expanding medium is
stretched along the directions that expand, so its line and its twist plane turn toward them. That
is the proposed next test (section 4).

### 1b. Is "fills 3 = 1 + 2" a result or a definition?

Mostly a definition, plus one exact fact. A "twisted thread" is defined as a line plus the 2-plane
the twist turns in, so its span is 3 by construction. The exact part is the turn-charge route
(`02_turn_charge.py`): the rotations that keep a p-dimensional pole in place have a free one-
parameter piece only when the space around the pole is a 2-plane, so a turn around a thread exists
only in 3 big directions (exact; the abelian part of SO(2) versus none for SO(n), n at least 3, is
standard Lie theory). That a flip must carry such a turn is an assumption.

### 1c. Does the toy use the knot and chirality math it cites?

Chirality yes, knots no. The trefoil enters only as a rigid handed point set; it behaves exactly
like the screw because both span 3. Knotting (a loop can be knotted only in 3 directions) is
cited, not simulated, as Phase 16 says. One correction: "a p-dimensional sphere can knot only in
p + 2 directions" holds in the piecewise-linear and topological settings (Zeeman, Stallings) but not
for smooth knots (Haefliger 1962 found smooth knotted 3-spheres in 6 directions). For loops (p = 1)
the statement is right.

### 1d. Other breaks

* **48/48 is by construction.** With a count-only gate that allows births while at most 3
  directions are wide, the first 3 directions to grow are the big ones and every later birth
  elsewhere is blocked. The runs check that Phase 13's floor and the gate do not jam; they cannot
  give any number other than the table's.
* **"Starts wider than one block freeze" is a ruler artifact.** With a 1-block ruler every
  direction of a 2 to 6 block start already counts as wide at step 0, so the gate blocks
  everything. With a 7 or 10 block ruler the same starts give 3 in 24/24 (test 3; Phase 16's own
  ruler-10 line agrees). So "Ali's one-block start is required" is overstated: it is required only
  if "wide" means "longer than one block".
* **The small directions conflict with the rest of the model.** Phase 16 needs a small space with
  no mirror symmetry (branch A); with ordinary circles every run freezes (branch B). But the model's
  small directions are circles holding wound poles (Phases 9a, 10, 11), which can be mirrored. Its
  wound-pole runs (D4, "screw 3 in 32/32") use branch A with circles, so they combine two
  incompatible assumptions. A handed small space is possible in principle, but in Kaluza-Klein
  theory it does not come from gravity alone (Witten 1981); it needs extra structure.
* **The gate premise** (births only while the flip is a real event) depends on the global count of
  wide directions, so each birth needs to know the state of the whole universe. No local mechanism
  is given. Phase 16 labels it an assumption; it is the load-bearing one.
* **The pole is not the arrow of time** under this reading (Phase 15 cost, still there). That
  gives up part of Ali's founding picture (the arrow as a 1D pole flipping polarity).
* **Labels in the Phase 16 write-up are honest overall.** The Lean file says it proves coordinate
  flips and arithmetic only. The overstatements are the ones above: 48/48 presented as a finding,
  the freeze presented as physics, and the fixed-placement check presented as a robustness test.
  `HandedSpan.lean` was read but not recompiled here; its four theorems are short and correct by
  inspection (`floor_and_cap` is k = s from k at most s and s at most k).

## 2. The first review's five must-fix items

| must-fix item | status | what is done and what is left |
| --- | --- | --- |
| Relabel the Lean physics claims | partly done | The doc's top list, Phase 15 and Phase 16 now say what Lean checks. Repo docs still tag physics statements as "[Lean]": Phase 9c (`seed_fine_entropy_zero` as zero entropy, `growth_has_no_inverse` as irreversibility, both rejected by the first review), and Phases 13, 14 and 15 (11, 14 and 12 tags). Doc bullets for Phases 12 to 14 still read "(Lean, ...)" on physics claims. |
| Energy of a new block | open | Still three answers: zero (Phase 10), vacuum energy (inflation by births), a ripple quantum (Phase 15). Phase 16 adds a fourth requirement: each birth needs a real pole flip, which Phase 15 ties to emitting a ripple quantum, so "zero energy" and "one flip per birth" now pull against each other. |
| Random births (tilt) vs exact cancellation (3D floor) | open | Untouched. The floor and the only prediction still rest on opposite birth statistics. |
| One pole picture and one block size | partly done | Pole: Phase 16 picks one (a twisted 1D thread). The doc still lists Phase 11's 425/432, which needs tensioned wound poles, and Phase 16's wound-pole runs mix in circles. Block size: closer than the first review said. Phase 10's 800 to 3,000 and Phase 15's 6,000 to 23,000 Planck lengths are both lower bounds from the CMB limit on r, so both hold above about 6,000 to 23,000; the 10 to 30 value (dark energy) is already ruled out. Nobody has written down one value yet. Note: the tilt is measurable only if r is above about 0.01, which needs blocks close to that lower bound. |
| Credit prior work | partly done | Phase 16 credits Möbius, knot theory, Brandenberger and Vafa, Witten, Ehrenfest and Tegmark; some phase sections carry Sources lines. The main text still lacks the list the first review named (Toffoli-Margolus, Loschmidt, Boltzmann/Frautschi/Layzer, Jacobson, Weinberg/Deser, Bombelli-Henson-Sorkin, Amadei-Perez, Josset-Perez-Sudarsky, string-gas tensor tilt). |

New conflicts introduced by Phase 16: the handed small space versus the circle small directions
with wound poles; the alignment assumption (pole along the big directions) versus Phase 15's
free thread with no stated dynamics; "one flip per birth" versus "births carry zero energy".

## 3. Grade of the theory as it stands

| claim | grade | note |
| --- | --- | --- |
| No way to reverse the content of a region of time (Phases 2 to 5) | holds | Unchanged since the first review. |
| Arrow = direction of entropy production; low-entropy one-block start | holds, with caveat | Coarse-grained arrow is standard (Boltzmann, Frautschi); the Lean lemmas do not touch entropy. |
| Forward-step rewind theorem (Phase 6) | holds | Known (Toffoli-Margolus). Chaos kills it in about 100 steps. |
| Gravity from block counts reproduces GR | overstated | Numerics use a fitted scalar clock field; not shown on a Lorentz-invariant grid. |
| At least 3 big directions (Phase 13) | holds, with caveat | Counting is right; needs exactly cancelling births, an assumption that contradicts the births behind the tilt. |
| Each pole shape caps growth at its own span (Phase 16) | holds, with caveat | True given the gate premise and wide-first placement; it is Möbius's fact restated. |
| A twisted 1D pole gives exactly 3 big directions | overstated | Needs four assumptions, two of them new: the pole lies along the growing directions, and the small directions have no mirror symmetry. With a pole that stays put, 9 possible directions give 7 large in 71% of runs. |
| Ali's one-block start is required | overstated | Only with a 1-block ruler for "wide"; wider starts give 3 with a 7 or 10 block ruler. |
| Wound-pole runs give 3 (Phase 16 D4) | broken | Combine a rigid, mirror-free small space with circle small directions, which are mirror-symmetric; with circles everything freezes. |
| 425/432 from the squeeze (Phase 11) | overstated | Needs tensioned poles and a wide start; not the current pole picture. |
| Two-state flip feeds the 2 gravitational-wave polarizations | holds, with caveat | Counting match (2 = D(D-3)/2 at D = 3), suggestive. |
| Tensor tilt n_t about -0.014 to -0.018 | holds, with caveat | Estimate; steeper than inflation. Needs random births (conflicts with the 3D floor), r above about 0.01, and DECIGO-class detectors. Novelty not yet checked against the literature. |
| Births are empty from energy conservation | broken | Premise restated (first review); still open. |
| Dark energy from a tuned leak | holds, with caveat | Fitted, not predicted; published idea. |

Must fix before sharing (carried over and new): the five items above; name the alignment
assumption in Phase 16 and test it; replace or justify the circle small directions; state that
48/48 is by construction and that the wide-start freeze is a ruler artifact; correct the general
knotting statement.

## 4. The next test

**Recommended: does the pole line up with the growing directions on its own?**

Why first: it decides whether Phase 16's 3D survives at all, it is cheap (CPU, about an hour), and
the tools are in place (`analysis/referee2/02_fixed_pole_growth.py` already computes the exact
gate from the actual wide set).

Set-up:
1. Give the pole an orientation: its thread direction and twist plane sit on 3 of the D directions.
   Start it at random.
2. Gate every birth with the exact geometric test from the actual set of wide directions (branch A),
   not a count-only table. Use rulers of 1 and 10 blocks.
3. Move the pole by one of four rules, each with a rate parameter swept over at least 3 decades:
   (i) frozen (done here: no cap); (ii) random turns, unbiased; (iii) passive stretching: the pole is
   carried by the medium, so each birth along a direction stretches the pole's component along it
   and its axes turn toward the directions that grow (computed from the actual birth record, no
   bias written in); (iv) tension: the pole turns toward the shortest directions.
4. D = 5, 9, 12; growth rates 0.003, 0.008, 0.02; 48 universes per line; one-block and 2 to 6 block
   starts.
5. Pass: 3 large directions in at least 90% of runs for rule (iii) across the whole rate sweep, with
   no tuning. Fail: any rule that a physicist would call natural gives D - 2 or freezes.

If stretching passes, the alignment assumption becomes a consequence of expansion, and Phase 16's
claim can be stated with one fewer assumption. If it fails, the twisted-pole route to 3D is out.

Alternatives, ranked below it:
2. **One birth model for both the floor and the tilt.** Births that cancel exactly inside a Hubble
   patch but are independent between patches: does the 3D floor survive, and what tensor tilt and
   r come out? This settles the biggest internal contradiction, but needs more new code.
3. **Literature check of the tilt link** n_t = (2/p)(n_s - 1) against causal-set, string-gas and
   discrete-growth papers. Quick, and it decides whether the one prediction is new.

## References used

- Möbius, Der barycentrische Calcul (1827): mirror images by rotation in one more dimension.
- Zeeman, Unknotting combinatorial balls, Ann. Math. 78, 501 (1963); Stallings (1963): no PL knots
  in codimension 3 or more.
- Haefliger, Knotted (4k-1)-spheres in 6k-space, Ann. Math. 75, 452 (1962): smooth knots in
  codimension 3.
- Witten, Search for a realistic Kaluza-Klein theory, Nucl. Phys. B 186, 412 (1981).
- Brandenberger and Vafa, Superstrings in the early universe, Nucl. Phys. B 316, 391 (1989).
- First referee review and its references: `docs/referee-review.md`.
