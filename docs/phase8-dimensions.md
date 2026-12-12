# Phase 8: how many dimensions does the rule want?

Two questions, asked of the Phase 7 rule (growing grid, full tensor per block, energy as
source, reversible update next = F(now) - previous):

1. **Satisfiability.** Put the rule in 1, 2, 3, 4, 5 (and where cheap 6, 7) space dimensions.
   In which does it still give a working world: gravity at all, stable orbits, sharp waves,
   stable atoms, no preferred frame, a sensible time direction?
2. **Emergence.** Fix no dimension. Start from one block at count 0 (the Big Bang seed) or
   from a small random graph, grow by local rules only, and measure which dimension the
   result settles on, if any.

Labels: Lean-proven, exact, numerical, estimate, published, model choice.
Code: `analysis/dimensions/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/Dimensions.lean` (core Lean 4.15, no Mathlib, no sorry).

## Short answer

* **Satisfiability: only 3 space dimensions passes every test.** 1D and 2D have no real
  gravity once the full tensor is used; 4D and up lose stable orbits and stable atoms; even
  dimensions also lose sharp waves. One time dimension is required.
* **This is a reproduction, not a discovery.** Every one of these results is in Ehrenfest
  (1917), Tangherlini (1963), Hadamard (1923), Deser-Jackiw-'t Hooft (1984) and Tegmark
  (1997). What is new is only that Ali's grid rule inherits all of them unchanged: the
  rule does not add a reason for 3 and does not break any of the standard reasons.
* **Emergence: no local growth rule we tried picks 3.** Graph growth gives either thin
  threads (dimension 1) or small worlds whose measured dimension keeps climbing. Growth in
  open space fills whatever room it is given. Ali's tick-by-tick Big Bang adds exactly one
  time dimension and takes the space dimension from whatever network it grows on.

## Part 1. Satisfiability, dimension by dimension

| Test | 1D | 2D | 3D | 4D | 5D+ | Label | Script |
|---|---|---|---|---|---|---|---|
| Gauss pull from the leak-free rule, force ~ 1/r^(d-1) | 1/r^0 | 1/r | 1/r^2 | 1/r^3 | 1/r^4 | numerical + exact | 01 |
| Stable circular orbits (Newtonian) | yes (confining) | yes | yes | no | no | Lean + numerical + published | 01 |
| Stable orbits in full GR (Tangherlini) | n/a | n/a | yes, down to 3 horizon radii | none at all | none at all | numerical + published | 01 |
| Gravity has local degrees of freedom (waves, tidal pull in empty space) | no (Einstein tensor = 0) | no (Weyl = 0) | yes (2 polarizations) | yes (5) | yes (9, 14) | Lean + exact + published | 02 |
| Newtonian limit of the full tensor rule, factor (d-2)/(d-1) | none | 0 (no attraction) | 1/2 | 2/3 | 3/4.. | exact + published | 02 |
| Sharp waves (silence after a clap) | kick leaves a step | rings | sharp | rings | sharp (odd d) | numerical + published | 03, 03b |
| Stable atoms (Coulomb in d dims) | confining, no ionization | confining (log) | yes, -1/2 | falls to centre or no bound state | falls to centre | numerical + published | 04 |
| Random sprinkling keeps Lorentz symmetry | yes | yes | yes | yes | yes | numerical + published | 05 |
| Regular grid direction error (diagonal vs axis) | none | sqrt 2 | sqrt 3 | 2 | sqrt d | exact | 05 |
| Time dimensions: 1 well posed; 0 or 2 blow up | | | | | | numerical + published | 06 |

### Details and numbers

**Gravity's pull (01 A, numerical).** Lattice Green's function of the leak-free rule, fitted
pull exponents 0.00, 1.00, 2.01, 3.06, 4.53 for d = 1..5 against Gauss 0..4. The 4D and 5D
boxes are small (96^4, 40^5), which is why their fits drift high. Why it holds in any d:
summed flux telescopes (Phase 7, `gauss_telescope`).

**Orbits (01 B, Lean + numerical).** For potential 1/r^n the curvature of the effective
potential at a circular orbit is n(2-n)B (`orbit_curvature`). With n = d - 2 this is positive
only for d = 3, zero for d = 4, negative for d >= 5 (`orbit_stable_iff_three`,
`orbit_unstable_five_up`); d = 2 (log potential) is stable (`log_orbit_curvature`). Simulated
orbits with a 1% kick over 40 turns: d = 2 and 3 stay within 2% and 4%; d = 4 leaves after
4.4 turns, d = 5 after 1.6, d = 6 after 1.3, d = 7 after 1.1.

**Orbits in full GR (01 C, numerical + published).** Tangherlini effective potential: in 3D
the innermost stable orbit sits at 3.01 horizon radii (exact value 3); in 4, 5, 6 space
dimensions no stable circular orbit exists for any of 600 angular momenta tried.

**Gravity in 1D and 2D (02, Lean + exact + published).** With the full tensor (the only form
that worked in Phase 7):
* In 1+1 dimensions the Einstein tensor of any metric is identically zero (sympy, general
  metric): matter cannot curve anything. No gravity.
* In 2+1 dimensions the Weyl tensor has no components (12 x count = D(D+1)(D+2)(D-3),
  `weyl_identity`, `weyl_zero_iff`; sympy confirms 0 nonzero components on a general metric).
  Empty space is flat; a mass only makes a cone (deficit angle), with no pull on a resting
  particle and no waves.
* Gravitational waves need D(D-3)/2 > 0, i.e. D >= 4 spacetime dimensions
  (`polarizations_pos_iff`): 2 polarizations in 3+1, none below.
* `only_three` (Lean): waves exist and orbits are stable together exactly for d = 3.

**Waves (03, 03b, numerical + published).** Ali's reversible rule is the wave equation.
Energy arriving after the front, divided by energy in the front, for a displacement pulse
at distance 200: d = 3: 3e-8, d = 5: 2.5e-8, d = 7: 1.7e-8 (silence) against d = 2: 2e-3,
d = 4: 1.6e-5, d = 6: 2.8e-7 (ringing). In 1D a kick leaves a permanent step (late signal
equals the peak). Red-team check (03b): refining the grid by two cuts the odd-d residue
by 100 to 600 times while the even-d tail stays fixed, so the odd-d residue is grid error
and the even-d tail is real. On actual square and cubic grids (03 B) the same pattern
holds: 1D 134, 2D 0.48, 3D 2.3e-7.

**Atoms (04, numerical + published).** Radial Schrodinger equation with a d-dimensional
Coulomb potential, ground energy as the grid is refined: 3D settles at -0.5 (hydrogen).
1D and 2D settle at positive energies (0.81, 0.18) because the potential grows without
limit: everything is bound forever, no ionization, no chemistry as we know it. 4D: weak
coupling has no bound state (energy shrinks as 1/box^2: 6.2e-3, 1.5e-3, 3.9e-4, 9.6e-5);
strong coupling falls to the centre (energy runs away, -319 to -8.2e4). 5D and 6D fall to
the centre.

**No preferred frame (05, numerical + exact + published).** A regular grid has a direction
error of exactly sqrt(d) between diagonal and axis steps (exact), and it shows up as a
frame dependence in d = 1, 2 (rest vs moving link rapidities 1.43 vs 1.20, 1.07 vs 1.45).
Randomly sprinkled blocks give identical rest and moving statistics in d = 1, 2, 3 (1.75/1.75,
1.89/1.89, 1.65/1.65), matching Bombelli-Henson-Sorkin 2009. The random set also reads back
whatever dimension it was built in (Myrheim-Meyer 2.03, 2.99, 4.02, 4.94, 6.09 for spacetime
dimension 2 to 6). So Lorentz symmetry survives in every d: it does not select 3.

**Time dimensions (06, numerical + published).** Ali's one-count-per-block gives one time
dimension by construction. Check of the alternatives on the same rule: with 0 time
dimensions a ripple grows as e^(k t) (measured 3.83 and 19.82 against exact 4 and 20);
with 2 time dimensions short ripples grow (6.76, 19.41 against 6.93, 19.60). Only one time
dimension gives a predictable world (Hadamard, Tegmark 1997).

### Honest reading of Part 1

The rule allows any number of dimensions mathematically, but only 3+1 gives orbits, atoms,
gravity waves and clean signals together. This is the same answer, for the same reasons,
as Ehrenfest and Tegmark: the grid rule inherits standard physics and adds nothing that
favours or disfavours 3. It is an anthropic-style filter (which worlds would work), not a
mechanism that makes space 3D.

## Part 2. Emergence: does growth pick a dimension?

Rulers used: size ruler (how fast the mean distance grows when blocks double), ball growth
(Hausdorff), random-walk return (spectral), and for causal histories Myrheim-Meyer and
midpoint scaling. A rule counts as settling only if the rulers agree within 30% and do not
drift with size. Controls: 1D and 2D grids read 1.0 and 2.0; a 3D grid of 20,000 blocks reads
2.7 to 3.2 (finite-size, known bias).

| Growth rule (20,000 blocks unless noted) | What it gives | Label | Script |
|---|---|---|---|
| Random attachment tree | small world, rulers disagree (6 to 9 vs walk 1.2 to 1.6) | numerical | 07 |
| Tree with at most 3 links per block | climbs 4.4 to 6.2 | numerical | 07 |
| Triangle-closing growth | small world, climbing | numerical | 07 |
| Simplex gluing (triangles, tetrahedra, 4-simplices) | small world, climbing | numerical | 07 |
| Ali's Game-of-Life spread, room 4/6/8, birth needs 2/3/4 neighbours | settles at 1.0 (threads) | numerical | 07 |
| Game-of-Life spread, room 12 | 5.8 to 7.5, climbing | numerical | 07 |
| Square-closing growth | rulers disagree, walk drops toward 1 | numerical | 07 |
| Game-of-Life spread in open space, every birth set, rooms 4/6/8 | grows with the room: about 3.5 / 4.5 / 5.0 | numerical | 09 |
| Same, 24,000 blocks, rooms 3/4/6/8/10 | 2.9 / 3.7 / 4.9 / 5.5 / 5.8 | numerical | 09 (red team) |
| Causal set from one first event (originary percolation) | drifts with size, no plateau (e.g. 3.3 to 1.4 at p = 0.02) | numerical | 08 A |
| Ali's ticks on a 1D / 2D / 3D / 4D grid | 1.99 / 2.89 / 3.80 / 4.22 and still rising: space dim + 1 | numerical | 08 B |
| Ali's ticks on grown graphs (tree, closure, simplex, life) | inherits the graph: climbing or 1+1 | numerical | 08 B |
| Events only, each born on top of present events | single thread, exactly 1D | Lean | 08 C |

Notes:
* **Ali's tick model adds exactly one time dimension** (08 B, numerical): the history of a
  d-dimensional network of blocks reads d + 1 (slowly approaching it from below, as expected
  for finite runs). The count field never makes space; it rides on the space it is given.
* **Without blocks that persist, there is no space** (08 C, Lean): if each new event must be
  born on top of events of the present, the present never widens (`present_never_widens`)
  and the history is one chain (`single_thread`). Space needs something that survives from
  tick to tick (Ali's blocks), and their network has to come from somewhere.
* **False-positive warning.** Small-world rules climb through every value, so any one
  snapshot can read "4" (simplex gluing read 4.50 at one size, the tree 3.91). Reading a
  single size would have produced fake hits for 3+1. Only rules that hold steady across
  sizes count, and none holds at 3.
* The Myrheim-Meyer ruler itself is unambiguous: the ordering fraction strictly decreases
  with dimension (`mm_ruler_strict`, checked D = 1..12 in Lean).

### Honest reading of Part 2

Nothing we grew settles on 3 space dimensions. Local graph rules make either threads or
small worlds; open-space growth takes whatever room it is given; the Big Bang seed with
"only +1" builds a time direction, not space. This matches the known state of the field:
in causal dynamical triangulations and causal sets, 3+1 emerges only with extra structure
(fixed time slicing, a carefully tuned action, or dimension put into the sprinkling).

## Red-team notes

* 4D and 5D lattice gravity fits use small boxes; the exponents (3.06, 4.53) are biased but
  the orbit and atom conclusions do not depend on them (they use the exact 1/r^(d-1)).
* "Stable orbit" in 2D is Newtonian only. With the full tensor 2D has no attraction at all,
  so 2D fails anyway.
* The 2D atom result assumes a log Coulomb potential (what Gauss's law gives in 2D).
* Emergence used 13 graph rules and 18 open-space settings, not all possible rules. The
  conclusion is "none of these picks 3", not "no rule can".
* Game-of-Life in open space: an early 3,000-block run read about 3.3 in every room. That was
  the measuring window. At 24,000 blocks the reading follows the room. Recorded here so the
  artifact is not mistaken for a result.
* The 3D grid control reads 2.7 to 3.2 at 20,000 blocks, so emergence readings carry roughly
  10% finite-size bias downward.

## What this means for the paper

* Safe claim: the growing-grid rule with full-tensor gravity is consistent only in 3+1
  dimensions, for the standard reasons (published; we reproduce them on the grid).
* Not supported: that the grid or the Big Bang seed explains why space is 3D.
* Open: what fixes the network of blocks? Options to test next are a tuned action on the
  growth (as in causal dynamical triangulations), or a growth rule weighted by the Phase 7
  gravity itself (so geometry and growth feed back).

## References

Ehrenfest 1917 (orbits and dimension); Tangherlini 1963 (higher-dimensional black holes);
Hadamard 1923 (Huygens' principle); Deser, Jackiw, 't Hooft 1984 (2+1 gravity);
Tegmark 1997 (dimensionality of spacetime); Myrheim 1978, Meyer 1988 (ordering fraction);
Bombelli, Henson, Sorkin 2009 (discreteness without symmetry breaking); Rideout, Sorkin 2000
(transitive percolation); Ambjorn, Jurkiewicz, Loll 2005 (spectral dimension in CDT).
