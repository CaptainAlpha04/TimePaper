# Phase 9a: what could make space come out 3D?

Phase 8 found that the grid rule works only in 3 space dimensions (orbits, tensor gravity,
sharp waves, atoms), but that this repeats Ehrenfest and Tegmark, and that no local growth
rule we tried made 3 come out on its own. This phase asks the harder question: is there
anything, inside Ali's picture or close to it, that makes space grow into 3 dimensions by
itself, rather than 3 being put in by hand?

Each candidate is tested, red-teamed, and labelled:
**Lean** (proved in `proofs/lean/WhyThree.lean`, core Lean 4.15, no Mathlib, no sorry),
**exact** (closed-form arithmetic), **numerical** (simulation in `analysis/space3d/`),
**estimate**, **published** (known result we reproduce or lean on), **model choice**
(an assumption we add). Each script runs alone and saves its output next to itself.

## Short answer

* **Nothing inside the model as it stands makes 3 emerge.** 670 growth rules (270 steered by
  the Phase 7 gravity, 400 drawn at random) never settle at 3: two near-misses fall apart
  when regrown to 32,000 blocks.
  Entanglement, the spectral flow and the size of the per-block tensor do not choose a
  dimension either.
* **Every route that does pick 3 needs one added assumption.** The best of them:
  1. *Threads that must meet to annihilate* (Brandenberger-Vafa type, published mechanism):
     a real dynamical reason, giving "at most 3 directions grow large", with 3 itself
     borderline. It needs wound threads, which the model does not have yet; Ali's 1D arrow
     pole is the nearest object.
  2. *Swirls must be poles*: a rotation is a pole with a sense only in 3D (Lean). This picks
     exactly 3, but it is a demand we would be making, not something the rule derives.
  3. *Collapse feeding back into growth*: horizons stop clocks, and in 4D and up a fixed share
     of matter always collapses, so Ali's counting law does punish 4D and up. But it favours
     1D and 2D, and 3 wins only if growth is made to follow lasting bound structures.
* **The time order matters, but it does not set the number.** Gluing building blocks with a
  time order (CDT) gives a clean world of the blocks' own dimension; without it you get a
  fractal. Ali's count label is exactly such a time order, so the model is on the right side
  of that divide. But the dimension is whatever the building blocks have (published, AJL).
* **New vs published.** The mechanisms that pick 3 (or 4 in spacetime) are all published.
  What is new here is specific to this model: the negative results for gravity-steered and
  random growth with Ali's lapse, the cluster test of collapse in the full-tensor gravity of
  Phase 7, the fact that the grid's own spectral flow ends at 0 (not 2), and the Lean
  statements of the arithmetic behind each argument.

## 1. Growth rules (scripts 01, 02)

**Gravity-steered growth (01, numerical).** New blocks are born where the Phase 7 field says
(clock rate alpha from the self-sourced potential, energy as seeds, clumps or link count),
and link to blocks chosen by distance and clock rate. 270 rules: energy x links per birth
(m = 2, 3, 4) x parent preference beta in {-4, -1, 0, 1, 4} x link preference gamma in
{-4, 0, 4} x frontier-only or anywhere. 8,000 blocks each, rulers from Phase 8 (size per
doubling, ball, random walk). Controls read 1.0, 2.0 and 2.7 for 1D, 2D and 3D grids.

| Verdict at 8,000 blocks | Rules |
|---|---|
| no single dimension | 246 |
| small world | 22 |
| settles near 3 | 2 |

Red team: both near-3 rules regrown to 32,000 blocks. Size ruler per doubling 15.2/3.0/5.4
and 3.3/6.0/6.4: neither settles. **No gravity-steered rule makes 3.**

**Let the rules run wild (02, numerical).** 400 rules drawn at random from a broad family:
parent weight degree^a x age^c x alpha^beta (gravity switched off for half), 1 to 5 links per
birth drawn from neighbours, neighbours-of-neighbours or rare long jumps, a cap on links per
block, and tidying moves that close triangles or squares. 4,000 blocks each.

| Verdict | Rules |
|---|---|
| ran out of room (stalled) | 52 |
| no single dimension | 309 |
| small world | 19 |
| settles near 1 (threads) | 20 |
| settles anywhere from 1.5 to 20 | 0 |

**No random rule settles at 2 or 3.** The only stable outcome of free local growth is a
thread. This matches Phase 8 and the published network-growth literature: local growth
without a geometric constraint gives trees, threads or small worlds.

What this does not show: a family of 670 rules is not every rule. It shows that 3 is not a
generic outcome of local growth with Ali's ingredients (counts, lapse, links).

## 2. A time order rescues the dimension, it does not choose it (03)

**1+1 CDT (numerical; published answer 2).** Triangles glued between time slices (Ali's count
is exactly such a slicing). Ball 1.99 to 2.21, walk about 2.0, size ruler 2.01/2.22/2.08/2.04
from 1,000 to 16,000 triangles: a clean 2D world.

**2D DT, no time order (numerical; published answer 4).** Same triangles, glued freely, 200
flip sweeps. Ball ruler climbs 2.23 to 2.71 from 500 to 8,000 triangles (toward the known 4;
these sizes are too small to reach it), size ruler noisy (2.16/5.14/3.31/1.87), walk 2
(as published for 2D gravity). A fractal, not a smooth surface.

**Reading (published: Ambjorn, Jurkiewicz, Loll 2001-2005).** In 2+1 and 3+1, CDT gives 3 and 4
the same way: the time order stops the crumpling, and the large dimension equals that of the
glued simplices. So Ali's count label puts the model on the good side (no fractal), but the
number 3 is still chosen when you choose the building block.

Lean: `torus_triangles` (a closed triangulated torus has F = 2V), `strip_sum` (a foliated
history with slice lengths l_t has exactly 2 x sum l_t triangles), the counting behind the
CDT bookkeeping.

## 3. Entanglement and the spectral flow (05, 06)

**Space from entanglement (05, numerical).** Free fermions on a chain, square grid, cubic grid,
random 6-regular network and all-to-all couplings. Keep each site's 6 strongest
mutual-information partners and measure that network's dimension.

| Network the state lives on | Its ball / walk | Entanglement network ball / walk |
|---|---|---|
| chain | 1.00 / 0.99 | 1.00 / 1.00 |
| square | 1.87 / 2.00 | 1.82 / 2.02 |
| cubic | 2.23 / 3.03 | 2.23 / 3.03 |
| random 6-regular | 2.86 / 5.77 | 2.86 / 5.77 |
| all-to-all | none | small world (mean distance 3.7) |

Area law S ~ V^p: p = 0.00, 0.51, 0.69 for 1D, 2D, 3D (expected 0, 0.50, 0.67); all-to-all
gives 0.92 (volume law, no geometry). Letting the state rewire its own links (512 sites,
4 links each, annealed toward lower energy or lower entanglement) does not build a grid:
links on a square 0.01 and 0.09 against 0.05 for random and 1.0 for any grid.
**Entanglement reads the dimension of the network it is given; it does not choose one.**
(Consistent with published emergent-geometry work: Van Raamsdonk, Cao-Carroll-Michalakis,
which all put locality in first.)

**Spectral dimension (06).** Many approaches find that spacetime looks 2-dimensional at the
smallest scales; if Ali's grid did this, that could be a handle on its dimension.
* Ali's grid, exact heat kernel: reads D at large scales, overshoots near one block (4.84 at
  sigma = 1 for D = 4), and falls to **0, not 2**, below the block size (a walker that has not
  taken a step has not left home). [exact]
* A flow from 4 to 2 needs a dispersion term like k^6 (Horava z = 3) above the block scale; the
  nearest-neighbour rule has z = 1. [numerical + published: ds_UV = 1 + d/z] Model choice.
* Grids and random sprinklings read 3 at long walks and less at short ones, with no plateau at
  2 (3D torus 3.13/3.04/3.00; sprinkled 2.20/2.72/3.23). [numerical]
* If you take asymptotic safety's halving ds_UV = D/2 and require ds_UV = 2, only D = 4
  passes (Lean: `half_dimension_iff`). Horava with z = d gives 2 in every d and picks nothing
  (Lean: `horava_two`). So "2 at small scales" picks 3+1 only with borrowed premises.

## 4. Stability fed back into growth (04)

Phase 8's stability filter (published) says only 3D has lasting orbits and atoms. A filter is
anthropic unless instability changes how space grows. Ali's model has one feedback: blocks
spawn when they count, and collapse to a horizon stops clocks.

**Star clusters with horizons (numerical).** 64 equal bodies in 2D to 6D, started in virial
balance, with the full-tensor Newtonian factor (d-2)/(d-1) from Phase 8 (so 2D has no pull at
all). Bodies closer than r_c merge (a horizon). 20 crossing times, 4 clusters per case.

| d | r_c = 0.02 collapsed | 0.005 | 0.001 | escaped (0.001) | still bound (0.001) |
|---|---|---|---|---|---|
| 2 (full tensor, no pull) | 0.00 | 0.00 | 0.00 | 0.92 | 0.08 |
| 3 | 0.67 | 0.43 | **0.21** | 0.10 | **0.69** |
| 4 | 0.82 | 0.84 | **0.85** | 0.14 | 0.01 |
| 5 | 0.68 | 0.77 | 0.81 | 0.19 | 0.00 |
| 6 | 0.62 | 0.79 | 0.55 | 0.44 | 0.00 |

(2D with scalar gravity, for contrast: 0.67 collapsed, 0.33 bound.) As the horizon shrinks
toward a realistic size, collapse in 3D fades, because it needs a near-miss; in 4D and up a
finite share falls in at every r_c, because in a 1/r^(d-2) potential with d >= 4 low angular
momentum falls to the centre, and balanced clusters have E >= 0 (exact: 2K = (d-2)|W|), so
what does not fall in escapes. This is the Phase 8 orbit result seen in a many-body system,
and it holds in the Phase 7 full-tensor gravity. [numerical + exact + published]

**Feeding it into growth (estimate + model choice).** Patches of each dimension start with
equal volume and grow for 50 steps under four laws, using the r_c = 0.001 row:

| d | (i) clocks still running | (ii) bound mass | (iii) directions x clocks | (iv) directions x bound |
|---|---|---|---|---|
| 1 | 0.40 | 0.03 | 0.03 | 0.03 |
| 2 | 0.40 | 0.04 | 0.16 | 0.04 |
| 3 | 0.15 | **0.84** | 0.29 | **0.84** |
| 4 | 0.01 | 0.03 | 0.02 | 0.03 |
| 5 | 0.01 | 0.03 | 0.03 | 0.03 |
| 6 | 0.03 | 0.03 | **0.46** | 0.03 |

* (i) Ali's own counting law (a patch grows as fast as its clocks run; horizons stop clocks)
  punishes 4D and up, but 1D and 2D, with nothing to collapse, grow fastest.
* (iii) If more directions mean more births and escaped matter keeps its clocks running,
  high dimensions win, because whatever does not collapse escapes.
* (ii) and (iv): 3D wins only when growth follows matter held in lasting bound structures.
  That rewards structure by hand. Lean: `structure_law_dominates` (a growing patch overtakes
  any fixed multiple of one that does not grow), `calm_iff_le_three` and
  `collapse_filter_not_three` ("stable orbits or no pull" holds for d <= 3, so collapse alone
  keeps 1, 2 and 3 and cannot single out 3).

Red team: a horizon freezes very little volume, so tying growth to matter at all is a strong
assumption; 4 clusters per case make the rows noisy (6D moves from 0.79 to 0.55 between r_c
rows). **Collapse is a real feedback in Ali's rule and it rules out 4D and up, but it picks 3
only if growth is told to follow lasting structure.**

## 5. What the per-block tensor can and cannot do (07)

| Spacetime D | Tensor numbers | Waves | Swirl planes vs axes | Newton G scale-free | Maxwell scale-free |
|---|---|---|---|---|---|
| 3 (2+1) | 6 | 0 | 1 vs 2 | no | no |
| **4 (3+1)** | **10** | **2** | **3 vs 3** | no | **yes** |
| 5 (4+1) | 15 | 5 | 6 vs 4 | no | no |
| 6 (5+1) | 21 | 9 | 10 vs 5 | no | no |

[exact; published counting]

* **Swirls as poles (Lean `swirl_axis_iff`).** A rotation in d dims has d(d-1)/2 numbers; it is a
  pole with a sense (Ali's 1D arrow picture) exactly when d = 3. Random rotations confirm it:
  odd d has a fixed axis, even d has none, and only d = 3 carries the whole swirl on that axis.
  This picks exactly 3, **if** we demand that swirls are poles. Model choice.
* **The neighbours coincidence is a red herring (Lean `neighbours_coincidence`,
  `owned_links_match`).** 2d cubic neighbours equal d(d+1)/2 tensor numbers only at d = 3, but
  each link is shared, so a block owns d links, which matches only at d = 1. A simplex has as
  many edges as the tensor has numbers in every d (why Regge calculus works everywhere).
* **Flatness picks nothing (Lean `forman_flat`, numerical check).** The augmented Forman
  curvature of every grid edge is 0 in 1D to 4D, so "empty space is flat" holds in any d.
* **Other facts (published).** Cross products exist in 3 and 7 (picks 3 or 7). Circles knot only
  in 3D, but swirl cores in d dims are (d-2)-dimensional and codimension-2 knots exist in every
  d. Self-dual 2-forms and scale-free Maxwell pick 3+1, but they describe fields on the grid;
  the grid rule itself works the same in any D (Phase 8).

**The tensor's size follows the dimension; it does not set it.**

## 6. Threads that must meet (08)

Brandenberger and Vafa (1989): start small in every direction with threads wound around each.
Wound threads hold their direction small; opposite windings annihilate only if they meet.
Two strings sweep 2D sheets, which generically meet only when 2 + 2 >= d + 1, so d <= 3
(Lean `worldsheets_meet_iff`).

**Meeting on a grid (numerical; Polya, Erdos-Taylor).** Within 4,000 steps, a walker returns home
with chance 0.99, 0.72, 0.35, 0.23 in 1D to 4D; two tracks cross with chance 1.00, 0.99, 0.87,
0.39, 0.14, 0.03 in 1D to 6D.

**Self-consistency toy (numerical, own code; mechanism published).** K large directions grow
together (one block inserted at random every g ticks), 3 stay 3 blocks wide, 10 thread pairs
per large direction random-walk in the other directions and annihilate on meeting. Share of
threads that annihilate before expansion freezes them, 12 universes each:

| K large | fast growth (g = 2) | medium (g = 8) | slow (g = 32) |
|---|---|---|---|
| 1 | 1.00 | 1.00 | 1.00 |
| 2 | 0.73 | 0.92 | 1.00 |
| 3 | 0.09 | 0.28 | 0.61 |
| 4 | 0.01 | 0.03 | 0.11 |
| 5 | 0.00 | 0.00 | 0.01 |
| 6 | 0.00 | 0.00 | 0.00 |

Up to 2 directions free themselves fully; 3 do so only partly (more when growth is slow);
4 or more stay pinned. The drop sits where walkers in K-1 large directions stop being sure to
meet (Lean `walkers_meet_iff`: K - 1 <= 2 iff K <= 3). **This is a real mechanism that caps the
number of large directions at about 3.**

Red team: (a) it needs wound threads, which the model does not have; Ali's arrow as a 1D pole
is the closest object, and making it wound and able to annihilate is a model choice; (b) the
published literature finds the mechanism fragile: it needs the threads to stay in thermal
contact long enough (Easther, Greene, Jackson, Kabat 2003; Danos, Frey, Mazumdar 2004);
(c) our toy shows 3 as borderline, not as a sharp winner; the outcome depends on how fast
space grows.

## Working

* Time order (Ali's count) keeps the glued dimension clean, no fractal [numerical + published].
* Thread annihilation caps large directions at about 3 [numerical toy + Lean arithmetic +
  published mechanism; needs wound threads, model choice].
* "Swirls are poles" picks exactly 3 [Lean; the demand is a model choice].
* Collapse stopping clocks punishes 4D and up in Ali's own counting law [numerical + exact];
  3 wins only if growth follows bound structure [estimate + model choice].

## Not working

* Gravity-steered growth: 270 rules, none settles at 3 [numerical].
* Random local growth: 400 rules, only threads settle [numerical].
* Entanglement: reads the dimension it is given [numerical + published].
* Spectral flow: Ali's grid ends at 0, not 2; 2 needs z = 3 [exact + numerical]; picking 4D
  needs asymptotic safety's halving [Lean arithmetic + published].
* Tensor size, neighbour counts and flatness: no choice of dimension [Lean + exact].
* Stability alone: the collapse filter keeps 1D, 2D and 3D [Lean]; Ali's counting law then
  favours 1D and 2D, and "more directions grow faster" favours high dimensions [estimate].

## What this means for the theory

The question "why 3?" is now sharper. Ali's model contains two things that matter: a time
order (the count), which is the ingredient that stops random gluing from producing fractal
junk, and a 1D arrow pictured as a pole. Neither the growth rules nor the gravity of Phase 7
pick a number of directions by themselves, and nothing about the per-block tensor forces one.
Gravity does knock out 4 and more directions (matter there keeps falling into horizons and
freezing its clocks), but it leaves 1 and 2 standing.
So 3 is still an input today. The most promising way to make it an output is to give the
arrow's pole a physical job: if poles are wound threads that hold their direction small and
can only cancel by meeting, then at most about 3 directions can open up, and that is a
dynamical reason, not a filter. Phase 8 found that unchecked growth keeps adding directions;
a push toward more directions plus a cap at 3 would leave exactly 3 (estimate: this pairing is
the shape of an answer, not yet a result). The thread idea is published (Brandenberger-Vafa) and known to be
delicate, so the honest next step is a concrete version inside the grid: define what a wound
pole is in block terms, check that opposite poles cancel when they meet, and see whether a
grid that starts small in every direction ends with 3 large ones.

## References

Ambjorn, Jurkiewicz, Loll, PRL 85 (2000) 924; PRL 93 (2004) 131301; PRL 95 (2005) 171301.
Brandenberger, Vafa, Nucl. Phys. B316 (1989) 391. Sakellariadou, Nucl. Phys. B468 (1996) 319.
Easther, Greene, Jackson, Kabat, PRD 67 (2003) 123501. Danos, Frey, Mazumdar, PRD 70 (2004) 106010.
Ehrenfest (1917); Tegmark, Class. Quant. Grav. 14 (1997) L69.
Horava, PRL 102 (2009) 161301. Lauscher, Reuter, JHEP 0510 (2005) 050.
Van Raamsdonk, Gen. Rel. Grav. 42 (2010) 2323. Cao, Carroll, Michalakis, PRD 95 (2017) 024031.
Polya (1921); Erdos, Taylor (1960). Massey, Amer. Math. Monthly 90 (1983) 697.
Forman, Discrete Comput. Geom. 29 (2003) 323.
