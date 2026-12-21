# Phase 18: the global shape of space

Ali's request (Dec 21): test the shape of space "across all the proposed shapes", and see "which
shapes emerge naturally based on the mathematics and the way we are evolving it".

Labels: Lean-proven, exact, numerical, estimate, published, assumption. No Lean this phase.
Code: `analysis/topology/` (each script runs alone; output saved next to it).
Pre-registration: `analysis/topology/PREREGISTRATION.md`, committed before the main runs.

## Short answer

**No shape rescues births-along-the-pole, and no shape appears on its own unless the gluing rule
carries positive curvature, in which case it is always the 3-sphere.**

* Every closed orientable shape can hold one defect-free screw pole (exact, Stiefel 1935). Only the
  flat 3-torus (and the open ball) let it be the same everywhere. The 3-sphere forces a twisted
  (Hopf) pole in one of two twist senses; the Poincare dodecahedral space allows only one sense.
  A non-orientable shape cannot hold a handed pole at all.
* Starting from many independent local poles, neighbour alignment finds one global pole on the
  torus (100%), half-turn space (90%) and Poincare space (90%), not quite on the ball (85%), never
  on the 3-sphere (0%), because its two twist senses freeze side by side. A held seed of one sense
  in 1 to 5% of blocks fixes the 3-sphere (33 to 100%).
* Births along the pole with 125 local poles: closed shapes beat the ball by 9 to 16 points at
  medium alignment strength, but no shape reaches 90% in every line, and wide starts stay at or
  below 69% on every shape. The Phase 17 weakness (needs one pole and a one-block start) remains.
* With no shape put in: growth in a flat background never closes; random nearby gluings never give
  a manifold; zipping edges once 3 blocks surround them closes into the 3-sphere every time (8
  blocks, the surface of a 4D cube). Flat (4) and negative (5) curvature rules never close.

What this means for the whole theory: the global shape is an input, set by the curvature of the
gluing rule. If space closes on its own, the model picks the 3-sphere, and then the pole has to
twist (Hopf), with a left-right choice that a small seed settles. This connects to the open
"chiral small directions" problem from the second review: a closed shape supplies a handedness for
free only if it is a quotient like the Poincare space.

## Part A1: which shapes can hold one pole (exact / published)

The pole here is Phase 16's screw: an oriented thread plus a twist plane with a fixed handedness,
which is a frame field in the shape's own 3 directions.

| Shape | Orientable | One defect-free pole | Can it be the same everywhere | Forced pattern |
|---|---|---|---|---|
| Open ball (all phases so far) | yes | yes | yes | uniform; edges at 0 |
| 3-torus | yes | yes | yes (flat, no holonomy) | uniform |
| Half-turn space | yes | yes | no: a loop comes back turned by 180 degrees | turns by a half turn along one direction (a screw made by the shape) |
| Klein bottle x circle | no | no handed pole | no | a wall is forced on every mirror loop |
| 3-sphere | yes | yes (a Lie group) | no: positive curvature | Hopf frame, left or right twist sense, equal cost |
| Poincare dodecahedral space | yes | yes | no | left Hopf frame only (the right family does not survive the gluing) |

Checks in `01_exact_facts_output.txt`: the 120 elements of the binary icosahedral group close under
multiplication and act freely (smallest shift 0.618 = 2 sin(pi/10)); the left Hopf frame matches
itself exactly after the gluing, the right one misses by 2.0.

Sphere family (published, Adams 1962): a sphere S^m holds 3 everywhere-independent directions only
when m + 1 is divisible by 4. So S^3 is the smallest sphere that can hold a screw pole without a
defect (S^1 holds only a thread, S^2 and every even sphere hold nothing). This is a "why 3" hint
inside the sphere family only; tori hold a pole in any number of dimensions.

Hopf frames are known minimisers of bending among unit fields on S^3 (Gluck and Ziller 1986, Brito
2000), so the Hopf pattern is the best a pole can do there (published; the numbers below agree).

## Part A2: does local alignment find the one pole? (numerical)

About 6,000 blocks per shape, a random independent pole in every block, neighbours pull on each
other through the shape's own transport, noise lowered slowly (1,500 sweeps) then 300 more sweeps.
Bar: no misaligned links and energy within 5% of the best exact pattern, in at least 90% of runs.

| Shape | Pass (20 runs) | What it ends as |
|---|---|---|
| 3-torus | 100% | uniform pole |
| Half-turn space | 90% | the half-turn screw pattern (energy equals the exact one) |
| Poincare space | 90% | left Hopf pole, no defects (coherence 1.000) |
| Open ball | 85% | uniform, but 3 of 20 runs keep trapped defects |
| 3-sphere | 0% | frozen mixture of left and right twist (coherence 0.40 and 0.34), about 1,100 bad links |
| 3-sphere on the 600-cell (regular grid check) | 0% | the same mixture, identical in every run |
| Klein bottle x circle | 0% | uniform pole plus the forced wall (648 links, exact minimum) |

Why the 3-sphere fails (`05_s3_twist_sense_output.txt`): hold 1% of blocks fixed on one twist
sense and it orders in 33 to 50% of runs; hold 5% and it orders in 100%, in whichever sense was
seeded. So the failure is the tie between two equal twist senses, not a missing pattern. The
Poincare space has no tie: started on the right-twist pattern, it relaxes to the left one.

A fast quench (150 sweeps) leaves trapped defects on every shape (0 to 10% pass), as in the Kibble
picture of fast cooling. Shape does not help there.

## Part A3: births along the pole with many local poles (numerical)

Phase 17's surviving rule, with 125 regions each holding its own pole. Regions share the direction
lengths (an assumption: homogeneous growth); births in a region follow that region's pole; every
birth stretches every pole (carried by the medium); neighbouring poles align at rate J. The pole's
directions are the same in every region (an assumption: no internal twist between regions). The
shape enters only through who neighbours whom. 48 toy universes per line.

Share of universes with exactly 3 large directions, one-block start (D = 5 / 9 / 12):

| J | Ball | 3-torus | 3-sphere | Poincare |
|---|---|---|---|---|
| 0 (Phase 17's independent poles) | 15 / 10 / 8% | same | same | same |
| 0.01 | 2 / 8 / 8% | 15 / 29 / 29% | 10 / 10 / 17% | 15 / 27 / 19% |
| 0.1 | 67 / 65 / 67% | 81 / 92 / 85% | 67 / 79 / 85% | 79 / 88 / 83% |
| 1 | 94 / 90 / 92% | 94 / 94 / 90% | 94 / 92 / 90% | 98 / 88 / 88% |

(90% in this table is 43 of 48 universes, which is 89.6%, just under the bar.)

Wide starts (2 to 6 blocks) at J = 1: 38 to 69% on every shape. Full tables:
`03_births_on_shapes_output.txt`.

Against the pre-registered bars:
* Keeps 3D: no shape passes at any J. At J = 1 all four sit at 88 to 98%, each with at least one
  line just under 90%.
* Shape helps: yes at medium coupling. The torus beats the ball by 11 points at J = 0.01 and 13 at
  J = 0.1; the Poincare space by 16 at J = 0.1; the 3-sphere by 9 (just under the bar). At J = 1
  the gap is gone (-1 to +5).
* Fixes wide starts: no shape.

Exact reason the shape can do little here: the space of possible poles (3 directions inside D) has
no holes for D of 5 or more, so no shape can trap a twist in it; the shape only changes how fast
regions agree. The ball's lower count of neighbours (4.8 against 6.0 to 6.8, because of its edges)
is part of why closed shapes do better; this was not separated out.

A side result: weak alignment (J = 0.001) is worse than none (0 to 4% against 8 to 15%), because
pulling poles toward their average spreads births over more directions before the medium has picked
any.

## Part B: no shape put in (numerical, with exact backing)

Pure outward growth from one seed always stays a ball, so the gluing rule is the real input.

| Rule | Closed | True 3-manifold | Topology that appears |
|---|---|---|---|
| B1 flat background, fronts glue where they meet (1, 8, 64 seeds, 50,000 blocks) | 0% | n/a (has a surface) | one piece; inside a ball for 1 seed (95%); seams and cavities with many seeds |
| B2 zip when 3 blocks surround an edge | 100% | 100% | 3-sphere, 20 of 20, always 8 blocks, fundamental group trivial |
| B2 zip at 4 (flat) | 0% | n/a | rule conflict in 20 of 20 (see below) |
| B2 zip at 5 (negative) | 0% | n/a | still open at 2,000 blocks in 20 of 20 |
| B2 random 3 or 4 per edge | 25% | 5% | 1 of 20 a 3-sphere; 4 closed but broken; 15 rule conflicts |
| B2 random 3, 4 or 5 | 5% | 0% | 1 closed but broken; 19 rule conflicts |
| B3 tree, then glue each free face to a nearby one (handed gluings) | 100% | 0% | corners merge into 1 or 2 points; vertex links are not spheres |
| B3 same, any gluing | 100% | 0% | mostly an edge glued to itself backwards |

Against the bar ("closed manifold in at least 90%, one topology in at least 90% of those"): only
B2 with k = 3 passes, and the shape it gives is the 3-sphere. The torus and the Poincare space never
appear on their own.

Exact backing:
* A finite pile of cubes in flat space always has a surface, so B1 can never close.
* With 3 blocks around every edge, the complex is the regular {4,3,3} tiling: the surface of the 4D
  cube, 8 cubes, the 3-sphere (Coxeter). With 4 it is the flat cubic tiling and with 5 the
  hyperbolic {4,3,5} tiling; both are infinite, so a front moving outward never meets itself.
  Only positive curvature makes the front come back around and close.
* The torus needs a long-range identification (opposite sides glued) that no local rule here
  supplies. The Poincare space needs dodecahedra glued with a one-tenth twist, not cubes.
* Random face pairings almost never give manifolds (Dunfield and Thurston's random 3-manifold
  work for comparison); B3 agrees.

Implementation limit, stated plainly: for k = 4 and the mixtures, the zipper meets edges where
several sheets of blocks arrive with no background to say which sheet is next to which, and
breaks there. These are counted as "the rule does not say what to glue", not as a topology. A
better implementation might follow the flat case further, but by the exact argument above it still
would not close.

## Breaking the results (referee style)

1. **Grid artefacts on the round shapes?** The 3-sphere fails the same way on the perfectly regular
   600-cell (120 blocks) as on 6,000 random points. Energies on random point grids can sit 10%
   below the exact Hopf pattern, because the grid is uneven; the pass bar uses misaligned links,
   which are clear either way (0 against about 1,000).
2. **Anneal speed tuned?** Slow anneal tested and a fast quench; the shape ranking holds under the
   slow one; the fast one fails everywhere.
3. **Was Poincare's success forced by its smaller size?** At equal block count it is 120 times finer
   than the 3-sphere. The seed test shows the 3-sphere at the same block count orders with a 5%
   seed, so the twist-sense tie, not resolution, is the difference.
4. **A3 depends on two assumptions** (shared lengths, no twist between regions). The pole's own
   directions do not feel the shape's curvature here. A model where they do is not built.
5. **Bars moved after running?** No. Three changes from the pre-registration, all before reading
   results that they could affect: B1 grown to 50,000 blocks (fronts had not met at 20,000), B2
   capped at 2,000 blocks (speed), B3 does not glue a block to itself (it collapses at once).
6. **Topology checker** verified on one-cube 3-torus (Betti 1, 3, 3, 1), half-turn space and
   Klein bottle x circle (non-orientable), hollow cubes, rings, and the 8-cube 3-sphere.

## Working / not working

Working:
* Exact map of which shapes hold one screw pole, which force a twist, and which pick a handedness.
* S^3 is the smallest sphere that holds a screw pole (published, Adams).
* Torus, half-turn space and Poincare space reach one defect-free pole from many local poles.
* A small seed of one twist sense settles the 3-sphere; the Poincare space settles it by itself.
* Closing space helps births-along-the-pole by 9 to 16 points at medium coupling.
* A positive-curvature gluing rule closes space into the 3-sphere every time.

Not working:
* No shape makes births-along-the-pole reach 90% everywhere, and none fixes wide starts.
* The 3-sphere alone freezes into mixed twist senses.
* Non-orientable shapes cannot carry the handed pole.
* No rule produces the torus or the Poincare space on its own; flat and negative curvature never
  close; random nearby gluings never give a manifold.
* The global shape remains an input (through the curvature of the gluing rule).

## Observations to keep in mind (published)

Luminet et al. (2003, Nature) proposed the Poincare dodecahedral space to explain the weak large-scale
CMB signal. Searches for matched circles in the sky (Cornish, Spergel and Starkman 1998; Cornish et
al. 2004; Planck 2013 and 2015 topology papers) found none, which rules out a dodecahedral space
small enough to matter for that signal. Larger versions, and a 3-sphere larger than the visible
universe, are not ruled out.

## Credits

Poincare (1904) and Weber and Seifert (1933) for the dodecahedral space; Hopf (1931) for the Hopf
fibration; Stiefel (1935) for every orientable 3-manifold holding a frame; Adams (1962) for vector
fields on spheres; Gluck and Ziller (1986) and Brito (2000) for Hopf fields as minimisers; Kibble
(1976) for defects left by fast cooling; Eden (1961) for the growth process in B1; Coxeter (Regular
Polytopes) for the {4,3,k} tilings; Ambjorn, Jurkiewicz and Loll for emergent geometry from gluing
rules; Dunfield and Thurston for random 3-manifolds; Thurston and Perelman for the classification
behind reading off topology from the fundamental group.
