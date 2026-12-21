# Phase 18 pre-registration (written and committed before the main runs)

Ali's request (Dec 21): test the global shape of space "across all the proposed shapes", and see
"which shapes emerge naturally based on the mathematics and the way we are evolving it".

Labels: Lean-proven, exact, numerical, estimate, published, assumption.

## What the toy can and cannot see (stated before running)

Phase 17's births-along-the-pole toy tracks only D direction lengths L_i and one pole frame. A box
with edges and a D-torus give the same lengths, so that toy cannot tell shapes apart (exact, by
construction). Shape can only matter through (a) whether one coherent pole can live on the space,
and (b) how separate regions' poles merge. So Part A tests those two things on real discretised
shapes, and Part B grows space with no shape put in.

## Part A: closed shapes

Shapes: open ball with edges (control), flat 3-torus T3, half-turn space (flat, orientable, one
twisted gluing), K x S1 (flat, non-orientable control), 3-sphere S3, Poincare dodecahedral space
S3/I* (binary icosahedral group acting on the left).

A1 [exact / published]: for each shape, whether a defect-free pole (oriented thread plus twist
plane, fixed handedness) exists, whether it can be uniform (parallel), and which pattern is forced.

A2 [numerical]: the pole as a frame field in the shape's own 3 directions, about 6,000 blocks per
shape. Cubic grids (18^3) for the flat shapes and ball; uniform point sets with 12 nearest
neighbours for S3 and Poincare, with the round sphere's own parallel transport. Start from random
local poles (many independent poles), relax by neighbour alignment with annealed noise. 20 runs
per shape.
* Measured: residual misalignment energy, compared with the best exact pattern on the same grid
  (uniform frame for flat shapes, Hopf / left-invariant frame for S3 and Poincare); coherence;
  defect edges (mismatch above 1); on S3 and Poincare, whether it lands on the left or the right
  Hopf pattern.
* Bar "one global pole, no defects": in at least 90% of runs, zero defect edges and energy within
  5% of the best exact pattern.
* Predictions written now: T3 and ball pass with a uniform pole; half-turn space cannot be uniform
  (holonomy) but can pass with a pole that turns along the twisted direction; K x S1 fails (a
  handed pole cannot survive an orientation-reversing loop); S3 lands on left or right Hopf about
  half each; Poincare lands only on the left Hopf pattern (right-invariant frames do not descend).

A3 [numerical]: births along the pole with many local poles, one per region of each shape
(125 regions: 5^3 grids for ball / T3 / half-turn, 125 well-spread points for S3 and Poincare,
6 nearest neighbours). Region poles live in D directions (internal transport trivial, an
assumption), are carried by the medium as in Phase 17, births follow the region's pole, and
neighbouring poles align at rate J = 0 (Phase 17's independent poles), 1e-3, 1e-2, 1e-1, 1.
D = 5, 9, 12; h = 0.003, 0.008, 0.02 (16 universes each, 48 per line); one-block and 2 to 6 block
starts; "large" = more than 30 blocks.
* Bar "keeps 3D": exactly 3 large directions in at least 90% of universes in every one-block line
  (D = 5, 9, 12) at that J. Bar "fixes wide starts": at least 90% in every wide-start line.
* Bar "shape helps": the shape passes at a J where the ball fails, or beats the ball by at least
  10 points on average over lines at the same J.
* Prediction: little shape effect. Exact reason: the pole's space of directions (frames of 3 in D
  dimensions) has no holes for D >= 5, so no shape can trap a twist in it; shape only changes how
  fast regions agree. Wide starts are expected to stay below 90% everywhere, because they already
  fail with one pole, where shape is invisible.

## Part B: no imposed shape

The gluing rule is the input, stated plainly. Three rules:
* B1 flat background, 1, 8 and 64 seeds, Eden growth (births at random free faces), fronts fuse
  where they meet. Up to 20,000 blocks, 20 runs each.
* B2 no background, one seed: new blocks attach to free faces, and two free faces that share an
  edge are zipped shut once that edge has k blocks around it. k = 3 (positive curvature), 4 (flat),
  5 (negative), and random per edge from {3, 4} and {3, 4, 5}. Up to 5,000 blocks, 20 runs each.
* B3 no background: grow a tree of blocks, then close every free face by pairing it with a nearby
  free face (random, nearer preferred), with orientation-preserving gluings only (a handed pole)
  and with any gluing. 50 to 400 blocks, 50 runs each.
* Measured: closed or not, Betti numbers (b0, b1, b2, b3), Euler characteristic, orientability,
  whether it is a true 3-manifold (vertex links are spheres), and the topology if identifiable.
* Bar "a shape emerges": a rule gives a closed 3-manifold in at least 90% of runs, and one topology
  in at least 90% of those, without the rule naming that topology.
* Predictions: B1 ends as a ball, never closed (a finite pile of cubes in flat space always has a
  surface); B2 with k = 3 closes into the 3-sphere at 8 blocks (the tesseract's surface), k = 4 and
  k = 5 never close; B3 gives closed shapes that are usually not manifolds, with many handles.

## Credits to give

Poincare (1904), Weber and Seifert (1933) dodecahedral space; Luminet et al. (2003) dodecahedral
universe proposal; Cornish, Spergel, Starkman (1998) and Cornish et al. (2004), Planck 2013/2015
topology papers (circles in the sky); Stiefel (1935) parallelisable 3-manifolds; Hopf (1931);
Adams (1962) vector fields on spheres; Gluck and Ziller (1986), Brito (2000) Hopf fields as
minimisers; Eden (1961); Coxeter (regular polytopes); Ambjorn, Jurkiewicz, Loll (dynamical
triangulations); Dunfield and Thurston (random 3-manifolds); Thurston and Perelman (geometrisation).
