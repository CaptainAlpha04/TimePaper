# Third referee review (Dec 21, 2026): Phase 18, the global shape of space

Reviewed: main at d9f5c0c (pull request 21, Phase 18, merged on Ali's "Merge and review").
Write-up under review: `docs/phase18-global-shape.md`. Code for this review: `analysis/referee3/`
(each script runs alone; output saved next to it).
Labels: exact, numerical, estimate, published, assumption, by construction (true because of how
the code or rule was written).

## The big picture

Phase 18's negative results hold: no closed shape makes births-along-the-pole reach 90% in every
line, and no shape fixes wide starts. The exact table of which shapes can hold one screw pole is
correct and mostly textbook.

Four of its claims are overstated or partly built in, and one pass/fail call does not survive more
runs (the ball, half-turn space and Poincare space find one pole equally often, 88 to 90% over 40
runs; test 1):

1. **"Closed shapes help by 9 to 16 points."** Mostly a neighbour-count effect. The open ball's
   regions have 4.8 neighbours, the closed ones 6.0 to 6.8. Give the ball random extra links up to
   6.0 and it matches the torus; thin the torus to 4.8 and it falls most of the way to the ball
   (test 2). Closure itself adds little or nothing that is measurable here.
2. **"A closed curved space twists the pole by itself and can pick its handedness."** The twist is
   real but has size (block length / radius of space): at most 1e-57 radians per block for any
   3-sphere at least as large as the visible universe (exact, test 3). And the Poincare space's
   handedness comes from which of its two mirror-image versions we choose (I* acting on the left
   or the right; exact, test 3). So the shape neither supplies a twist of useful size nor picks a
   handedness; both are inputs. This lead does not bear on the chiral-small-directions problem in
   any quantitative way.
3. **"If space closes on its own it is the 3-sphere."** The "3 blocks around every edge" rule also
   allows real projective space RP3 (4 cubes, the tesseract surface glued to its antipode), which
   passes the same manifold checks (exact, test 5). The zipper always gives S3 because it only
   extends outward and never identifies far blocks. That is a property of the algorithm, by
   construction, not of the curvature rule.
4. **"Flat and negative curvature never close."** For flat, the numbers do not support this: the
   flat zipper left flat geometry in 20 of 20 runs before it stopped (vertices with up to 21 block
   corners where flat space allows 8; test 4). And it is not exact either: a zipper that made a
   different choice where sheets meet could close into a torus. The honest statement is
   "unresolved for flat; the implementation cannot follow it".

The deepest gap: Phase 18 uses two different poles. In A2 the pole lives in the shape's own 3
directions and feels its curvature; in A3 the pole lives in all D directions with no curvature at
all (transport between regions is set to nothing, an assumption). No model yet has a pole that
both picks the 3 big directions and lives on a closed shape. Until it does, "shape X helps or
hurts 3D" cannot be tested, only "graph X merges poles faster".

## 1. Part A1: which shapes hold one pole

Holds (exact, published). Minor points:
* "A screw made by the shape" on the half-turn space: the forced turn is pi times (block / side)
  per block, so it fades as space grows. Same scaling as the Hopf twist (test 3).
* "S3 is the smallest sphere that holds a screw pole" (Adams 1962) is correct but the family is
  chosen after the fact: tori hold one in every dimension, and S7, S11 and S15 hold one too. It is
  a weak hint, as the write-up says; it should not be cited as a reason for 3.

## 2. Part A2: does local alignment find the one pole

* Statistics (test 1, 20 fresh seeds per shape, pooled with Phase 18's 20): ball 35 of 40 (88%),
  half-turn 35 of 40 (88%), Poincare 36 of 40 (90%), torus 39 of 40 (98%). The 95% intervals all
  span the 90% bar. So "ball fails, half-turn and Poincare pass" is not a real difference: the
  ball, half-turn space and Poincare space find one pole equally often. Only the 3-sphere (0%) and
  the non-orientable shape (0%) clearly fail, and the torus is clearly the easiest.
* The energy bar is loose: on uneven point grids the relaxed field sits about 10% below the exact
  Hopf pattern, so "within 5% of the best exact pattern" is passed easily; the defect count does
  the real work (correctly reported).
* The 3-sphere fix (a held seed of one twist sense) is an outside input, like the Poincare space's
  left/right choice. It shows why the 3-sphere fails; it does not make the 3-sphere work on its own.

## 3. Part A3: births along the pole on each shape

Test 2 (numerical, same universes as Phase 18, one-block start, D = 5 / 9 / 12):

| Graph | Neighbours | J = 0.01 | J = 0.1 |
|---|---|---|---|
| Ball (Phase 18) | 4.8 | 2 / 8 / 8% | 67 / 65 / 67% |
| Torus thinned at random | 4.8 | 10 / 19 / 19% | 81 / 79 / 75% |
| Ball with random extra links | 6.0 | 17 / 27 / 25% | 83 / 83 / 83% |
| Torus (Phase 18) | 6.0 | 15 / 29 / 29% | 81 / 92 / 85% |

The ball with 6.0 neighbours is within a few points of the torus. Most of the "shape helps" gain
is neighbour count (and shorter paths), not closure. The pre-registered "shape helps" bar was met,
but it measured the wrong thing.

Other points:
* The 3-sphere and Poincare rows in A3 differ only in graph layout; the pole there never feels
  curvature. They should not be read as tests of those shapes.
* All regions share one set of direction lengths (homogeneous growth, an assumption). That hides
  the real failure mode with many poles: different regions growing different directions.
* "Weak alignment is worse than none" (J = 0.001) is reported correctly; it is a quirk of the
  averaging rule and has no physical reading yet.

## 4. Part B: no shape put in

* B1 (flat background): holds, exact. A finite pile of cubes always has a surface.
* B2: see points 3 and 4 above. The k = 3 result (8 cubes, trivial fundamental group) is correct;
  "always S3" is by construction of the zipper. The flat and mixed results are implementation
  failures, not topology results. The write-up flagged this limit but still used the flat case in
  its headline.
* B3 (random nearby gluing): holds, but it is a straw man. Random face gluings are known to give
  non-manifolds almost always; the "nearby" weight changed nothing because almost all corners merge
  into one point. It shows only that unconstrained gluing fails.

## 5. Pre-registration

The three changes (B1 to 50,000 blocks, B2 cap 2,000, B3 no self-gluing) were made after a test
run, not after the main runs, and none changes a verdict. Acceptable, and they are disclosed.

## Claim-by-claim

| Claim in Phase 18 | Verdict |
|---|---|
| Closed orientable shapes all hold one defect-free screw pole | holds (exact, Stiefel) |
| Torus uniform, half-turn forced twist, S3 Hopf with 2 senses, Poincare 1 sense, non-orientable none | holds (exact) |
| S3 smallest sphere for a screw pole | holds (published), weak as a hint |
| Local alignment: torus 100%, half-turn 90%, Poincare 90%, ball 85%, S3 0% | ball, half-turn and Poincare are the same within error (35 to 36 of 40); torus 39 of 40; S3 0% (test 1) |
| S3 fails because two twist senses tie; a seed fixes it | holds (numerical); the seed is an input |
| Closed shapes help births-along-the-pole by 9 to 16 points | overstated: mostly neighbour count (test 2) |
| No shape clears 90% everywhere; wide starts fail on all | holds |
| Closed curved space twists the pole and picks its handedness | overstated: twist 1e-57 per block; handedness is a choice (test 3) |
| Space closes on its own only under curvature 3, and always as S3 | partly by construction: RP3 also obeys the rule (test 5) |
| Flat and negative curvature never close | flat unresolved (test 4); negative holds numerically to 2,000 blocks |
| Random nearby gluing never gives a manifold | holds; a straw man |
| The global shape is an input | holds, and more strongly than stated |

## Must fix before building on Phase 18

1. Replace the "closed shapes help" line with the neighbour-matched result.
2. Withdraw "a closed curved space twists the pole and picks its handedness" as a lead for chiral
   small directions; keep it only as an exact fact about large-scale pole fields.
3. Replace "always the 3-sphere" with "the zipper, which only grows outward, gives S3; RP3 obeys
   the same rule". Mark the flat case unresolved.
4. If shape is to matter for 3D at all, build one model where the pole that picks the big
   directions also lives on the closed shape and feels its transport.

## What Phase 18 means for the theory, after this review

The global shape of space is a free input in this model, and none of the proposed shapes changes
whether 3 big directions appear. Phase 17's open problems (one coherent pole, a one-block start,
3 coming from the pole's shape) stand exactly as before. Nothing in Phase 18 should be counted as
progress on why there are 3 directions or where the small directions get their handedness.

## Credits

Stiefel (1935); Hopf (1931); Adams (1962); Coxeter (Regular Polytopes) for the {4,3,3} tiling and
its antipodal quotient; Dunfield and Thurston for random 3-manifolds; Phase 18's own write-up for
flagging the zipper limit.
