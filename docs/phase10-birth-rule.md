# Phase 10: one birth rule for the open questions?

The question: Phase 9 left four gaps, and each one points at the same piece of the model, the
rule for how a new block is born (what it starts with, what it connects to, how often). Can one
birth rule (a) give "every new block is born empty" instead of assuming it, (b) settle space at
3 directions, (c) give today's dark energy without spoiling the early universe, and (d) predict
something that general relativity and causal set theory do not?

Labels: Lean-proven, exact, numerical, estimate, published, model choice.
Code: `analysis/birth/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/BirthRule.lean` (core Lean 4.15, no Mathlib, no sorry).

## Short answer

* **(a) Yes, mostly.** "Born empty" follows from energy conservation, which the model needs
  anyway (Phase 7's gravity only works with conserved energy). A birth that conserves energy
  cannot put new energy into the newborn block, so the same energy has more room and the
  universe falls behind its maximum entropy: an arrow. This held for all 43 energy-conserving
  birth rules tried, including 40 random ones; rules that create energy are erratic (7 of 40
  reversed the arrow). The Past Hypothesis becomes "energy is conserved when space grows",
  which physics already assumes.
* **(b) No.** Ali's poles as wound threads can stop directions from growing, but how many
  directions open depends on the growth rate and the number of starting directions (anything
  from 1 to 9), 3 is the usual answer in only 2 of 24 settings, and a 4th direction opens in
  most universes if they run longer. Soft blocking (poles only slow growth) lets every
  direction open. 3D is still put in by hand.
* **(c) The Phase 9b lead breaks.** Published CMB work (Barrow 2007, Zuntz 2008) shows a dark
  energy that jitters independently from patch to patch would have marked the CMB 1,000 to
  100,000 times more than allowed. The branch that survives is published (Josset, Perez and
  Sudarsky 2017): births that leak a tiny amount of energy build up a constant dark energy that
  is negligible early by construction. It fits, but its size is fitted, not predicted.
* **(d) A testable difference, with a price.** If the early universe grew by births (blocks
  born at a steady rate per block, which is exponential growth: inflation without an inflaton),
  the randomness of births makes the early ripples. That gives a fixed link between two
  numbers we can measure: the tilt of the gravitational-wave background is n_t = (2/p)(n_s - 1)
  = -0.023 (p = 3) or -0.018 (p = 4), about 10 to 20 times steeper than standard inflation's
  n_t = -r/8 for any r we could detect. The price: matching the measured ripple size and the
  tensor limit needs blocks larger than about 800 to 3,000 Planck lengths, while the everpresent
  dark energy wanted 10 to 30. One block size cannot do both jobs.

In one line: conservation explains the orderly start, birth noise gives a specific and
falsifiable early-universe signature, but 3D and dark energy still do not come out of the same
rule.

## (a) Born empty from energy conservation (`01_conserved_birth.py`)

Model: a conserved gas of particles on a growing 2D grid, mixed by a reversible, one-to-one
diffusion rule (Toffoli-Margolus "TM gas", 1987; a stand-in for Phase 6's content rule).
Rows and columns are born everywhere inside at a Hubble-like rate. Entropy is coarse-grained
by 8x8 patches; "missing entropy" is the gap to the shuffled equilibrium, per block.

| Birth rule | Missing entropy per block (1e-3) | Arrow: production (1e-6 per block per step) | Energy added | Label |
|---|---|---|---|---|
| Blank (newborn empty) | 0.94 +- 0.10 | 9.6 +- 3.9 | 0 | numerical |
| Split (newborn takes half of one neighbour's) | 0.77 +- 0.14 | 9.4 +- 3.3 | 0 | numerical |
| Share (newborn takes from both sides) | 0.55 +- 0.07 | 9.4 +- 2.3 | 0 | numerical |
| 40 random conserving local rules | median 0.79 (range -0.29 to 2.55); none reversed beyond noise | | 0 | numerical |
| Copy of a neighbour | 2.05 +- 0.24 | 62 +- 4 | +6.4 | numerical |
| Random content at mean density | -0.03 +- 0.16 | 0.1 +- 4.5 (no arrow) | +6.2 | numerical |
| Fixed pattern | -0.60 +- 0.14 | -33 +- 4 (reversed) | +10.8 | numerical |
| 40 random energy-creating rules | median 0.41 (range -1.94 to 3.87); 7 of 40 reversed, 16 of 40 under a quarter of blank | | > 0 | numerical |

| Fact | Label |
|---|---|
| If total energy is conserved and only the newborn block changes, the newborn has zero energy | Lean (`conserving_birth_empty`, `vacuum_birth_empty`) |
| Copying a block with energy raises the total | Lean (`copy_creates_energy`) |
| For a fixed total over two patches, even spread has the most arrangements (4ab <= (a+b)^2), so an uneven newborn leaves the universe below its maximum | Lean (`even_split_most_states`) |
| Quantum version: a birth that adds a block one-to-one is "attach a fixed state, then a unitary"; the only fixed state every observer agrees on is the vacuum, and an energy-conserving birth with positive energy keeps the vacuum empty | exact (standard: no-cloning, Poincare-invariant vacuum is unique) |

Red team on (a):

* Phase 9c said copy births kill the arrow; here they strengthen it, and a fixed pattern
  reverses it. Which wins depends on how entropy is coarse-grained (9c used value histograms,
  here particle counts). So "copy kills the arrow" is not robust. What is robust: every
  conserving rule kept a forward arrow, and energy-creating rules are unpredictable. [numerical]
* The effect is small (a 1e-3 gap per block) and this toy has no gravity. In the real universe
  the big entropy reservoir is gravitational (Penrose); this test covers the matter side only.
  [estimate]
* In an expanding universe matter energy is conserved per comoving volume only for dust;
  radiation loses energy to expansion (pdV). That still adds nothing to newborn blocks, so the
  argument holds. [exact, standard]

## (b) Do wound poles pick 3 directions? (`02_pole_competition.py`)

Brandenberger-Vafa type: every direction starts 3 blocks wide; pairs of opposite poles are wound
around each direction and random-walk in the others; opposite poles cancel when they meet; a
direction gets births only while nothing is wound around it ("block"), or births are only slowed
by the poles ("slow"). D = 6 or 9 starting directions, W = 2 or 6 pole pairs per direction,
growth rates h = 0.0005 to 0.008. 12 universes per setting.

| Setting | Number of large directions | Label |
|---|---|---|
| D = 6, block, slow growth (h = 0.0005) | mostly 5 or 6 | numerical |
| D = 6, block, h = 0.002 | 3 to 5 (3 in 42%) | numerical |
| D = 6, block, fast growth (h = 0.008) | 2 or 3 | numerical |
| D = 9, block, any h | 1 to 4, mostly 1 or 2 | numerical |
| Any D, slow (soft) blocking | every direction opens | numerical |
| The 2 settings where 3 is usual, run 4x longer and 10x larger | a 4th direction opens in 2 of 8 and 6 of 8 universes | numerical |

So the count of large directions is set by a race between growth and pole cancellation, and
it drifts as the universe runs. Nothing singles out 3. This matches the published view that
the Brandenberger-Vafa mechanism is fragile. Poles in up to 3 open directions are sure to meet
(Lean `walkers_meet_iff`, Phase 9a), but the race decides how many open first. [numerical;
mechanism published, Brandenberger and Vafa 1989]

## (c) Dark energy (`03_dark_energy.py`)

| Branch | Result | Label |
|---|---|---|
| Everpresent Lambda (Phase 9b lead: Lambda ~ 1/sqrt(4-volume), right size for blocks of 10-30 Planck lengths) | If it fluctuates independently in causally separate patches, CMB isotropy needs its strength alpha < 1e-5 (Barrow 2007) to 1e-7 (Zuntz 2008); dark energy needs alpha ~ 1e-2. Short by 1e3 to 1e5. Das, Nasiri and Yazdi (2023) also find it fits supernovae for some runs but not the CMB | published |
| Same block size as the ripples in (d) (800-3,000 Planck lengths) | Sorkin's Lambda scales as 1/x^2: too small by about 1e3 to 1e4 | estimate |
| Births leak a tiny amount of energy (unimodular gravity turns the leaked total into Lambda; Josset, Perez and Sudarsky 2017; Perez and Sudarsky 2019) | Gives a constant Lambda that freezes once the universe cools; needs the leak to switch off near 23 MeV, 17 GeV or 2.3 TeV for a rate growing as the 2nd, 3rd or 4th power of energy. Negligible early (1e-42 of radiation or less), so no early problem. The size is fitted, so no prediction. Sign depends on whether births lose or gain energy | estimate; published mechanism; sign is a model choice |
| Leak vs part (a) | A leak of order 1e-30 of the total at that time is far too small to disturb the arrow | estimate |
| Sideways kicks (swerves) feeding Lambda | Needs about 13 GeV per proton taken from matter: would have heated gas visibly. Ruled out | estimate |

## (d) Births as the source of the early ripples (`04_birth_ripples.py`)

Picture: early on every block spawns at a steady rate, so the number of blocks grows
exponentially (inflation driven by births). Births are random, and Lorentz invariance forces
them to be Poisson (Bombelli, Henson and Sorkin 2009). A region that by chance got more births
expanded slightly more, which is a curvature ripple. Each Hubble patch gets about 3 N_H births
per e-fold (N_H = blocks per Hubble volume), so each e-fold adds ripples of variance
1/(3 N_H), proportional to (H l)^3.

| Result | Value | Label |
|---|---|---|
| Ripple spectrum with a steady birth rate | scale-invariant (128^3 octree toy: slope -0.05 over k = 3-22; exact sum: 0.0000) | numerical |
| Tilt when the expansion rate H falls slowly (eps per e-fold) | n_s - 1 = -p eps, matched to 4 digits by the exact octree sum for p = 3, 4 | exact (model) + numerical |
| Gravitational waves | the usual ones, P_t proportional to H^2, so n_t = -2 eps | exact (standard) |
| Link between the two tilts | n_t = (2/p)(n_s - 1): -0.023 (p = 3, births in space) or -0.018 (p = 4, births in spacetime) | Lean (`tilt_relation`, `birth_tilt_value`) + exact |
| Standard inflation for comparison | n_t = -r/8, i.e. -0.0013 at r = 0.01. Reading the birth value through the standard relation would need r = 0.19, ruled out | Lean (`standard_relation_differs`) |
| Tensor-to-scalar ratio | r = A / x^2 with x the block size in Planck lengths and A = 2e4 to 3e5 (the order-one factor in what counts as a Hubble patch is a model choice) | estimate |
| CMB limit r < 0.036 | blocks larger than about 800 to 3,000 Planck lengths | estimate |
| Blocks of 10-30 Planck lengths (the size everpresent Lambda wanted) | r = 24 to 3,000: ruled out | estimate |
| Non-Gaussianity | equilateral f_NL about +0.1 to +0.8 in the toy, the same for every birth rate (it does not shrink with more blocks). Far below what any survey can see (Planck: -26 +- 47) | numerical |

How to test it:

* **LiteBIRD (launch planned 2030s, sigma_r about 1e-3).** If births make the ripples, a
  detection measures the block size: x = sqrt(A / r). No detection (r < 0.002) pushes blocks
  above about 3,000 to 13,000 Planck lengths. [estimate]
* **The tensor tilt.** Between CMB scales and the 0.1 Hz band of a future space detector
  (BBO, DECIGO; about 35 e-folds of scale) the wave background drops by a factor 0.44 (p = 3) or
  0.54 (p = 4) here, against 0.96 in standard inflation at r = 0.01. A combined CMB plus
  space-detector measurement at the factor-2 level separates them. Hard, but specific. [estimate]

Red team on (d):

* That Poisson count noise is a real curvature ripple is a model choice. It is natural when
  block count tracks volume (as in causal sets), but not derived here. [model choice]
* What makes H fall (eps about 0.01) and how inflation ends are not part of the rule yet.
  [open]
* "Planckian discreteness seeds the ripples" is already published in another form (Amadei and
  Perez, arXiv:2104.08881, from energy diffusion in unimodular gravity). A short literature
  search did not find the tensor-tilt relation n_t = (2/p)(n_s - 1) or the r-to-block-size link
  for Poisson birth noise; that is not proof they are new. [published / literature check]
* One block size cannot fix both the ripples and everpresent Lambda (factor 30 to 300 in size).
  Either blocks are big and dark energy comes from somewhere else (the leak branch), or births
  do not make the ripples. [estimate]

## What this means for the theory

* The orderly start is now tied to a law physics already has (energy conservation) plus
  locality, not to a special first moment. That is the strongest result of this phase.
* The model now has one clear, falsifiable signature if the early universe grew by births: a
  gravitational-wave background with a steep tilt, about -0.02, at any detectable r, and an r
  that measures the block size.
* 3D and dark energy are still open. The pole race does not pick 3, and the dark energy branch
  that survives needs a fitted parameter.

## Next step suggested

Make block size and birth rate one choice and see what follows: if blocks are a few thousand
Planck lengths (so that birth noise makes the ripples), work out what that does to Phase 7
gravity at short distances and to the dark energy leak, and whether the swerve and clock-jitter
effects from Phase 9b become large enough to see.

## References

* Bombelli, Henson, Sorkin, Mod. Phys. Lett. A 24, 2579 (2009): discreteness without symmetry breaking (Poisson).
* Ahmed, Dodelson, Greene, Sorkin, Phys. Rev. D 69, 103523 (2004): everpresent Lambda.
* Barrow, Phys. Rev. D 75, 067301 (2007), gr-qc/0612128: CMB constraint on everpresent Lambda.
* Zuntz, arXiv:0711.2904 (2008): the CMB in a causal set universe.
* Das, Nasiri, Yazdi, arXiv:2307.13743 (2023): cosmological tests of everpresent Lambda.
* Josset, Perez, Sudarsky, Phys. Rev. Lett. 118, 021102 (2017): dark energy from violation of energy conservation.
* Perez, Sudarsky, Phys. Rev. Lett. 122, 221302 (2019): dark energy from quantum gravity discreteness.
* Amadei, Perez, arXiv:2104.08881: Planckian discreteness as seeds for cosmic structure.
* Brandenberger, Vafa, Nucl. Phys. B 316, 391 (1989): superstrings in the early universe.
* Toffoli, Margolus, Cellular Automata Machines (MIT Press, 1987): TM gas.
* Planck 2018 results X (inflation) and IX (non-Gaussianity); BICEP/Keck 2021, r < 0.036.
