# Phase 9b: does the grid model predict anything measurable?

Question: for each version of the growing-grid model (regular grid or random blocks; Planck-size
or larger blocks; the tensor per block; growth as expansion), find every effect that differs from
standard physics, compute its size, and compare it with the best published bounds.

Labels: Lean-proven, exact, numerical, estimate, published, model choice.
Code: `analysis/prediction/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/Prediction.lean` (core Lean 4.15, no Mathlib, no sorry).

## Short answer

* **One effect has a measurable size: a wandering dark energy.** If the number of blocks is what
  sets the cosmological constant (as in unimodular gravity, where 4-volume and Lambda are paired),
  random counting gives Lambda ~ 1/sqrt(number of blocks), which is today's dark energy in size
  when blocks are about 10 to 30 Planck lengths. That links the block size to a measured number.
  But in the plain version no sampled universe lands on today's value, most universes with a large
  dark energy today had negative dark energy a few billion years ago, and the CMB era is a problem.
  It is shared with causal sets (Sorkin's "everpresent Lambda"), not unique to Ali's model.
* **Everything else is ruled out or far too small.** A regular grid either leaks into low-energy
  physics (ruled out by 15 orders) or, if protected, shifts light speed by an unmeasurable amount.
  Swerves of moving particles are ruled out unless particles only "check in" once per Compton time,
  and then they are invisible. A tensor per block must be exactly gauge symmetric (a constraint,
  not a prediction). The required non-local rule and the short-distance dimension are free choices.
* **The one effect specific to "time = block count" is clock jitter, and it is invisible.** Two
  clocks count different chains of blocks, so their counts drift apart. If every block ticked on its
  own this is ruled out by matter waves and LIGO; Ali's light-speed rule forbids that. On random
  blocks in 3+1 the drift grows so slowly that every experiment misses it by about six orders.

## The scoreboard

| Effect | Version | Size | Best bound | Status | Unique? | Label | Script |
|---|---|---|---|---|---|---|---|
| Energy-dependent light speed | regular grid, Planck blocks | delay 3e-15 s for a 13 TeV photon from GRB 221009A | LHAASO: quadratic scale > 6e-8 E_Pl | out of reach (15 orders) | shared with lattice models | exact + published | 01 |
| Energy-dependent light speed | regular grid, largest allowed blocks | blocks < 1.9e-27 m (1.2e8 Planck lengths) | LHAASO | bound, not detection | shared | exact + published | 01 |
| Direction-dependent light speed (cubic l=4 sky pattern, max/min 9) | regular grid | same as above | SME tables (Kostelecky-Mewes 2009) | out of reach | unique to a regular grid | exact | 01 |
| Loop leak into low-energy physics | regular grid, no protection | alpha/pi ~ 2e-3 | lab isotropy 1e-18 (Nagel et al. 2015) | ruled out (tuning 2e15) | shared (Collins et al. 2004) | estimate + published | 01 |
| Same, with supersymmetry protection | regular grid | (M_SUSY/M_Pl)^2 ~ 3e-32 | 1e-18 | allowed, invisible | shared | estimate | 01 |
| Swerves (random kicks to moving particles) | random blocks, block-by-block steps | k ~ 3e-2 GeV^3 for a neutrino | k < 1e-61 GeV^3 (Kaloper-Mattingly 2006) | ruled out (59 orders) | shared with causal sets | numerical + estimate | 03 |
| Swerves | random blocks, check-in once per Compton time | k ~ 5e-110 GeV^3 | same | allowed, invisible (48 orders) | shared | estimate | 03 |
| Extra gravity modes, graviton mass | tensor per block without gauge symmetry | mass ~ block scale | m_g < 1.3e-23 eV (GWTC-3); Cassini | ruled out (43 to 51 orders) | shared | Lean + exact + published | 06 |
| Non-local update rule | random blocks | scale l_k free | l_k < 1e-19 m (LHC), < 2e-15 m (optomechanics) | testable only if l_k is chosen large | shared | numerical + published | 07 |
| Dimension at short distances | random blocks | runs to 2 or rises above 4 depending on operator | none clean | ambiguous | shared | published | 07 |
| Clock jitter, every block ticks on its own | variant | 7e6 rad phase in a 172 kDa cluster interferometer | fringes seen (Pedalino et al. 2026) | ruled out | specific to time = count | Lean + estimate | 02, 05 |
| Clock jitter, random blocks in 3+1 | Ali's rule | 4e-7 rad in the same experiment | same | invisible (about 6 orders) | specific to time = count | numerical + estimate | 02, 05 |
| Wandering dark energy | growing blocks, block count sets Lambda | Lambda ~ H^2 for blocks of 10 to 30 Planck lengths | DESI DR2, Planck CMB | right size; typical history disfavoured | shared with causal sets | numerical + estimate | 04, 04b |

## Details

### 1. Regular grid: light speed depends on energy and direction (01)

* On a cubic grid the wave rule gives sin^2(w dt/2) = s^2 x sum_i sin^2(k_i a/2) (exact). Because the
  grid is mirror symmetric, odd powers of momentum cancel (Lean `odd_moment_vanishes`,
  `no_linear_term`), so light slows by a fraction C (ka)^2, never (ka)^1. C depends on direction:
  0.031 along an axis, 0.0035 along a body diagonal at s = 1/2, with a "magic" direction where it
  vanishes at s = 1/sqrt(3) (exact). The pattern is C(n) = 0.0146 + 0.0417 (sum n_i^4 - 3/5), a
  cubic l = 4 pattern on the sky that only a regular grid makes (exact).
* Planck-size blocks: the 13 TeV photons of GRB 221009A arrive 3e-15 s late; GRB 090510 at 31 GeV,
  1e-19 s. Fermi and LHAASO resolve seconds to milliseconds (published). Out of reach.
* LHAASO's bound on a quadratic effect (E_QG,2 > 6e-8 E_Pl, published) caps the grid spacing at
  1.9e-27 m, matching Phase 6 (exact + published).
* Red team: quantum loops carry the grid's direction preference into everyday particles at size
  alpha/pi ~ 2e-3 (Collins, Perez, Sudarsky, Urrutia, Vucetich 2004). Lab isotropy tests reach
  1e-18 (Nagel et al. 2015). So a plain regular grid is ruled out unless something like
  supersymmetry suppresses the leak (Groot Nibbelink and Pospelov 2005), which leaves an effect
  of order 3e-32: allowed and invisible. With Phase 6's finding that a regular grid breaks
  Lorentz symmetry, this closes the regular grid for good.

### 2. Random blocks: clock jitter (02, 05)

This is the one effect that comes from Ali's reading of time as "how many blocks you have counted".

* A clock's proper time is the longest chain of blocks it passes through (Brightwell and Gregory
  1991, published). Different clocks count different chains, so counts fluctuate. The spread grows
  as (mean count)^chi.
* Measured (numerical): 1+1, chi = 0.29 +/- 0.04 at the sizes reached (exact value 1/3, Baik, Deift,
  Johansson 1999: our control). 2+1: chi = 0.20 +/- 0.08. 3+1: chi = 0.10 +/- 0.12. In 3+1 the spread
  sits at the integer floor (about 0.85 blocks) up to 128,000 blocks, so our number is only an upper
  bound (0.33 at 2 sigma). Directed-polymer results put it near 0.18 (published).
* If every block ticked independently, chi = 1/2 exactly (Lean `walks_mean_square`). Ali's
  light-speed rule (neighbours differ by at most one) forbids that variant.
* Two interferometer arms: forcing two chains through points separated by a few percent of the
  region already makes their counts nearly independent (ratio 0.44 at 3%, 1.0 at 35%, numerical,
  in 1+1 and 3+1). Chain width in 4D grows as tau^0.56 (Ibrahim and Bombelli 2026, published),
  about 1e-11 m for a 12 ms flight, much smaller than the arm separation, so real arms are independent.
* Sizes (estimate, amplitude 1):
  * Optical clocks (1e-18 at 1e4 s): every version misses by 6 to 21 orders.
  * 172 kDa sodium-cluster interferometer (Pedalino et al., Nature 649, 2026; L = 0.983 m,
    160 m/s): independent ticks give a 7.9e6 rad random phase (fringes gone, ruled out); chi = 1/3
    gives 1 rad (contrast x 0.62, at the edge); chi = 0.18 gives 4e-7 rad (invisible).
    Clusters exclude chi > 0.335 for amplitude 1.
  * LIGO: independent ticks give 6e-15 m arm noise (ruled out, as Amelino-Camelia 1999 found for
    foam models); every other version is below 1e-21 m.
* Red team: (a) real clocks are fields spread over many chains; averaging can only reduce the
  noise, so these are upper estimates. (b) The amplitude A is unknown at O(1). (c) The cluster
  experiment already fits its visibility with a 0.78 scale factor, so a contrast loss of 0.8 could
  hide in it; the chi = 1/3 case is "at the edge", not "ruled out". (d) Our 3+1 exponent is not
  resolved; a larger simulation (1e7 blocks, beyond 4 CPUs in reasonable time) would settle it.

### 3. Random blocks: swerves (03)

* A particle that steps from block to block picks up random velocity kicks. 1+1 simulation: the
  diffusion falls as (hop time)^-5.04, expected -5 (numerical). In 3+1 the same counting gives
  D ~ (l/tau)^(8/3)/tau (estimate).
* Neutrino bound k < 1e-61 GeV^3 (Kaloper and Mattingly 2006): stepping every Planck time is ruled
  out by 59 orders; hops must be at least 9e-28 s apart. Checking in once per Compton time
  (1.3e-14 s for a 0.05 eV neutrino) passes by 48 orders and is invisible.
* Same conclusion as causal set phenomenology (Philpott, Dowker, Sorkin 2009). The check-in scale
  is a model choice forced by data.

### 4. Tensor per block (06)

* A symmetric tensor in 4D has 10 components. With gauge symmetry, 2 propagate (GR). Without it,
  5 propagate, 3 extra (Lean `extra_modes`, `four_dims`), and generic rules add a ghost.
* A mass at the block scale is excluded by 43 to 51 orders (GWTC-3 bound 1.27e-23 eV), and the
  extra scalar cuts light bending to 3/4 of GR (van Dam, Veltman, Zakharov 1970), excluded by Cassini.
* On random blocks the symmetry comes free (rules written in terms of order alone cannot see
  labels). So: a constraint that random blocks satisfy automatically, not a prediction.

### 5. Non-locality and short-distance dimension (07)

* On random blocks each block has an ever-growing set of "nearest" neighbours near its light cone
  (layer sizes keep growing with depth, numerical), so the update must be non-local (Sorkin's
  d'Alembertian). Its scale l_k is bounded at 1e-19 m (LHC) and 2e-15 m (optomechanics), quoted by
  Belenchia et al. 2016. Testable only if l_k is chosen large; nothing in the model fixes it.
* Spectral dimension: runs to 2 with the non-local operator (Belenchia et al. 2016), rises above 4
  with plain random walks (Eichhorn and Mizera 2014). Ambiguous.

### 6. Growing blocks: wandering dark energy (04, 04b)

* Bridge (published): in unimodular gravity the cosmological constant is paired with total
  4-volume (Henneaux and Teitelboim 1989; Unruh 1989), the way energy is paired with time. Ali's
  "time = count of blocks" is exactly a 4-volume clock. If the count is random with spread sqrt(N),
  the paired Lambda fluctuates as 1/sqrt(N) (Sorkin; Ahmed, Dodelson, Greene, Sorkin 2004).
* Size (estimate): Lambda ~ 8 pi (l_P/l)^2 / (l^2 sqrt(V)) gives the observed value for blocks of
  10 to 30 Planck lengths, O(1) factors uncertain. Blocks of 1e-27 m would give 1e-16 times too little.
  This is the only place where the data point to a block size.
* Simulation (numerical; Friedmann evolution with Lambda = S/V, S a random walk in 4-volume; 300
  universes per amplitude, seed fixed):
  * Small amplitude: dark energy too small. Large amplitude: universes recollapse (a negative swing
    larger than the matter density stops expansion). Best odds of Omega_Lambda > 0.3 today: 10% at
    alpha = 0.15, where 15% have recollapsed.
  * Universes landing in 0.6 to 0.8 today: 0 of 1800.
  * Of the universes with a large dark energy today, 84% (51 of 61) had negative dark energy at
    z ~ 1 to 2 (median minimum Omega_Lambda -0.1 to -0.3). The usual (w0, wa) fit rarely applies.
  * At recombination the median |Omega_Lambda| is 0.04 to 0.5, while the CMB allows about 1%.
* Published checks agree: Zwane, Afshordi, Sorkin (2018) and Das, Nasiri, Yazdi (2023) find the
  model can fit supernovae in some runs but fits the CMB much worse than a constant.
* What it does predict, if kept: dark energy is not constant and changes by order one over a Hubble
  time, randomly, not as a smooth field. DESI DR2 does see evolving dark energy at 2.8 to 4.2 sigma
  (arXiv:2503.14738), which is suggestive but not the same shape. Future surveys (DESI final,
  Euclid, Rubin) measuring w(z) in bins can test random wander directly.
* Red team: (a) the step "count noise sets Lambda" is a model choice borrowed from unimodular
  gravity and causal sets; the grid does not derive it. (b) Our normalization of the noise is one
  choice of several in the literature. (c) A version quieter before recombination would be needed
  and is not derived.

## Red-team notes (overall)

* Every bound quoted is from a published paper; sizes are estimates with O(1) amplitudes unless
  labelled numerical.
* The regular grid is now excluded twice (Phase 6 Lorentz test, loop leak here). Everything below
  assumes random blocks.
* "Unique" claims: only clock jitter (time = count) and the l = 4 sky pattern (regular grid) are
  not already in the causal set literature. The first is invisible, the second belongs to a version
  already ruled out.
* Not studied: black-hole shadows or horizon entropy from the block rule (Phase 7 left horizon
  entropy open); local clock-rate quantization (rates come in whole ticks per block; at Planck size
  this is 1e-43 s resolution, out of reach).

## What this means for the theory

The grid model, in the version that survives earlier phases (random blocks, full tensor with gauge
symmetry), is observationally almost identical to general relativity plus causal sets. That is good
news for consistency and bad news for testability: nothing it says differs from standard physics
by a measurable amount, except one thing. If the count of blocks is what fixes the cosmological
constant, the model predicts a dark energy of the right size and says it should wander. That idea
is not Ali's alone (it is Sorkin's), it is under pressure from the CMB, and in its plain form it
usually gives a recent history the data do not show. The honest summary: the model is consistent
but makes no unique prediction yet. The most promising route to one is to derive, from the grid
rule itself, how the block count couples to Lambda and why the noise is quiet early on. That would
turn a borrowed idea into the model's own prediction.

## References

* Ahmed, Dodelson, Greene, Sorkin, PRD 69, 103523 (2004)
* Amelino-Camelia, Nature 398, 216 (1999)
* Amelino-Camelia, Arzano, Gubitosi, Magueijo, PRD 87, 123532 (2013)
* Baik, Deift, Johansson, J. AMS 12, 1119 (1999)
* Belenchia, Benincasa, Liberati, Marin, Marino, Ortolan, PRL 116, 161303 (2016)
* Belenchia, Benincasa, Marciano, Modesto, PRD 93, 044017 (2016)
* Bertotti, Iess, Tortora, Nature 425, 374 (2003)
* Boulware, Deser, PRD 6, 3368 (1972)
* Brightwell, Gregory, PRL 66, 260 (1991)
* Collins, Perez, Sudarsky, Urrutia, Vucetich, PRL 93, 191301 (2004)
* Das, Nasiri, Yazdi, arXiv:2307.13743 (2023)
* DESI Collaboration, DR2 BAO, arXiv:2503.14738 (2025)
* Dowker, Henson, Sorkin, Mod. Phys. Lett. A 19, 1829 (2004)
* Eichhorn, Mizera, CQG 31, 125007 (2014)
* Groot Nibbelink, Pospelov, PRL 94, 081601 (2005)
* Henneaux, Teitelboim, Phys. Lett. B 222, 195 (1989)
* Ibrahim, Bombelli, arXiv:2611.09056 (2026)
* Kaloper, Mattingly, PRD 74, 106001 (2006)
* Kostelecky, Mewes, PRD 80, 015020 (2009)
* LHAASO Collaboration, PRL 133, 071501 (2024)
* Lodha et al. (DESI), arXiv:2503.14743 (2025)
* LVK Collaboration, GWTC-3 tests of GR, arXiv:2112.06861 (2021); GW170814, PRL 119, 141101 (2017)
* Nagel et al., Nat. Commun. 6, 8174 (2015)
* Pedalino et al., Nature 649 (2026), arXiv:2507.21211
* Philpott, Dowker, Sorkin, PRD 79, 124047 (2009)
* Unruh, PRD 40, 1048 (1989)
* van Dam, Veltman, NPB 22, 397 (1970); Zakharov, JETP Lett. 12, 312 (1970)
* Zwane, Afshordi, Sorkin, CQG 35, 194002 (2018)
