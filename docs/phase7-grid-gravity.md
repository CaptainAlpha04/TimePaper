# Phase 7: gravity in the growing grid

The rule under test (Dec 12, 2026): energy in a block slows its count, as seen
from outside, so the main effect of mass is time warping, which makes things fall.
Matter may also change block spacing a little, which would add light bending.
Entropy enters through how many states a block can hold, but energy, not entropy,
is the source. Method: instead of fixing the rule by hand, let the forks run
free (count only vs count plus spacing, energy vs entropy source, regular vs
random grid, how blocks average their neighbours) and see which form the
dynamics and the data pick.

Labels: Lean-proven, exact, numerical, estimate, published, model choice.
Code: `analysis/gravity/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/GravityGrid.lean` (core Lean 4.15, no Mathlib).

## 1. The rule, written precisely

| Piece | Rule | Label |
|---|---|---|
| Clock field | Each block has a count rate N (1 far away, below 1 near energy) | model choice |
| Spacing | Each block has a size A = N^(-p); p = 0 is count only | model choice (p free) |
| Relaxation | Sum over nearby blocks of w(d)[g(N_nbr) - g(N_here)] - leak = kappa x energy, with g(N) = N^q | model choice (w, leak, q free) |
| Metric | ds^2 = -N^2 dt^2 + A^2 dx^2; U = GM/(r c^2) | exact (definition) |
| Content | Matter moves by the Phase 6 reversible rule next = F(now) - previous, on the local clock | model choice |

## 2. What emerged when the rules ran free (`01`)

| Fork | Result | Label |
|---|---|---|
| 82 random short-range rules, no leak | Force exponent 2.009 (range 2.005 to 2.057): inverse square every time | numerical |
| Why | Summed flux telescopes (Gauss's law) | Lean (`gauss_telescope`) |
| Rules with a leak | Yukawa decay, range = sqrt(stiffness/leak) to 1.00 +/- 0.01 | numerical + exact |
| Leak allowed by data | Range > 1.6e16 m, leak < ~1e-102 per tick: effectively zero | estimate + published |
| Long-range tails 1/d^s, s < 5 | Exponent 7 - s (mean miss 0.16): wrong force law, broken | numerical + exact |
| Random grid (150k random blocks) | Same 1/r field to 1.7% (8.2% scatter) | numerical |
| Regular grid | Same far field; cubic direction dependence ~ (a/r)^2; Phase 6 Lorentz break stands | numerical |
| Dimension | 2D gives 1/r, 3D 1/r^2, 4D 1/r^3: three space dimensions are put in by hand, not derived | numerical + exact |
| How blocks average (q) | beta = 1 - q/2. Mercury picks q = 0 (average of log N), |q| < ~1.6e-4 | exact + published |

## 3. Falling and clocks (`02`)

| Test | Result | Label |
|---|---|---|
| Lumps of mass 1 to 8 in a slow-count gradient | Start acceleration -0.00099 to -0.00100 (exact -0.00100) | numerical |
| Bound lumps (5% and 69% binding energy) | -0.00099 and -0.00098: binding energy falls the same | numerical |
| Distance fallen vs exact Rindler | 43.2 vs 43.37 blocks | numerical |
| Pound-Rebka, 33 cm optical clocks, Gravity Probe A, Galileo satellites | All match (GR-equal redshift at this order) | exact + published |

## 4. Light, delay, perihelion: which spacing (`03`)

| Fork | Bending / Shapiro / perihelion vs GR | Verdict | Label |
|---|---|---|---|
| Count only (p = 0) | 0.50 / 0.50 / 0.33 to 0.50 | Broken (half bending; Eddington 1919, Cassini) | numerical + published |
| Count + spacing, p = 1/3 | 0.67 / 0.67 / 0.56 | Broken | numerical |
| Count + spacing, p = 1 (A = 1/N) | 1.00 / 1.00 / 1.00 | Passes (gamma = 1, beta = 1) | numerical + published |
| Both scaled alike (Nordstrom) | 0 / 0 / -0.33 | Broken | numerical + published |
| Wave check | Light only feels N/A, so "grid packing" and "space bending" are the same thing for any measurement | numerical + exact |

So spacing must respond exactly as strongly as the count (A = 1/N). With q = 0 this
is the exponential metric N = e^(-U): matches every solar-system test (Cassini
gamma - 1 = (2.1 +/- 2.3)e-5; Mercury beta - 1 = (-2.7 +/- 3.9)e-5).

## 5. The source: energy, not entropy (`04`)

| Fork | Result | Label |
|---|---|---|
| Entropy as source | Titanium and platinum would fall 100% differently; MICROSCOPE allows < 1e-13. Broken | numerical + published |
| Entropy mixed in | Share below 1e-13 | estimate + published |
| Rest mass only (no binding) | Off by ~1e11 times the limit. Broken | estimate + published |
| All energy as source | Passes | exact + published |
| Nordtvedt (planets with self-gravity) | Count only plain -1, count only log +1, count + spacing log 0 vs Moon ranging (-0.2 +/- 1.1)e-4 | exact + published |

## 6. Entropy and horizons (`05`)

| Test | Result | Label |
|---|---|---|
| Horizon "molecules" on random blocks, fixed depth | Count grows with area (exponent 0.99), ~8 per unit area | numerical |
| Same, deeper blocks | Count keeps growing with depth (89, 366, 609, 869): no finite entropy per area here. Open (refined counts in Barton et al. 2019 claim it settles) | numerical + published |
| Black holes, exponential metric | No horizon; shadow 4.6% larger than GR. EHT allows ~10-17%: not yet ruled out, but no Hawking entropy either | exact + published |
| Neutrons bouncing in gravity (qBounce levels) | 13.72, 23.99, 32.39, 39.82 um, match exact | numerical |
| Kobakhidze 2011 objection to entropic gravity | Avoided: gravity here is a clock rate inside a unitary rule, not a statistical force | exact (argument) |

## 7. Speed of gravity and what kind of field (`06`)

| Fork | Result | Label |
|---|---|---|
| Diffusive (first-order) relaxation | Speed depends on frequency (0.032 to 0.071, matches sqrt(2 D omega)), fades with distance. GW170817 needs speed = c to 1e-15. Broken | numerical + Lean (`diffusion_leaves_tail`) + published |
| Second-order reversible rule (Phase 6) | Speed 0.998 to 1.005 of light speed at every frequency | numerical + Lean (`wave_rule_moves_at_c`) |
| One number per block (scalar) | No GW polarization match (GW170814 ~1000:1 against), no frame dragging (Gravity Probe B), wrong binary-pulsar decay. Broken | published |
| Ten numbers per block (a tensor) | The only fit; Weinberg 1964, Deser 1970, Lovelock 1971 force it to be GR at low energy | published |

## 8. Honest reading

* Working: inverse square from any leak-free local rule; universal falling,
  binding energy included; clocks; light bending, delay and perihelion once
  spacing follows the count (A = 1/N); energy as source; gravity at light speed
  with the reversible rule; neutron levels.
* Broken: count only (half bending), diffusion, long-range rules, entropy or rest
  mass as source, a single number per block.
* The data push the grid from "one clock number per block" to a full tensor per
  block, which is the original "time as a tensor" picture, and then theorems turn
  it into general relativity. The scalar dead end (exponential metric) has no
  horizon and a 4.6% larger black-hole shadow, a sharp future test.
* Open: three space dimensions are put in by hand; horizon entropy per area does
  not settle in these runs; nothing beyond causal-set and emergent-gravity work
  is predicted yet.
