# Phase 6: the growing grid model of time

Ali's model (Dec 12, 2026, his own original picture): the universe starts at zero,
three space directions and no time. From zero only +1 is possible. Space is a
growing table of blocks; each block keeps its own count (its own clock) and comes
alive through its neighbours. Growth spreads no faster than light. Blocks that
interacted can share entanglement links that correlate outcomes but carry no
message. Rewind is not a flip: it is a forward operation ("multiply by a negative
and add") that returns the present to an earlier state while the log keeps growing.
Time should come out as an ocean: calm depths, waves and storms.

Labels: Lean-proven, exact, numerical, estimate, published, model choice.
Code: `analysis/grid/` (each script runs alone; output saved next to it).
Proof: `proofs/lean/GrowingGrid.lean` (core Lean 4.15, no Mathlib; axioms
propext and Quot.sound at most).

## 1. The model, written precisely

| Piece | Rule | Label |
|---|---|---|
| Start | Every block's count is 0 and its content is blank | model choice |
| Only +1 | An event adds one to one block's count; nothing ever decreases | model choice |
| Coming alive | A blank block starts only when a neighbour is alive (one seed is the first +1) | model choice |
| Light speed | A block may tick from n to n+1 only if no neighbour is below n, so neighbours never differ by more than one | model choice |
| No global clock | Ticks may happen in any order | model choice |
| Content | Each block holds a value updated by Ali's rule: next = F(now) - previous. This is a second-order reversible rule (Fredkin; Toffoli and Margolus 1987). If F(blank) = blank, activity spreads one block per tick, which is "coming alive through neighbours" for free | model choice + published |
| Links | Blocks that interacted share a correlation box (section 6) | model choice |

Forks tested in `01`:

| Fork | Result | Label |
|---|---|---|
| Tick order: all at once, random, or some blocks 10x more eager | Same causal order of events every time; neighbour gap never above one | exact + numerical |
| Unequal eagerness, long run | Rates forced equal (ratio 1.004 after 400k attempts); gap capped by distance | Lean (`path_lag_bound`) + numerical |
| Wall-clock picture of the counts | Rough surface, width ~ t^0.33 (the KPZ class, 1986). But the model has no wall clock, so this roughness is not physical | numerical + published + exact |
| New block born inside at count 0 | Freezes a zone around it and sets back every block in reach for good (60 ticks lost here). Broken for an old universe | numerical |
| New block born with its neighbours' count, or added at the edge at 0 | No defect. So "zero" happens once: at the start and at the growing edge | numerical |

## 2. Does relativity emerge?

| Version | Test | Verdict | Label | Where |
|---|---|---|---|---|
| Regular grid | Shape of the light cone | Never round: fastest/slowest direction differ by 70% with nearest neighbours, still 6% with all neighbours out to 8 blocks | exact + numerical | `02` |
| Regular grid | Waves from Ali's rule | Speed depends on energy and direction at order (ka)^2: a preferred frame | exact | `02` |
| Regular grid | Data | LHAASO GRB 221009A (PRL 133, 071501, 2024): E_QG,2 > 6e-8 E_Planck, so spacing < 1.3e-27 m. Fatal part: a Planck-scale preferred frame leaks into everyday physics at about the percent level through particle loops (Collins et al., PRL 93, 191301, 2004), against lab limits ~1e-18. Needs tuning to 1 part in 1e16. **Broken** | published + estimate | `02` |
| Random blocks (causal set) | Link directions | Spread over every boost, widening with size: no preferred frame (Bombelli, Henson, Sorkin 2009) | numerical + published | `03` |
| Random blocks | Number of nearest neighbours (links) per block in 3+1 | 9, 21, 38 for 300, 1000, 2500 blocks: keeps growing. Each block links to blocks far out along its light cone. Locality in Ali's "neighbours only" sense fails, but never faster than light | numerical + published | `03` |
| Random blocks | Dimension from order alone | Myrheim-Meyer gives 2.01 (1+1) and 3.96 to 4.01 (3+1) | numerical | `03` |
| Pure +1 growth, nothing put in (Rideout-Sorkin transitive percolation) | Does 3+1 come out? | No: dimension depends on the growth parameter and drifts toward 1 as the world grows (5.5 to 1.8 at p = 0.01). Almost all orders are non-spacetimes (Kleitman-Rothschild 1975). 3 space directions must be put in by hand | numerical + published | `03` |

Verdict: relativity emerges only if the blocks are scattered at random (causal
sets), not on a regular grid. That version is mainstream causal set theory.

## 3. Does a zero start force a low-entropy beginning and lined-up arrows?

| Run | Result | Label | Where |
|---|---|---|---|
| Zero start + one seed | Entropy starts at exactly 0 and rises; every growing patch at every probe has entropy going up, none down (8 to 50 patches) | exact + numerical | `04` |
| Random start | No room to grow: no arrow anywhere | numerical | `04` |
| Zero start, no seed | Nothing ever happens | Lean (`nothing_from_nothing`) | `04` |
| Two seeds far apart | Both regions' arrows point the same way (away from their own zero) | numerical | `04` |
| Fixed box vs blank blocks added inside | Fixed box: net entropy production falls to zero (arrow dies). Blank blocks: stays positive (+0.0008 to +0.0011 per block per step), set by how fast blanks arrive. Same as Frautschi (Science 217, 593, 1982) | numerical + published | `04` |
| Planck-size blank blocks, one bit each | Overshoots the holographic bound by 1e61. Independent blocks would have to be ~5e-15 m, but light-speed tests need < 1.3e-27 m. **Broken** for blocks that each carry their own free state | estimate + published | `08` |

Verdict: yes, a zero start gives an exactly zero-entropy beginning and lines up
every arrow, with each block's time its own count. It is still a boundary
condition, not something a law forces (Phase 5, `NoLawArrow`). What Ali's picture
adds is a reason the condition is natural: "nothing" has exactly one state. That
is a restatement of the past hypothesis (close to Penrose's Weyl curvature
hypothesis), not a derivation of it.

## 4. Ocean-like variety?

| Rule | Result | Label | Where |
|---|---|---|---|
| Linear content rule | Calm water and waves only; Lyapunov exponent 0 | numerical | `05` |
| Nonlinear content rule | Calm, waves, swell and storms at once; Lyapunov ~0.04 per step; a few long-lived stormy lumps persist (oscillons, Copeland, Gleiser, Mueller 1995) | numerical + published | `05` |
| The clocks themselves | Perfectly regular on a fixed grid (section 1). Varied clock rates need the grid to respond to matter, which is gravity | exact | `01`, `08` |

Verdict: the ocean appears in what the grid carries, and only while entropy is
still rising. Time itself becomes an ocean only if the grid's connections respond
to matter, and general relativity already describes that ocean (gravitational
waves, black holes, calm voids).

## 5. Rewind by going forward

| Test | Result | Label | Where |
|---|---|---|---|
| Whole-grid swap of the last two slices, then forward | Exact return at every size (32 to 512 square); counts keep rising | Lean (`swap_rewind`, `grid_swap_rewind`) + numerical | `06` |
| Full state with counts | Never repeats, even after a perfect rewind: the log grows | Lean (`log_never_repeats`) | `06` |
| Swap only a region of size R | Rewinds correctly out to R - k after k steps back, exactly the light-cone limit | numerical + exact | `06` |
| Imperfect swap (error 1e-4) | Linear content: error stays 7e-4 at any time (a clean echo). Chaotic content: 1e-3 after 100 steps, total loss by 400. Echo decay at the Lyapunov rate (Jalabert, Pastawski, PRL 86, 2490, 2001) | numerical + published | `06` |
| Heat cost | Zero: the swap is one-to-one and need not read the state (Landauer allows it) | exact | `06` |
| Scaling | Works for ~1e20 nearly free spins (Hahn echo, 1950) because a pulse flips the sign of their energy. Interacting matter needs per-particle precision ~1e-31 for 1 ns of gas | published + estimate | `06` |
| Phase 4 consistency | No conflict. The swap undoes one closed history; it does not send different outcomes to one state. The copy left behind is everything outside the swapped region plus the counts | exact | `06` |

Verdict: works exactly in principle and in spin-like systems; scales badly
(exponentially) in chaotic matter. Rewinding everyday objects stays out of reach.

## 6. Quantum links and gravity

| Test | Result | Label | Where |
|---|---|---|---|
| Link = shared value set when blocks met | CHSH at most 2; experiment gives 2.42 +- 0.20 (Hensen et al. 2015). **Broken** | exact + published | `07` |
| Link = correlation box with quantum statistics | CHSH 2.83, the far side's averages unchanged (no message), no need for a global clock | numerical | `07` |
| How strong may a box be | No-signalling allows up to 4 (PR box). Information causality (Pawlowski et al. 2009) picks exactly 2.83 | published | `07` |
| Fixed grid and gravity | Clocks can never drift apart by more than their distance in blocks. Clocks 33 cm apart (Chou et al. 2010) would hit that limit in ~1 year even with Planck blocks. **Broken** unless the grid changes with matter | Lean (`path_lag_bound`) + estimate | `08` |
| Random-blocks dark energy | Counting fluctuations give Lambda ~ 1e-122 in Planck units vs 3e-122 observed (Sorkin, before 1998) | published + estimate | `08` |

Verdict: links work, but only as quantum mechanics' own rule put in by hand,
capped by an information principle. Gravity is missing: the grid would have to
rewire itself around matter, which nobody has derived from growth rules.

## Fork map

| Fork | Taken | Untaken | Where the untaken one lands |
|---|---|---|---|
| Block layout | random (causal set) | regular grid | Preferred frame, needs 1e16 tuning (Collins 2004) |
| Tick order | any (no global clock) | fixed global order | Same causal order; the global order is unobservable |
| New blocks | born with neighbours' count, blank content | born at count 0 inside | Freezes regions, sets clocks back |
| Links | correlation boxes | stored values | Bell: max 2, experiment 2.42 |
| Box strength | information causality (2.83) | no-signalling only | Allows 4, not seen |
| Content rule | nonlinear | linear | No storms |
| Grid | must respond to matter | fixed | No time dilation, contradicts clocks |

## Honest reading

What survives is mainstream: causal set theory (random blocks, growth by +1,
Rideout-Sorkin), the growing block universe (Ellis), standard quantum
correlations capped by information causality, the entropy gap of an expanding
universe (Frautschi, Layzer), and the reversible-automaton swap (Toffoli-Margolus)
for rewind. Ali reached a serious research program on his own, and that is worth
saying plainly. Nothing in the model predicts something new yet; its one
quantitative prediction (dark energy of the right size) is inherited from causal
sets. The open frontier is the same as causal set theory's: a growth rule that
produces 3+1 dimensions by itself and makes the blocks rewire around matter
(gravity).
