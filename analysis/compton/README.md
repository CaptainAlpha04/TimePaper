# Phase 4: the Compton box rewind

The idea under test: time is a field that carries not a tick count but the
change itself (which values changed between two events and what each change
did). The field stores that record. One big arrow with nested smaller local
clocks. Flipping the arrow (a polarity flip of a line field with a plus/minus
label, seam in space) hands the record back to matter, so matter returns to its
pre-event state. First test case: one Compton scattering (photon + electron)
inside a sealed mirrored box, with the whole box flipped.

## The model, written precisely

| Piece | Definition | Label |
|---|---|---|
| Arrow | Line field u (only u⊗u enters) plus a ± label ε, flips by a jump at a membrane seam in space (RT5b, RT3) | Model choice, from phase 2 |
| Local clocks | Proper time along each worldline, relative to the global arrow; nested clocks = ordinary time dilation | Model choice |
| Record | A field register R(x). At an event with outcome j the field goes from blank to a state r_j: R holds which values changed (momentum transfer, polarization, spin) and where. Quantum mechanically this is a unitary that correlates r_j with outcome j | Model choice |
| Hand-back | On the flip, a process controlled by R that maps each outcome j back to the pre-event state | Model choice |
| Flip coupling | Only couplings odd in ε see the flip (FlipBlindness.lean); bounded near 1e-22 eV | Lean-proven + published bound |

## Results

Scripts: `01_box_classical.py` (1D relativistic box, exact kinematics),
`02_record_quantum.py` (record, decoherence, Zeno, cavity). Lean:
`proofs/lean/BoxRewind.lean`, `proofs/lean/RecordLeftBehind.lean`.

| # | Question | Verdict | Label |
|---|---|---|---|
| C1 | Do the laws allow one Compton event to run backward? | Yes. Reversed outgoing momenta collide back into the reversed initial state (relativistic 1D to 1e-16; Newtonian 1D Lean-proven, `reverse_collision`) | Lean-proven (Newtonian), numerical (relativistic), published (inverse Compton) |
| C2 | Does a sealed box undo the event with no field at all? | Yes for momenta: mirrors reverse each momentum, so the next meeting is the exact reverse event, in 88.9% of event positions in the toy layout (electron reaches its mirror first). Position comes back exactly only if the event sits at x0 = L/(1+v) (`returns_to_start_iff`). The event then repeats: scatter, unscatter | Lean-proven (algebra), numerical |
| C3 | Quantum version of C2 | A sealed cavity already returns one emission to its start (vacuum Rabi oscillation, P = cos²(gt)); seen with single atoms (Brune et al. 1996) | Exact + published |
| C4 | Can the field log changes and subtract them on the flip? | Momenta come back exactly, positions do not. Restoring positions needs a full copy of the initial state. The log grows by one entry per mirror bounce (~3e8 per second for a 1 m box) | Exact |
| C5 | Flip = reverse every velocity | Works classically; error grows linearly in 1D and ~2.6x per bounce in a chaotic box (result 11b). For quantum matter it is the anti-unitary T, which no process can apply (Wigner) | Numerical + exact |
| C6 | Can a record that resets every outcome be handed back, leaving the field blank? | No. Any overlap-preserving (unitary) process that sends two different outcomes to the same matter state leaves the field in two orthogonal states (`record_left_behind`, `no_blank_reset`). A rewind that leaves the field blank is the inverse dynamics and needs no record | Lean-proven |
| C7 | Size of the record for one event | ~16 bits for direction to 1°, ~29 bits to 0.01°, plus ~60-120 bits for where (1 m box), plus one entry per bounce | Exact (for the stated resolution) |
| C8 | Does a record good enough to rewind clash with data? | Yes. A record of where a change happened is a which-path detector. Single-photon interference above 98% visibility (Grangier, Roger, Aspect 1986) caps its distinguishability at D ≤ 0.20 (V² + D² ≤ 1, Englert 1996). A flip using it picks the right reset at most (1+D)/2 = 0.60 of the time vs 0.50 blind | Exact + published |
| C9 | Virtual events | Recording virtual emissions would spoil the alpha/2pi term (1.16e-3) in the electron magnetic moment, measured to 1.3e-13 (Fan et al. 2023): excluded by ~1e10. The field would have to know which events are real, which is the measurement problem | Estimate |
| C10 | Landauer cost | kT ln2 per bit to wipe a mixed record: ~2e-20 J per event at 300 K. Not the obstacle | Exact |
| C11 | "Hold the pre-event state so the change never happens" | Real: the quantum Zeno effect (Itano et al. 1990). It needs checks faster than the event (1 ns event held at 99% for 1 s: a check every 4e-20 s), works by recording, and prevents rather than rewinds | Exact + published |
| C12 | Does a recording field help the box's own rewind? | No, it breaks it. Record overlap 0.99 per step (40 steps) drops the return from 1.00 to 0.91; overlap 0.9 drops it to 0.55; a perfect record freezes the system instead (Zeno) | Numerical |
| C13 | Can the flip deliver the record at all? | No. Odd couplings ≤ 1e-22 eV give a phase of 7e-16 rad over a 1 m flipped region's 4.4 ns life; a hand-back needs a phase of order 1. Short by ~1e15 | Estimate |
| C14 | Can the sealed Compton box be built? | Not for real Compton photons: X-ray mirrors are narrow-band Bragg crystals and the Compton shift (~4% at 10 keV backscatter) leaves the band. Optical light can be held for ~1e6 bounces (1.6 ppm loss, Rempe et al. 1992) but its Compton recoil is ~4e-6 | Estimate + published |

## Fork map

| Fork | Branch | Where it lands |
|---|---|---|
| Record | none | The box itself undoes the event (C2, C3). Survives, but it is ordinary physics |
| Record | in the field | Must stay behind (C6), decoheres (C8, C12), excluded for virtual events (C9), cannot be delivered (C13). Broken as a rewind mechanism |
| Flip action | arrow only (sheets) | Nothing rewinds (result 3) |
| Flip action | reverse velocities | Classical only; anti-unitary for quantum matter (C5, RT8). Broken |
| Flip action | record-controlled reset | Leaves the record behind; positions need a full copy (C4, C6) |
| Box | perfect | Rewinds by itself (C2, C3) |
| Box | leaky | Return probability (1-loss)^bounces; for real Compton photons the box does not hold (C14) |
| Lock-in | via records | Quantum Zeno: prevention, not rewind (C11) |

## Bottom line

At the level of one Compton event, the physics allows the event to be undone,
and a sealed box does it by itself (exactly in momentum, and in position when
the box is tuned to the event). A time field that stores the change adds
nothing to that and costs a lot: the record cannot be handed back, it acts as a
which-path detector that interference data force to be nearly empty, it would
spoil precision QED if it recorded virtual events, and the flip has no coupling
strong enough to deliver it. What survives of the idea is the quantum Zeno
effect (holding a state so a change never happens), which is real but works by
ordinary measurement and prevents rather than rewinds.
