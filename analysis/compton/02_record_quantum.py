"""Compton box rewind, quantum side: what a field that stores the change costs.

Model (the idea under test): the field holds a record of each event's change and the
flip hands it back so matter returns to its pre-event state. In quantum
mechanics a record is a field state |r_j> correlated with outcome j.

 1. How much the record must hold for one Compton event.
 2. A process that sends every outcome back to the same pre-event state must
    leave the record behind (Lean: proofs/lean/RecordLeftBehind.lean).
 3. A record good enough to rewind is a which-path detector: limits from
    interference data.
 4. Virtual events: the electron magnetic moment.
 5. "Hold the pre-event state fixed": the quantum Zeno effect.
 6. A sealed box already rewinds a single event (vacuum Rabi oscillation),
    and a recording field stops it.
Run: python3 -I 02_record_quantum.py
"""
import math
import numpy as np

out = []
P = out.append
P("COMPTON BOX REWIND, quantum side")
P("")

# ---------- 1. record size ----------
def kn(E, th):
    """Klein-Nishina dsigma/dOmega (unnormalized), E in units of m c^2."""
    r = 1 / (1 + E * (1 - math.cos(th)))
    return r * r * (r + 1 / r - math.sin(th) ** 2)


def outcome_entropy(E, dth_deg):
    n = int(round(180 / dth_deg))
    th = (np.arange(n) + 0.5) * math.pi / n
    w = np.array([kn(E, t) for t in th]) * np.sin(th) * (math.pi / n)
    w = w / w.sum()
    nphi = int(round(360 / dth_deg))
    # cells: theta bins x phi bins, uniform in phi: H = H_theta + log2(nphi)
    w = w[w > 0]
    return float(-(w * np.log2(w)).sum() + math.log2(nphi))


P("1. Record size for one Compton event [exact for the stated resolution].")
for E, lab in [(1.0, "511 keV photon"), (2.0 / 511e3, "2 eV photon")]:
    for d in [1.0, 0.01]:
        P("   %s, outgoing direction to %.2f deg: %.1f bits" % (lab, d, outcome_entropy(E, d)))
P("   Where it happened, to one wavelength in a 1 m box: 3 log2(L/lambda) =")
P("   %.0f bits (2 eV light) or %.0f bits (511 keV)." % (3 * math.log2(1 / 620e-9), 3 * math.log2(1 / 2.43e-12)))
P("   Every mirror bounce is also a change and adds its own entry.")
P("")

# ---------- 2. the record stays behind ----------
P("2. Sending every outcome back to one pre-event state.")
w = np.array([kn(1.0, t) * math.sin(t) for t in (np.arange(180) + 0.5) * math.pi / 180])
p = w / w.sum()
a = np.sqrt(p)                      # outcome amplitudes (180 direction bins)
n = len(a)
# joint state after the event and the write: sum_j a_j |out_j>|r_j>, then a
# controlled reset |out_j>|r_j> -> |in>|r_j>.  Matter is back, field holds:
S_field_marg = float(-(p * np.log2(p)).sum())
P("   [exact] With orthogonal records the controlled reset returns matter to the")
P("   start exactly, but the field is left in sum_j a_j |r_j>, a state that")
P("   depends on the event, not blank. Blanking it needs the event's exact")
P("   amplitudes, i.e. the inverse dynamics, which could have undone the event")
P("   with no record. Once that record mixes with anything else it holds the")
P("   outcome entropy, %.1f bits here (1 deg bins in angle, 511 keV)." % S_field_marg)
P("   [Lean-proven] Any process that preserves overlaps (unitarity) and sends")
P("   two different outcomes to the same matter state must leave the field in")
P("   two orthogonal states: the record cannot be handed back with the field")
P("   left blank (RecordLeftBehind.lean). A rewind that leaves the field blank")
P("   is just the inverse of the dynamics, and that needs no record at all.")
P("   [exact] Wiping a mixed record costs at least kT ln2 per bit (Landauer):")
for T in [2.7, 300.0]:
    P("     at %5.1f K: %.1e J per Compton event (%.1f bits)" % (T, 1.380649e-23 * T * math.log(2) * S_field_marg, S_field_marg))
P("   Tiny, so energy is not the obstacle; the obstacle is that the record")
P("   piles up with every event and every bounce.")
P("")

# ---------- 3. which-path ----------
P("3. A record good enough to rewind is a which-path detector.")
P("   [exact] If the two arms of an interferometer leave records r1, r2, the")
P("   fringe visibility is multiplied by |<r1|r2>|, and V^2 + D^2 <= 1 where D is")
P("   how well the record tells the arms apart (Englert 1996).")
V = 0.98
D = math.sqrt(1 - V * V)
Ph = 0.5 * (1 + D)
P("   [published] Single-photon interference with visibility above 98% (Grangier,")
P("   Roger, Aspect 1986). Each arm reflects off different mirrors, i.e. a change")
P("   happens at different places. So any record of where a change happened")
P("   has overlap >= %.2f, distinguishability D <= %.2f." % (V, D))
P("   [exact] The best a flip can do using such a record to pick the right")
P("   reset for a two-way event is the Helstrom limit (1 + D)/2 = %.2f, against" % Ph)
P("   0.50 for a blind guess. The record that physics allows is almost empty.")
P("")

# ---------- 4. virtual events ----------
alpha = 1 / 137.035999
P("4. Virtual events [estimate].")
P("   The electron emits and reabsorbs virtual photons all the time; the first")
P("   such term in its magnetic moment is alpha/2pi = %.4e. If the field" % (alpha / 2 / math.pi))
P("   recorded those changes, the loop would decohere and this term would shift")
P("   at order 1. The moment is measured to 1.3e-13 (Fan et al. 2023, PRL 130,")
P("   071801), so a record of virtual changes is excluded by ~1e10. The field")
P("   would have to record only 'real' events, and saying which those are is")
P("   the measurement problem itself, not something the field can settle.")
P("")

# ---------- 5. Zeno ----------
P("5. Holding the pre-event state fixed: the quantum Zeno effect [exact; published")
P("   in the lab, Itano et al. 1990, PRA 41, 2295].")
P("   A transition that would complete in time pi/Omega is checked every tau.")
P("   Survival after time t: cos^2(Omega tau/2)^(t/tau) ~ exp(-Omega^2 tau t/4).")
for Om, lab in [(1e9, "1 ns event"), (1e15, "1 fs event")]:
    tau = 4 * 0.01 / (Om ** 2 * 1.0)
    P("   %s, held at 99%% for 1 s: check every %.0e s (%.0e checks per s)" % (lab, tau, 1 / tau))
# numerical check
Om, tau, t = 1.0, 0.01, 3.0
psi = np.array([1, 0], dtype=complex)
U = np.array([[math.cos(Om * tau / 2), -1j * math.sin(Om * tau / 2)],
              [-1j * math.sin(Om * tau / 2), math.cos(Om * tau / 2)]])
surv = 1.0
for _ in range(int(round(t / tau))):
    psi = U @ psi
    surv *= abs(psi[0]) ** 2
    psi = np.array([1, 0], dtype=complex)
P("   numerical check (Omega=1, tau=0.01, t=3): survival %.5f vs formula %.5f;"
  % (surv, math.cos(Om * tau / 2) ** (2 * t / tau)))
P("   unchecked it would be %.3f." % math.cos(Om * t / 2) ** 2)
P("   This is real and does what the egg idea asked for: it stops the change")
P("   from happening. It works by recording (each check is a measurement), it")
P("   prevents rather than rewinds, and it needs checks faster than the event.")
P("")

# ---------- 6. the box rewinds by itself ----------
P("6. A sealed box already undoes a single event, unless something records it.")
P("   [exact] Atom excited, cavity empty, coupling g: the photon is emitted and")
P("   reabsorbed, P(excited) = cos^2(g t). At t = pi/g it is back to the start.")
P("   [published] Seen with single atoms in a microwave cavity (Brune et al. 1996,")
P("   PRL 76, 1800); such cavities hold a photon for up to about half a second")
P("   (Gleyzes et al. 2007, Nature 446, 297).")
P("   [numerical] Same system with the field recording 'emitted or not' 40 times")
P("   before the return, record overlap c each time:")
g = 1.0
steps = 40
T = math.pi / g
dt = T / steps
H = np.array([[0, g], [g, 0]], dtype=complex)
w_, V_ = np.linalg.eigh(H)
Ud = V_ @ np.diag(np.exp(-1j * w_ * dt)) @ V_.conj().T
for c in [1.0, 0.999, 0.99, 0.9, 0.0]:
    rho = np.array([[1, 0], [0, 0]], dtype=complex)
    for _ in range(steps):
        rho = Ud @ rho @ Ud.conj().T
        rho[0, 1] *= c
        rho[1, 0] *= c
    P("     c = %.3f: back to the start at t = pi/g with probability %.4f" % (c, rho[0, 0].real))
P("   With a perfect record (c = 0) the system is held near the start (Zeno):")
P("   it is never emitted, so nothing is rewound. A partial record breaks the")
P("   return. The box's own rewind needs the field to record nothing.")

P("")
# ---------- 7. can the flip reach matter at all ----------
hbar = 6.582e-16  # eV s
life = 1.311 / 2.998e8   # 1 m bubble lifetime (result 2, RT7)
P("7. Can the flip hand anything back? [estimate, from results 2, 3 and RT7]")
P("   Only couplings odd in the arrow notice a flip (Lean, FlipBlindness.lean),")
P("   and those are bounded near 1e-22 eV (Heckel et al. 2008). Over the life of")
P("   a 1 m flipped region (%.1f ns) that is a phase of %.0e rad. To return a" % (life * 1e9, 1e-22 * life / hbar))
P("   Compton event the hand-back must act with a phase of order 1 (it moves the")
P("   particles between orthogonal states), so it falls short by about 1e15.")
P("   A record stored in the field, even if allowed, could not be delivered.")

print("\n".join(out))
