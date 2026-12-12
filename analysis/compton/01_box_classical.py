"""Compton box rewind, classical toy (1D, exact relativistic kinematics).

A photon and an electron in a 1D box with perfect mirrors at x=0 and x=L.
Units: c = 1, electron mass m = 1 (energies in units of 511 keV).
In 1D, Compton scattering is backscattering (theta = pi): the 1D elastic
collision, solved exactly in the centre-of-momentum frame. Treating every
photon-electron meeting as a backscatter is a model choice for the toy.

Four setups, one per fork:
 A. No field, no flip: does the box itself undo the event?
 B. Field keeps a record of momentum changes; the flip subtracts them.
 C. Flip reverses every velocity (Loschmidt), with an imperfect record.
 D. Leaky box: mirror loss per bounce.
Run: python3 -I 01_box_classical.py
"""
import math
import random

E0 = 1.0          # incoming photon energy (= 511 keV)
L = 1.0
out = []
P = out.append


def vel_e(p):
    return p / math.sqrt(1 + p * p)


def collide(k, p):
    """Exact 1D photon-electron elastic collision (backscatter in CM frame)."""
    Etot = abs(k) + math.sqrt(1 + p * p)
    Ptot = k + p
    b = Ptot / Etot
    g = 1 / math.sqrt(1 - b * b)
    kc = g * (k - b * abs(k))      # photon momentum in CM frame
    kc = -kc                        # reversed in CM
    k2 = g * (kc + b * abs(kc))
    return k2, Ptot - k2


def run(state, t_end, flip=None, log=None, max_events=10000):
    """Event-driven evolution. state = [xg, k, xe, p]. flip(t, state) may
    act once at time t_flip (given as flip[0]). Returns final state and events."""
    xg, k, xe, p = state
    t = 0.0
    events = []
    flipped = False
    for _ in range(max_events):
        vg = 1.0 if k > 0 else -1.0
        ve = vel_e(p)
        cand = []
        # photon wall
        tw = (L - xg) / vg if vg > 0 else -xg / vg
        cand.append((tw, "gw"))
        # electron wall
        if ve > 0:
            cand.append(((L - xe) / ve, "ew"))
        elif ve < 0:
            cand.append((-xe / ve, "ew"))
        # meeting (approaching only)
        dv = vg - ve
        dx = xe - xg
        if dv != 0:
            tm = dx / dv
            if tm > 1e-12:
                cand.append((tm, "meet"))
        dt, kind = min(cand)
        if flip is not None and not flipped and t + dt >= flip[0]:
            dt0 = flip[0] - t
            xg += vg * dt0
            xe += ve * dt0
            t = flip[0]
            xg, k, xe, p = flip[1](t, [xg, k, xe, p], events)
            flipped = True
            continue
        if t + dt >= t_end:
            dt = t_end - t
            xg += vg * dt
            xe += ve * dt
            t = t_end
            break
        xg += vg * dt
        xe += ve * dt
        t += dt
        if kind == "gw":
            dk = -2 * k
            k = -k
            xg = min(max(xg, 0.0), L)
            events.append((t, "photon-mirror", dk, 0.0, xg, xe))
        elif kind == "ew":
            dp = -2 * p
            p = -p
            xe = min(max(xe, 0.0), L)
            events.append((t, "electron-mirror", 0.0, dp, xg, xe))
        else:
            k2, p2 = collide(k, p)
            events.append((t, "compton", k2 - k, p2 - p, xg, xe))
            k, p = k2, p2
            xg = xe
    return [xg, k, xe, p], events


k1, p1 = collide(E0, 0.0)
v1 = vel_e(p1)
P("COMPTON BOX REWIND, classical 1D toy")
P("")
P("One event [exact]: photon %.3f in, electron at rest. Out: photon %.4f"
  " (backscattered), electron momentum %.4f, speed %.4f c." % (E0, k1, p1, v1))
kk, pp = collide(-k1, -p1)
P("Reverse both outgoing momenta and collide again: photon %.6f, electron %.2e."
  % (kk, pp))
P("So one collision run on reversed momenta gives the reversed initial state"
  " (time symmetry of the 1D elastic collision; Newtonian case Lean-proven in"
  " proofs/lean/BoxRewind.lean).")
P("")

# ---------- A. the box alone ----------
P("A. No field, no flip. Does the box undo the event by itself?")
P("   Mirrors reverse each momentum and keep its size. If the electron reaches")
P("   its mirror before the photon returns, the next meeting has both momenta")
P("   reversed, so it is the exact reverse collision.")


def first_events(x0, n=12):
    # photon starts at 0+ moving right, electron at rest at x0
    st = [1e-12, E0, x0, 0.0]
    _, ev = run(st, 50.0, max_events=n)
    return ev


for x0 in [0.3, 0.5, L / (1 + v1), 0.8]:
    ev = first_events(x0)
    comps = [e for e in ev if e[1] == "compton"]
    c1, c2 = comps[0], comps[1]
    # after second Compton, momenta
    k_after = E0 + c1[2] + sum(e[2] for e in ev if e[0] > c1[0] and e[0] <= c2[0])
    p_after = c1[3] + sum(e[3] for e in ev if e[0] > c1[0] and e[0] <= c2[0])
    reversed_ok = abs(k_after + E0) < 1e-9 and abs(p_after) < 1e-9
    P("   event at x0=%.4f: 2nd meeting at x=%.4f, photon after = %+.6f, electron"
      " after = %+.1e -> %s; electron rests %.4f from where it started."
      % (x0, c2[5], k_after, p_after,
         "momenta exactly reversed" if reversed_ok else "NOT the reverse",
         abs(c2[5] - x0)))
P("   [exact] Meeting point y = 2L/(1+v) - x0, so the electron ends back at x0")
P("   only if x0 = L/(1+v) = %.4f L (box tuned to the event). Elsewhere momenta" % (1 / (1 + v1)))
P("   return exactly but the position is off.")
# fraction of placements where the box undoes the event at the 2nd meeting
good = 0
N = 2000
for i in range(N):
    x0 = (i + 0.5) / N
    ev = first_events(x0, n=8)
    comps = [e for e in ev if e[1] == "compton"]
    if len(comps) < 2:
        continue
    c1, c2 = comps[0], comps[1]
    p_after = c1[3] + sum(e[3] for e in ev if c1[0] < e[0] <= c2[0])
    if abs(p_after) < 1e-9:
        good += 1
P("   [numerical] Over event positions spread evenly across the box, the second")
P("   meeting is the exact reverse for %.1f%% of them (electron reaches its" % (100 * good / N))
P("   mirror first). Then the event repeats: scatter, unscatter, scatter ... a")
P("   classical cousin of the vacuum Rabi oscillation seen in real cavities.")
P("")

# ---------- B. momentum-change record ----------
P("B. The field logs every change (every Compton AND every mirror bounce) and")
P("   the flip subtracts them all.")
x0 = 0.5
st0 = [1e-12, E0, x0, 0.0]
for tf in [0.7, 3.3, 10.1]:
    def reset(t, s, events):
        k = s[1] - sum(e[2] for e in events)
        p = s[3] - sum(e[3] for e in events)
        return [s[0], k, s[2], p]
    sf, ev = run(st0, tf + 1e-9, flip=(tf, reset))
    n_log = len(ev)
    P("   flip at t=%.1f L/c: %3d changes logged; momenta after reset photon %+.6f,"
      " electron %+.1e (exact); positions photon %.3f, electron %.3f (started"
      " at 0, %.1f)." % (tf, n_log, sf[1], sf[3], sf[0], sf[2], x0))
P("   [exact] Momenta come back exactly, positions do not: a list of changes")
P("   says what changed, not where things now are. To restore positions too,")
P("   the record must hold where every part started, i.e. a full copy of the")
P("   initial state. The log grows by one entry per mirror bounce, about")
P("   c/L bounces per second (3e8 per second for a 1 m box).")
P("")

# ---------- C. velocity reversal ----------
P("C. Flip = reverse every velocity (Loschmidt), then let the box run.")
st0c = [0.05, E0, 0.5, 0.0]


def reverse_with_error(eps):
    def f(t, s, events):
        rng = random.Random(1)
        return [s[0], -s[1] * (1 + eps * rng.uniform(-1, 1)),
                s[2], -s[3] * (1 + eps * rng.uniform(-1, 1))]
    return f


for tf in [6.0, 60.0, 600.0]:
    for eps in [0.0, 1e-9, 1e-6]:
        sf, ev = run(st0c, 2 * tf, flip=(tf, reverse_with_error(eps)), max_events=10**6)
        dpos = max(abs(sf[0] - st0c[0]), abs(sf[2] - st0c[2]))
        dmom = max(abs(sf[1] + E0), abs(sf[3]))
        P("   flip at t=%5.0f L/c, record error %.0e: back at 2t_f, position off by"
          " %.1e L, momentum off by %.1e" % (tf, eps, dpos, dmom))
P("   [numerical] In this 1D box the error grows roughly in proportion to elapsed")
P("   time (no chaos). In a 3D box the motion is chaotic and error grows ~2.6x per")
P("   bounce (result 11b), so a 1e-30 error is lost within ~70 bounces.")
P("   [exact, RT8] For quantum matter this flip is the time-reversal operation")
P("   T, which is anti-unitary: no physical process can apply it (Wigner).")
P("")

# ---------- D. leakage ----------
P("D. Leaky box. Every bounce loses the photon with probability (1 - R).")
for loss, label in [(1.6e-6, "best optical supermirror (Rempe et al. 1992)"),
                    (1e-2, "X-ray Bragg mirror at its design energy"),
                    (1.0, "X-ray mirror after the Compton shift (off band)")]:
    for nb in [2, 1e3, 1e6]:
        if loss == 1.0 and nb > 2:
            continue
        pr = (1 - loss) ** nb if loss < 1 else 0.0
        P("   loss %.1e (%s), %g bounces: photon still inside %.3g"
          % (loss, label, nb, pr))
P("   [estimate] A real Compton event needs keV-MeV photons. Normal-incidence")
P("   X-ray mirrors are Bragg crystals with a very narrow band, and Compton")
P("   backscatter at 10 keV shifts the energy by ~4%, far outside it, so the")
P("   scattered photon is not held. Optical photons can be held for ~1e6")
P("   bounces, but their Compton recoil is ~4e-6 of the energy (Thomson limit).")
P("")
P("SUMMARY")
P("  A (box alone): momenta undone exactly at the next meeting in most layouts;")
P("    position too if the box is tuned to the event. No field needed.")
P("  B (change log): momenta exact, positions wrong unless the record is a")
P("    full copy of the start; log grows with every bounce.")
P("  C (velocity flip): works classically, fragile; impossible for quantum")
P("    matter (anti-unitary T).")
P("  D (leaks): the sealed Compton box cannot be built for real Compton photons.")

print("\n".join(out))
