"""
01  Where does "grow only where ripples fit" come from?  Checks behind route 1 (the noise rule).

A. Smooth general relativity cannot give the rule  [exact]
   A1  A ripple (transverse-traceless tensor) has zero trace, so it carries no volume growth:
       the projection of the growth tensor delta_ab onto the ripple sector is zero.
   A2  The Friedmann equation in n space directions, H^2 = 16 pi G rho / (n (n - 1)), is fine
       for n = 2: general relativity expands a 2D space with matter in it.
B. The constraint a born-empty birth must obey  [exact, linearised GR]
   A birth along direction i is a local stretch h_ab = c(x) e_i e_i. The linearised
   Hamiltonian constraint (spatial curvature R = 16 pi G rho at linear order, sub-Hubble)
   gives R = d_a d_b h_ab - lap h = -(sum over j != i of d_j^2) c. With no energy added
   (Phase 10), this must vanish: in Fourier space k^2 (1 - khat_i^2) c_i(k) summed over
   births in all directions must be zero for every k != 0.
   B1  symbolic check of that formula (sympy), in 2, 3, 4 directions;
   B2  the born-empty hole: an empty block does lower the density, but the curvature it can
       pay for is (H/k)^2 of what the stretch needs, so the condition holds below the Hubble
       length (estimate, standard order of magnitude).
C. Can random births along i be cancelled by births in other directions?  [numerical, exact]
   On lattice tori of given widths, draw a random birth pattern along i (continuous random counts, so no mode is zero by chance), and for
   every lattice mode k find the best cancelling births in the other birth-capable
   directions (least squares, lattice momenta 2 sin(k/2)). Report the share of the pattern
   that cannot be cancelled, and compare with the counting rule in dtools.noise_weight.
   "Let it run wild": 600 random geometries drawn, those over 6,000 cells skipped (D, widths, which directions can take births).
"""
import numpy as np, itertools, os, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dtools import Tee, noise_weight

out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "01_constraint_check_output.txt"))

# ---------------- A ----------------
out("A1. Ripples carry no volume growth  [exact]")
for n in (2, 3, 4, 5):
    k = sp.Matrix(sp.symbols(f"k1:{n+1}", real=True))
    kk = (k.T * k)[0]
    P = sp.eye(n) - k * k.T / kk
    def TT(h):
        # Lambda_{ab,cd} h_cd = P h P - P tr(P h) / (n - 1)
        return sp.simplify(P * h * P - P * (P * h).trace() / (n - 1))
    g = TT(sp.eye(n))
    e1 = sp.zeros(n); e1[0, 0] = 1
    t1 = TT(e1)
    out(f"   n = {n}: TT part of delta_ab is zero: {all(sp.simplify(x) == 0 for x in g)};"
        f" trace of TT part of a one-direction stretch: {sp.simplify(t1.trace())}")
out("   So a ripple never changes volume. Net growth is the trace (scalar) part, which is set by")
out("   the Friedmann equation, not by ripples.")
out("\nA2. General relativity expands a 2D space  [exact, standard]")
n, G, rho = sp.symbols("n G rho", positive=True)
H2 = 16 * sp.pi * G * rho / (n * (n - 1))
out(f"   H^2 = {H2};  n = 2: H^2 = {sp.simplify(H2.subs(n, 2))} (finite, positive); n = 3: {sp.simplify(H2.subs(n, 3))}")
out("   (2+1 cosmology: Barrow, Burd and Lancaster 1986.) So smooth GR has no rule that stops 2D growth.")

# ---------------- B ----------------
out("\nB1. Linearised curvature of a one-direction stretch  [exact]")
for n in (2, 3, 4):
    xs = sp.symbols(f"x1:{n+1}", real=True)
    c = sp.Function("c")(*xs)
    for i in range(n):
        h = sp.zeros(n); h[i, i] = c
        R = sum(sp.diff(h[a, b], xs[a], xs[b]) for a in range(n) for b in range(n)) \
            - sum(sp.diff(h.trace(), xs[a], 2) for a in range(n))
        target = -sum(sp.diff(c, xs[j], 2) for j in range(n) if j != i)
        ok = sp.simplify(R - target) == 0
        if i == 0:
            out(f"   n = {n}: R[c e_i e_i] = -(sum_(j != i) d_j^2) c  for every i: {ok}")
out("   Fourier: R = k^2 (1 - khat_i^2) c_i(k). Births in several directions add up:")
out("   sum_j k^2 (1 - khat_j^2) c_j(k) = 16 pi G delta rho(k).")
out("\nB2. The empty newborn block as a source  [estimate]")
out("   delta rho / rho = -(fractional volume added). With 16 pi G rho ~ n(n-1) H^2, the curvature")
out("   the hole can pay for is ~ n(n-1) H^2 x (volume change), while the stretch needs ~ k^2 x")
out("   (volume change). Ratio ~ n(n-1) (H/k)^2: negligible below the Hubble length. Above it")
out("   (k < H) the condition lapses: there, uneven births are allowed and freeze into the")
out("   curvature ripples of Phase 10. Below it, uneven births must cancel among directions.")

# ---------------- C ----------------
def lattice_khat2(widths, kidx):
    """khat_j^2 with lattice momenta 2 sin(pi m / L)."""
    q = np.array([2 * np.sin(np.pi * m / L) for m, L in zip(kidx, widths)])
    q2 = q ** 2
    s = q2.sum()
    return q2 / s if s > 1e-12 else None


def uncancelled_share(widths, U, i, xi, rng):
    """Random Poisson births along i (a pattern on the directions across i, varying only
    along directions wider than xi); cancel each mode with births in U minus {i} by least
    squares. Return share of pattern power that stays."""
    D = len(widths)
    across = [r for r in range(D) if r != i and widths[r] > xi]
    if not across:
        return 0.0
    shape = [widths[r] for r in across]
    c = rng.exponential(1.0, size=shape)  # continuous, so no mode vanishes by a chance tie
    C = np.fft.fftn(c)
    tot = 0.0
    bad = 0.0
    for idx in itertools.product(*[range(L) for L in shape]):
        if all(m == 0 for m in idx):
            continue
        full = [0] * D
        for r, m in zip(across, idx):
            full[r] = m
        kh2 = lattice_khat2(widths, full)
        a = abs(C[idx]) ** 2
        tot += a
        coeff = [1 - kh2[j] for j in U if j != i]
        if not any(x > 1e-12 for x in coeff):
            bad += a     # nothing can cancel this mode
    return bad / tot if tot > 0 else 0.0


rng = np.random.default_rng(12)
out("\nC1. Uncancellable share of a random birth pattern along direction 0  [numerical]")
out("   widths                 birth-capable dirs  | uncancelled share | counting rule says")
cases = [
    ((8, 8, 3), (0,), 1), ((8, 8, 3), (0, 1), 1), ((8, 8, 3), (0, 2), 1), ((8, 8, 3), (0, 1, 2), 1),
    ((8, 8, 8, 3), (0, 1), 1), ((8, 8, 8, 3), (0, 1, 2), 1), ((8, 8, 8, 3), (0, 3), 1),
    ((12, 6, 3, 3, 3), (0, 1), 1), ((12, 6, 3, 3, 3), (0, 1, 3), 1), ((12, 6, 3, 3, 3), (0, 3), 1),
    ((12, 6, 3, 3, 3), (0, 3), 3), ((12, 1, 3, 3), (0, 1), 1),
]
for widths, U, xi in cases:
    sh = uncancelled_share(widths, U, 0, xi, rng)
    wound = np.array([0 if j in U else 1 for j in range(len(widths))])
    rule = noise_weight(np.array(widths, dtype=np.int64), wound, 0, float(xi), 1, 0, 0.0)
    out(f"   {str(widths):22s} {str(U):12s} xi={xi}   | {sh:8.4f}          | {'grows' if rule > 0 else 'blocked'}")

out("\nC2. Let it run wild: 600 random geometries drawn, over-large ones skipped (D = 3..6, widths 1..9, random birth-capable set,")
out("    xi = 1 or 2). Does 'uncancelled share = 0' agree with the counting rule?  [numerical]")
agree = 0
tot = 0
dis = []
shares_blocked = []
for trial in range(600):
    D = int(rng.integers(3, 7))
    widths = tuple(int(x) for x in rng.integers(1, 10, size=D))
    if np.prod(widths) > 6000:
        continue
    nU = int(rng.integers(1, D + 1))
    U = tuple(sorted(set([0] + list(rng.choice(np.arange(1, D), size=nU - 1, replace=False)))))
    xi = int(rng.integers(1, 3))
    sh = uncancelled_share(widths, U, 0, xi, rng)
    wound = np.array([0 if j in U else 1 for j in range(D)])
    rule = noise_weight(np.array(widths, dtype=np.int64), wound, 0, float(xi), 1, 0, 0.0)
    tot += 1
    if (sh < 1e-12) == (rule > 0):
        agree += 1
    else:
        dis.append((widths, U, xi, sh))
    if rule == 0:
        shares_blocked.append(sh)
out(f"   agree in {agree} of {tot} geometries; disagreements: {dis[:5]}")
sb = np.array(shares_blocked)
out(f"   when blocked, uncancelled share: median {np.median(sb):.4f}, min {sb.min():.5f}, max {sb.max():.3f}")
out("   (A small share means most of the pattern could be cancelled; the hard rule still forbids")
out("   the birth because the constraint is exact. The soft variant in 02 tests the other reading.)")
out("\nC3. What the rule says in words  [exact, follows from B]")
out("   For a pattern varying only along direction r, khat_r = 1, so every direction except r can")
out("   cancel it. So births along i can be random only if, for every direction r wider than one")
out("   birth's reach, a birth-capable direction other than i and r exists. With every direction")
out("   at least 2 blocks wide and reach 1 block: an unwound direction grows only while at least 3")
out("   directions are unwound. Lean: proofs/lean/GrowthLaw.lean (cancel_iff, rule_three).")
