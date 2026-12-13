"""
01  Counting ripples: when can time's tensor ripple, and how do we read that off the grid?

A. Graviton polarisations in n large space directions: (n + 1)(n - 2)/2, i.e. 0, 0, 2, 5, 9
   for n = 1..5 (exact, standard). The same number from a single wave: its polarisation lives
   in the n_T = n - 1 directions across it, where a symmetric traceless tensor has
   n_T (n_T + 1)/2 - 1 components (exact). This is the form the growth rule uses.
B. Compact directions: with n large and k compact directions, the (n+k)-direction graviton
   splits into the n-direction graviton, k photons (n - 1 states each) and k(k+1)/2 scalars
   (Kaluza-Klein, exact, published). So only large directions add ripple modes; compact ones
   add vectors and scalars. This is why the rule counts a direction as room only if it is at
   least a wavelength wide.
C. A third ruler with no direction labels at all: count edge lengths against vertices on a
   random triangulation (Regge calculus, where geometry is edge lengths). Edges minus
   (d + 1) x vertices, per vertex, with d read from the largest simplex. Surfaces give 0 in
   the limit (Euler: E = 3V - 3 chi, exact); 1D gives -1; 3D and 4D give positive numbers.
   The sign pattern matches A; the 3D value is larger than 2 because a Regge lattice carries
   extra lattice-scale modes (heuristic count, label estimate).
D. The upper side depends on the poles' own dimension. Two k-dimensional objects sweep
   (k + 1)-dimensional histories, which generically meet in n + 1 spacetime directions only if
   2(k + 1) >= n + 1. Lower side n >= 3; upper side n <= 2k + 1. Window: points none,
   threads exactly 3, membranes 3..5 (exact; Brandenberger and Vafa 1989; Alexander,
   Brandenberger and Easson 2000 for membranes). Ali's pole is a 1D thread: window {3}.

Labels as marked; Lean versions in proofs/lean/RippleSqueeze.lean.
"""
import numpy as np, os, sys
from scipy.spatial import Delaunay
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqtools import Tee

out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "01_ripple_counting_output.txt"))

out("A. Ripple modes by number of large space directions  [exact]")
out("   n | graviton modes (n+1)(n-2)/2 | across one wave: n_T(n_T+1)/2 - 1 with n_T = n-1")
for n in range(1, 8):
    g = (n + 1) * (n - 2) // 2 if n >= 2 else 0
    nT = n - 1
    tt = max(0, nT * (nT + 1) // 2 - 1)
    out(f"   {n} | {g:3d}                         | {tt:3d}")

out("\nB. Kaluza-Klein split: n large + k compact directions  [exact]")
ok = True
for n in range(2, 11):
    for k in range(0, 11):
        lhs = (n + k + 1) * (n + k - 2)
        rhs = (n + 1) * (n - 2) + 2 * k * (n - 1) + k * (k + 1)
        ok &= lhs == rhs
out(f"   (n+k+1)(n+k-2)/2 = (n+1)(n-2)/2 + k(n-1) + k(k+1)/2 for all n = 2..10, k = 0..10: {ok}")
out("   e.g. n = 3, k = 6 (9 directions, 3 large): 44 states = 2 ripple modes + 6 x 2 photon states + 21 scalars")

out("\nC. Regge count on random triangulations (no direction labels)  [numerical + exact for d = 2; heuristic]")
rng = np.random.default_rng(11)
for d, npts in ((1, 4000), (2, 6000), (3, 5000), (4, 2500)):
    vals = []
    for rep in range(3):
        if d == 1:
            V = npts; E = npts - 1
            vals.append((E - (d + 1) * V) / V); continue
        P = rng.random((npts, d))
        tri = Delaunay(P)
        simp = tri.simplices
        edges = set()
        for s in simp:
            for a in range(d + 1):
                for b in range(a + 1, d + 1):
                    i, j = s[a], s[b]
                    edges.add((min(i, j), max(i, j)))
        # interior vertices only (away from the box edge), counting each edge half to each end
        inner = np.all((P > 0.2) & (P < 0.8), axis=1)
        deg = np.zeros(npts)
        for i, j in edges:
            deg[i] += 1; deg[j] += 1
        e_per_v = deg[inner].mean() / 2
        dim_read = simp.shape[1] - 1
        vals.append(e_per_v - (dim_read + 1))
    out(f"   d = {d}: edges per vertex - (d + 1) = {np.mean(vals):+.2f}  (d read from largest simplex)")
out("   Closed surface: 3F = 2E and V - E + F = chi give E - 3V = -3 chi, so 0 per vertex as V grows (Lean: euler_surface)")

out("\nD. Window for 3 from both sides, by the poles' own dimension k  [exact]")
for k, name in ((0, "points"), (1, "threads (Ali's pole)"), (2, "membranes"), (3, "3-branes")):
    win = [n for n in range(1, 12) if (n + 1) * (n - 2) > 0 and 2 * (k + 1) >= n + 1]
    out(f"   k = {k} {name:22s}: upper side n <= {2 * k + 1}; window {win if win else 'empty'}")
out("   Random-walking points meet surely only for n <= 2 (Polya 1921): still empty.")
