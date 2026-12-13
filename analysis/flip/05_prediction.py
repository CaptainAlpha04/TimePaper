"""
05  What one flip per birth does to the early-universe prediction  (Phase 15, part E)

E1  [argument] The tilt link n_t = (2/p)(n_s - 1) of Phase 10 comes from the Poisson count of births
    (scalar ripples) and from H(t) (tensor ripples). A flip labels each birth with a handedness but
    changes neither the count of births nor H(t), so the link and its value (-0.023 for p = 3)
    are unchanged. The flip gate only forbids births along small directions.
E2  [estimate] If every flip emits exactly one ripple quantum at the block scale l, each comoving
    mode collects n quanta while its wavelength passes through l: births per block per e-fold are
    3 (p = 3), and a band of width w e-folds holds w / (pi^2 l^3) ripple modes per volume (two
    polarisations), while 3 w / l^3 quanta land in it. So n = 3 pi^2, independent of w. Tensor
    power is multiplied by (1 + 2n), the same at every scale: r goes up by that factor, n_t does
    not move, and Phase 10's block-size bound (800-3,000 Planck lengths) goes up by sqrt(1 + 2n).
E3  [Lean: net_bounded] No net circular polarisation from births (one quantum per pole at most).
E4  [exact, part B2] Only if one pole points the same way across the sky: a lopsided background,
    l = 2 and l = 4 multipoles 10/7 and 1/14 of the average. Many poles: isotropic.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ftools import Tee

out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "05_prediction_output.txt"))
out("E1. Tilt link n_t = (2/p)(n_s - 1): unchanged by the flips  [argument]")
ns = 0.9649
for p in (3, 4):
    out(f"    p = {p}: n_t = {2 / p * (ns - 1):+.4f}")
out("\nE2. Ripple quanta from flips: occupation per mode and the boost to r  [estimate]")
for w in (0.5, 1.0, 2.0):
    quanta = 3 * w            # per l^3
    modes_per_vol = w / np.pi ** 2  # per l^3: 2 polarisations x 4 pi k^3 w / (2 pi)^3 at k = 1/l
    n = quanta / modes_per_vol
    out(f"    band of {w} e-folds: n = {n:.1f} quanta per mode (3 pi^2 = {3*np.pi**2:.1f})")
boost = 1 + 6 * np.pi ** 2
out(f"    tensor power x (1 + 2n) = {boost:.0f}; r x {boost:.0f}; n_t unchanged")
out(f"    Phase 10 block-size bound 800-3,000 Planck lengths -> {800*np.sqrt(boost):,.0f}-{3000*np.sqrt(boost):,.0f}")
out("    Order of magnitude only: assumes exactly one quantum per flip, emitted within about an")
out("    e-fold of the block scale, and Phase 10's own order-one factors.")
out("\nE3. Net circular polarisation of birth ripples: at most one quantum per pole  [Lean: net_bounded]")
out("\nE4. One sky-wide pole: power along/across = 8, multipoles l=2: 10/7, l=4: 1/14  [exact, 02 B2]")
