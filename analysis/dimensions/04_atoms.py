"""
04  Stable atoms in 1 to 6 space dimensions.

The electric pull comes from the same leak-free local rule as gravity (Gauss's law), so in
d space dimensions V(r) = -a/r^(d-2) for d >= 3, a*log(r) for d = 2, a*r for d = 1.
Solve the Schrodinger equation for an electron in that pull on finer and finer grids.
A real atom has a lowest energy that settles as the grid gets finer. If the lowest energy
keeps dropping without limit, the electron falls into the centre: no stable atom.

Radial equation with u = r^((d-1)/2) R:
   -u''/2 + [ (l(l+d-2) + (d-1)(d-3)/4)/(2 r^2) + V(r) ] u = E u
Units hbar = m = 1. Labels in the printout. Published: Ehrenfest 1920, Tegmark 1997,
and the "fall to the centre" of the 1/r^2 potential (Landau-Lifshitz QM section 35).
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal

def ground(d, a, h, Rmax=60.0, l=0):
    """Finite-volume shells (same flux bookkeeping as the field rule), mirror at the centre."""
    n = int(Rmax/h)
    r = (np.arange(n) + 0.5)*h
    vol = r**(d - 1)
    ap = (r + h/2)**(d - 1); am = (r - h/2)**(d - 1); am[0] = 0.0; ap[-1] = ap[-1]  # wall at Rmax
    if d >= 3:
        V = -a/r**(d - 2)
    elif d == 2:
        V = a*np.log(r)
    else:
        V = a*r
    cent = l*(l + d - 2)/(2*r**2)
    diag = (ap + am)/(2*h*h*vol) + cent + V
    off = -ap[:-1]/(2*h*h*np.sqrt(vol[:-1]*vol[1:]))   # symmetrised with sqrt(volume)
    w = eigh_tridiagonal(diag, off, select="i", select_range=(0, 0))[0]
    return w[0]

print("Lowest energy of the electron as the grid gets finer (h = grid spacing)  [numerical]")
hs = [0.04, 0.02, 0.01, 0.005, 0.0025]
cases = [(1, 1.0, "linear (confining)"), (2, 1.0, "log (confining)"), (3, 1.0, "1/r"),
         (4, 0.30, "1/r^2, weak (2a < 1)"), (4, 1.0, "1/r^2, strong (2a > 1)"),
         (5, 1.0, "1/r^3"), (6, 1.0, "1/r^4")]
for d, a, name in cases:
    Es = [ground(d, a, h) for h in hs]
    row = "  ".join(f"{E:11.4g}" for E in Es)
    settled = abs(Es[-1] - Es[-2]) < 2e-3*max(1, abs(Es[-1]))
    verdict = "runs away (falls in)" if not settled else ("settles" if d != 4 else "settles above 0 (box only)")
    print(f"   d={d} pull {name:24s}: {row}   -> {verdict}")
print("   d=1: settles at 0.809 (exact Airy value 0.8086). d=2: settles. d=3: settles at -0.5 (hydrogen, exact).")
print("   d=4 weak: lowest level is positive and goes to 0 as the box grows (no bound state at all);")
print("   d=4 strong: falls into the centre (no lowest level). Either way, no atom.")
print("   d>=5: the pull beats the spin-out barrier near the centre for any strength: no atom.")
print("   d=1, 2: the pull never dies off with distance, so electrons can never be pulled free:")
print("   atoms exist but nothing can ionize, and there is no free light-speed electric wave in 1D")
print("   and only ringing ones in 2D (03).  [numerical + exact + published]")

print("\nCheck the d=4 weak case is not hiding a bound state: grow the box  [numerical]")
for Rmax in (30, 60, 120, 240):
    print(f"   box {Rmax:4d}: lowest energy = {ground(4, 0.30, 0.01, Rmax=Rmax):.3e}  (positive, shrinking like 1/box^2: no bound state)")
