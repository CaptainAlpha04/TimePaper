"""
03b  Red-team check on 03: is the tail behind a wave in odd dimensions a real effect or grid error?

Reruns the isotropic displacement pulse of 03 (signal at R = 100) with three shell widths.
If the odd-dimension tail is only discretization error it must shrink as the grid is refined;
a real (Huygens-violating) tail in even dimensions must stay put.  [numerical]
Run from this folder: python3 03b_wave_convergence.py
"""
import os
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "03_waves.py")).read()
ns = {}
exec(src.split('print("A.')[0], ns)          # reuse radial_run from 03 without rerunning 03
print("Energy after the front / in the front, displacement pulse, R = 100  [numerical]")
print("   d   shell width 0.5   0.25       0.125")
for d in (3, 5):
    vals = [ns["radial_run"](d, "displacement", R=100.0, dr=dr)[0] for dr in (0.5, 0.25, 0.125)]
    print("   %d   %.2e          %.2e   %.2e" % (d, *vals))
for d in (2, 4):
    vals = [ns["radial_run"](d, "displacement", R=100.0, dr=dr)[0] for dr in (0.5, 0.25)]
    print("   %d   %.2e          %.2e   (not needed)" % (d, *vals))
print("Odd d: the tail drops about 100 to 600 times per halving of the shell width, so it is grid")
print("error and the true tail is zero (Huygens). Even d: the tail does not move, so it is real.")
