"""
01  Can smooth general relativity hold a 4th direction small?   (Phase 14, part A)

A1  Bianchi I (each direction its own expansion rate H_i), D = 3 + k space directions, powered by
    a fixed energy density rho (Phase 10's surviving dark-energy branch: births leak a tiny amount
    of energy, unimodular gravity turns it into a constant Lambda). Units 8 pi G = 1.
        constraint   theta^2 - sum H_i^2 = 2 rho            (theta = sum H_i)
        evolution    dH_i/dt = -theta H_i + 2 rho / (D - 1)  (Lambda: rho = -p)
    Start: 3 directions growing, k held at H = 0 (as if wound), constraint satisfied. Release
    them at t = 0. Do they open?  [exact closed form for the shear + numerical integration]
    Shear sigma_i = H_i - theta / D obeys d sigma_i / dt = -theta sigma_i exactly, so every
    difference between directions dies like 1 / volume. Published: cosmic no-hair (Wald 1983);
    the moduli problem of Kaluza-Klein and string theory.
A2  Fixed energy shared by m equally growing directions: H = sqrt(2 rho / (m (m - 1))), volume
    growth m H = sqrt(2 rho m / (m - 1)), which FALLS with m [exact; Lean vol_rate_falls]. So
    for a fixed energy, fewer directions grow the volume faster. A preference, not a stop: A1
    shows the dynamics goes to all directions anyway.
A3  With no energy at all (born-empty births and nothing else) the constraint reads
    sum_{i<j} H_i H_j = 0: at most one direction can grow without some other shrinking (Kasner).
    So growth in 3 directions needs an energy source, and that source then opens the rest (A1).
"""
import numpy as np, os, sys
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ctools import Tee

out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "01_smooth_gr_output.txt"))

out("A1. Release k held directions in a universe where 3 already grow  [exact shear law + numerical]")
out("   D   k | H held at t=0 -> t=2/H* -> t=5/H* | size gained by a held direction by t=10/H* (e-folds) | shear x volume, relative spread over 0..1/H*")
rho = 1.0
for k in (1, 2, 3, 6):
    D = 3 + k
    H0 = np.sqrt(2 * rho / 6.0)        # 3 equal growing directions satisfy the constraint
    Hs = np.sqrt(2 * rho / (D * (D - 1)))
    y0 = np.array([H0] * 3 + [0.0] * k + [0.0] * D)  # H_i, ln a_i

    def f(t, y):
        H = y[:D]
        th = H.sum()
        return np.concatenate([-th * H + 2 * rho / (D - 1), H])
    ts = np.array([0, 2 / Hs, 5 / Hs, 10 / Hs])
    sol = solve_ivp(f, (0, ts[-1]), y0, t_eval=ts, rtol=1e-10, atol=1e-12)
    Hh = sol.y[3, :]
    # shear x volume, checked over the first 1/H* (later the shear drops below solver precision)
    te = np.linspace(0, 1 / Hs, 6)
    s2 = solve_ivp(f, (0, te[-1]), y0, t_eval=te, rtol=1e-12, atol=1e-14)
    sig = s2.y[3, :] - s2.y[:D, :].sum(axis=0) / D
    inv = sig * np.exp(s2.y[D:, :].sum(axis=0))
    out(f"   {D:2d} {k:3d} | {Hh[0]/Hs:4.2f} -> {Hh[1]/Hs:4.2f} -> {Hh[2]/Hs:4.2f} (in units of the isotropic rate)"
        f" | {sol.y[D+3, -1]:6.2f} | {np.ptp(inv)/abs(inv[0]):.1e}")
out("   Every held direction opens as soon as it is released; shear x volume stays constant to")
out("   solver precision, so differences between directions fade like 1 / volume. Smooth GR has no")
out("   ceiling: something must actively hold small directions (published: moduli problem).")

out("\nA2. Fixed energy shared by m directions: volume growth rate m H relative to m = 3  [exact; Lean]")
for m in range(2, 9):
    out(f"   m = {m}: {np.sqrt(m / (m - 1)) / np.sqrt(1.5):5.3f}")
out("   Fewer directions grow faster for the same energy. With the floor (m >= 3) the fastest")
out("   allowed is m = 3. But A1 shows GR dynamics does not pick the fastest option: it isotropises.")

out("\nA3. No energy: Kasner. sum_(i<j) H_i H_j = 0 with all H_i >= 0 forces at most one nonzero H_i  [exact]")
out("   Each product H_i H_j is >= 0 and they add to 0, so all vanish: at most one H_i is nonzero [Lean kasner_one].")
