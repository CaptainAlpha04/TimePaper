"""
08  Order-of-magnitude checks: blocks, information, gravity, dark energy.  [estimates]
"""
import numpy as np
lP, tP = 1.616e-35, 5.39e-44
R = 4.4e26                         # radius of the observable universe, m
V = 4/3*np.pi*R**3
H0 = 2.2e-18                       # 1/s
print("A. One bit per block vs the holographic bound")
Nblocks = V/lP**3
Smax = np.pi*R**2/lP**2            # area/(4 lP^2), in units of k (nats)
print(f"   Planck-size blocks in the observable universe: {Nblocks:.1e}")
print(f"   Holographic bound (horizon area / 4): {Smax:.1e}")
print(f"   One free bit per block overshoots it by {Nblocks/Smax:.0e}")
amin = (V/Smax)**(1/3)
print(f"   For one free bit per block to fit, blocks must be at least {amin:.1e} m (about a proton's size)")
print(f"   but light-speed tests (script 02) need spacing below 1.3e-27 m. No spacing satisfies both,")
print(f"   so blocks cannot each carry their own free state (Cohen-Kaplan-Nelson, PRL 82, 4971, 1999,")
print(f"   make the same point for field theory). Broken for independent blocks.")

print("\nB. Gravity: clocks at different heights")
g, h, c = 9.81, 0.33, 2.998e8
rate = g*h/c**2
print(f"   Clocks 33 cm apart run at different rates by {rate:.1e} (measured: Chou et al., Science 329, 1630, 2010)")
d_blocks = h/lP
extra_per_s = rate/tP
t_max = d_blocks/extra_per_s
print(f"   With Planck blocks the lower clock falls behind by {extra_per_s:.1e} ticks per second.")
print(f"   On a fixed grid the gap can never exceed the distance in blocks ({d_blocks:.1e}) [Lean path_lag_bound].")
print(f"   That limit is reached after {t_max:.1e} s = {t_max/3.15e7:.1f} years. Clocks at different heights")
print(f"   have run apart for billions of years (Earth's core is younger than its crust by ~2.5 years,")
print(f"   Uggerhoj et al. 2016). So the grid itself must change where there is mass: gravity has to be")
print(f"   the grid's connections responding to energy. Not derived here; that is quantum gravity proper.")

print("\nC. Dark energy from counting blocks (random-blocks version)")
t_H = 1/H0
Vst = (t_H/tP)**4
lam_pred = 1/np.sqrt(Vst)
lam_obs = 1.1e-52*lP**2
print(f"   Sorkin's argument: the number of spacetime blocks fluctuates like sqrt(N), giving")
print(f"   Lambda ~ 1/sqrt(4-volume) = {lam_pred:.1e} in Planck units; observed {lam_obs:.1e}.")
print(f"   Same order, and Sorkin made this prediction before the 1998 discovery (published;")
print(f"   Ahmed, Dodelson, Greene, Sorkin, PRD 69, 103523, 2004). Detailed models are still being")
print(f"   tested against data. This comes from causal set theory, which the random-blocks version is.")

print("\nD. Blank blocks supplied by expansion (if blocks were Planck-size)")
print(f"   New blocks per second: 3 H V / lP^3 = {3*H0*V/lP**3:.1e}. Far more than any physical entropy budget")
print(f"   (3e104 k today, Egan-Lineweaver 2010), the same holographic overshoot as in A.")
