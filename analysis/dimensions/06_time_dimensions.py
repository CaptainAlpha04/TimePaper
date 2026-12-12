"""
06  Why one time direction? Ali's rule has exactly one count per block.

Ali's model gives each block one whole-number count that only goes up. That is one time
dimension by construction. Here we check what happens if a rule had 0 or 2 time
directions, using the same wave rule as 03:

  0 time dims:  the rule becomes u_tt = -Laplacian(u) marched in one space direction
                (an elliptic equation used as if it were a clock). Tiny ripples blow up.
  1 time dim:   u_tt = Laplacian(u). Ripples of every size stay bounded.
  2 time dims:  u_t1t1 + u_t2t2 = Laplacian(u). March in t1 with t2 as an extra direction:
                ripples that vary faster in t2 than in space blow up.

Each Fourier ripple grows like exp(rate * t). Exact rate printed next to the measured one.
Published: Hadamard (1923) ill-posedness; Tegmark (1997) applies it to the number of time
dimensions. Labels in the printout.
"""
import numpy as np

def march(sign_t2, k_space, k_t2, steps=400, dt=0.01):
    # one Fourier mode: u'' = -(k_space^2) u * s_space + ... ; written as u'' = lam u
    lam = -k_space**2 + sign_t2*k_t2**2
    prev, now = 1e-12, 1e-12; peak = 1e-12
    for _ in range(steps):
        prev, now = now, 2*now - prev + dt*dt*lam*now     # Ali's rule: next = F(now) - previous
        peak = max(peak, abs(now))
    return np.log(peak/1e-12)/(steps*dt), lam

print("Growth rate of a ripple (positive = blows up)  [numerical vs exact]")
print("   case                      k_space  k_t2   measured  exact")
for name, s, ks, kt in [("1 time dim", 0, 4.0, 0.0), ("1 time dim", 0, 20.0, 0.0),
                        ("0 time dims (elliptic)", None, 4.0, 0.0), ("0 time dims (elliptic)", None, 20.0, 0.0),
                        ("2 time dims", +1, 4.0, 2.0), ("2 time dims", +1, 4.0, 8.0), ("2 time dims", +1, 4.0, 20.0)]:
    if s is None:      # elliptic: u'' = +k^2 u
        lam = ks**2; prev, now = 1e-12, 1e-12
        for _ in range(400):
            prev, now = now, 2*now - prev + 1e-4*lam*now
        meas = np.log(abs(now)/1e-12)/4.0
    else:
        meas, lam = march(s, ks, kt)
    exact = np.sqrt(lam) if lam > 0 else 0.0
    print(f"   {name:24s}  {ks:5.1f}   {kt:5.1f}   {meas:7.2f}   {exact:6.2f}")
print("   One time dimension: no ripple grows. Zero or two time dimensions: the finest ripples grow")
print("   fastest, without limit, so the present does not fix the future (no prediction possible).")
print("   Ali's 'one count per block, only +1' is exactly the one choice that works. It is a choice")
print("   built into the model, not derived from it.  [numerical + exact + published]")
