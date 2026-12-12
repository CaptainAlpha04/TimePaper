"""
No big arrow, part B (2): the arrow as its own field, pushed by entropy.

Model choice: a unit timelike field A (its own degrees of freedom, like the old
aether) with a coupling lam * A_mu s^mu to the entropy current. For a small tilt
beta of A away from the entropy frame beta_f, in an expanding universe:
    beta'' + 3 H beta' + omega^2 (beta - beta_f) = 0,   omega^2 = lam s / M^2
Entropy density s falls as a^-3, so omega = omega0 a^(-3/2).
In e-folds N = ln a:
    beta_NN + (3 + dlnH/dN) beta_N + (omega/H)^2 (beta - beta_f) = 0
Background: flat LCDM, Omega_r = 9e-5, Omega_m = 0.31, Omega_L = 0.69.
Test: the entropy frame tilts +1 -> -1 at a = 1e-3, back to +1 at a = 0.5,
and to -1 at a = 3 (future). Does the field follow?
Labels: exact (scaling), numerical (integration), model choice (coupling).
"""
import numpy as np
from scipy.integrate import solve_ivp
Or, Om, OL = 9e-5, 0.31, 0.69
def E(a): return np.sqrt(Or/a**4 + Om/a**3 + OL)
def dlnE(a):
    return 0.5*(-4*Or/a**4 - 3*Om/a**3)/(E(a)**2)
switches = [(1e-3, -1.0), (0.5, 1.0), (3.0, -1.0)]
def beta_f(a):
    b = 1.0
    for a_s, v in switches:
        if a >= a_s: b = v
    return b
print("[exact] omega/H scaling: radiation era ~ a^(+1/2) (locks in), matter era ~ const,")
print("        dark-energy era ~ a^(-3/2) (lets go). Every coupling strength eventually lets go.\n")
print("omega0 (in H0)   omega/H at a=1e-4   1e-2      1         10    | mean tilt (ringing) over the stretch before each change; entropy frame wants +1, -1, +1, -1")
for w0 in [1e-2, 1.0, 1e2, 1e3]:
    def rhs(N, Y):
        a = np.exp(N); b, bN = Y
        r2 = (w0*a**-1.5/E(a))**2
        return [bN, -(3+dlnE(a))*bN - r2*(b-beta_f(a))]
    windows = [(np.log(3e-4), np.log(9.9e-4)), (np.log(0.15), np.log(0.49)),
               (np.log(1.5), np.log(2.95)), (np.log(6.0), np.log(10.0))]
    grid = np.concatenate([np.linspace(lo, hi, 400) for lo, hi in windows])
    sol = solve_ivp(rhs, [np.log(1e-6), np.log(10.0)], [1.0, 0.0], t_eval=grid,
                    method='DOP853', rtol=1e-7, atol=1e-9, max_step=min(0.01, 0.2/w0))
    ratios = [w0*a**-1.5/E(a) for a in [1e-4, 1e-2, 1, 10]]
    parts = []
    for i in range(4):
        seg = sol.y[0][i*400:(i+1)*400]
        parts.append(f"{seg.mean():+.2f} ({seg.std()*1.414:.2f})")
    print(f"  {w0:8.0e}        " + "  ".join(f"{r:8.1e}" for r in ratios) + "  | " + "   ".join(parts))
print()
print("Reading:")
print("  [numerical] strong push: on average the field copies the entropy frame, but every change of")
print("              the entropy frame leaves it ringing around the new frame (amplitude ~ the change, fading")
print("              only by Hubble friction). So it is rule (1) plus its own waves: on average a slaved copy")
print("              that predicts nothing the entropy current did not; the ringing is new, and is exactly the")
print("              aether's own spin-0/spin-1 waves.")
print("  [numerical] weak push: the field ignores entropy and keeps its starting tilt. That is the big")
print("              arrow again, with its own initial condition.")
print("  [numerical] in between: it lags and follows only part of the way.")
print("  [exact]     in the dark-energy era omega/H falls as a^-1.5, so every version ends as a frozen,")
print("              independent arrow: the big arrow comes back on its own.")
print("  [published] today's entropy in empty space is CMB photons + relic neutrinos, so a slaved field")
print("              rests in the CMB frame; the Sun moves ~370 km/s through it (Planck). That is a preferred")
print("              frame in the solar system: the PPN alpha1, alpha2 limits and the GW170817 limit apply")
print("              as for the old aether (RT4 tuning returns), plus a new force tied to entropy density")
print("              (inside matter the field would lock to the matter's frame instead, so it bends at every")
print("              surface: gradient energy at every planet and star, not yet bounded here).")
print("  [exact]     a dynamical vector field with a potential-set length is ghostly (RT1); with fixed length")
print("              it is the aether (RT4). Rule (2) inherits one of the two in every version.")
