"""
03  Random blocks and moving particles: do particles get random kicks ("swerves")?

A particle on randomly scattered blocks has to step from block to block. Lorentz symmetry
means the next block can lie at any rapidity, so each step gives the particle a small random
change of velocity. Over many steps that is a slow random walk in momentum: the "swerves"
of Dowker, Henson and Sorkin (Mod. Phys. Lett. A 19, 1829, 2004). One free number, the
momentum diffusion constant k (units GeV^3), sets the size.

  A. Simulate a particle hopping on a 1+1 random sprinkling, with the hop length (in its own
     proper time) as the fork, and measure the velocity random walk.  [numerical]
  B. Turn it into k for a neutrino and compare with the published bound.  [estimate + published]
  C. Which hop length survives.  [estimate + model choice]
"""
import numpy as np
rng = np.random.default_rng(9)

print("A. Velocity random walk of a hopping particle on random blocks (1+1)  [numerical]")
print("   Rule: from its current block, the particle jumps to the block that keeps its velocity best")
print("   among blocks at proper time [tau, 2 tau] ahead (the most 'straight-ahead' block there).")
print("   Units: block density 1 per unit 2-volume, so the block size l = 1.")
def hop_walk(tau, steps, rng):
    eta = 0.0      # rapidity
    etas = []
    for _ in range(steps):
        # Poisson blocks in the future region between hyperbolae tau and 2tau, |eta'| < 3 around eta
        # volume element in (proper time T, rapidity e): T dT de
        area = 0.5*((2*tau)**2 - tau**2)*6.0
        n = rng.poisson(area)
        while n == 0:
            n = rng.poisson(area)
        T = np.sqrt(rng.uniform(tau**2, (2*tau)**2, n))
        e = rng.uniform(-3, 3, n)
        j = np.argmin(np.abs(e))      # most straight-ahead block
        eta += e[j]
        etas.append(eta)
    return np.array(etas)
results = []
for tau in (1.0, 3.0, 10.0, 30.0, 100.0):
    walks = np.array([hop_walk(tau, 200, rng) for _ in range(300)])
    var_per_step = walks[:, -1].var()/200
    mean_T = 1.5*tau
    D = var_per_step/mean_T          # rapidity diffusion per unit proper time (block units)
    results.append((tau, var_per_step, D))
    print(f"   hop tau = {tau:6.1f} l: rapidity kick per hop rms {np.sqrt(var_per_step):.2e}, diffusion D = {D:.2e} per l")
taus = np.array([r[0] for r in results]); Ds = np.array([r[2] for r in results])
p, c = np.polyfit(np.log(taus), np.log(Ds), 1)
print(f"   Fit D ~ tau^{p:.2f}. Expected in 1+1: kick ~ 1/(area of the hop region) ~ tau^-2,")
print("   so D ~ tau^-5. In 3+1 the same argument gives kick ~ (l/tau)^(4/3) per direction")
print("   and D ~ (l/tau)^(8/3) / tau  [estimate, same counting].")

print("\nB. Size for a neutrino and the published bound  [estimate + published]")
EP = 1.221e19          # GeV
lP = 1/EP              # GeV^-1
m_nu = 0.05e-9         # GeV, heaviest neutrino at least ~0.05 eV (oscillations)
bound = 1e-61          # GeV^3, Kaloper and Mattingly, PRD 74, 106001 (2006): relic neutrinos would heat up
print(f"   k = m^2 x (rapidity diffusion per unit time). Bound: k < {bound:.0e} GeV^3 (Kaloper-Mattingly 2006).")
def k_of(tau_hop, m=m_nu):
    D = (lP/tau_hop)**(8/3)/tau_hop
    return m**2*D
cases = [("every block (hop = 1 Planck time)", lP),
         ("hop = 1e10 Planck times", 1e10*lP),
         ("hop = the particle's own Compton time h/(m c^2)", 1/m_nu)]
for name, t in cases:
    k = k_of(t)
    verdict = "ruled out" if k > bound else "allowed"
    print(f"   {name:48s}: k ~ {k:.1e} GeV^3  -> {verdict} (by {np.log10(max(k/bound, bound/k)):.0f} orders)")
# smallest hop allowed
t = (m_nu**2*lP**(8/3)/bound)**(3/11)
print(f"   Hops must be at least {t/lP:.1e} Planck times = {t*6.58e-25:.1e} s apart for the neutrino bound.")
print(f"   The neutrino's own Compton time is {6.58e-25/m_nu:.1e} s.")

print("\nC. Reading  [model choice + estimate]")
print("   * A particle that steps block by block (Ali's 'neighbours only' picture taken literally)")
print("     swerves wildly: ruled out by ~60 orders. Phase 6 already found every random block links")
print("     to far-away blocks along its light cone, so 'nearest neighbour' steps are not physical.")
print("   * A particle that only 'checks in' with the blocks once per tick of its own internal clock")
print("     (its Compton time, the same clock as in Phase 4) passes the bound by tens of orders (B) and is")
print("     unmeasurable. The coarse-graining scale is a model choice that the data force to be")
print("     large; nothing in the grid fixes it, so swerves are not a sharp prediction.")
print("   * Same conclusion as causal set phenomenology (Philpott, Dowker, Sorkin, PRD 79, 124047, 2009;")
print("     Contaldi, Dowker, Philpott, CQG 27, 172001, 2010): photon swerves are bounded by the CMB")
print("     blackbody and polarization so tightly that no astrophysical effect is left to see.")
print("   Shared with causal sets; not unique to Ali's model.")
