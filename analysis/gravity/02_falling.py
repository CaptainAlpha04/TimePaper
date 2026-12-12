"""
02  Does falling come out by itself when blocks near energy count slower?

Nothing here says "there is a force". Every kind of content simply runs on the
local block count: a block whose count runs at rate N steps its content N times as
often as a far block. Content uses Ali's reversible rule (next = F(now) - previous).
Then we watch where things go.

Units: c = 1, hbar = 1. One space dimension (enough for falling; the 3D shape of N
comes from script 01). N(x) = 1 + g x is a uniform field: "down" is -x.

Matter types tested:
  * a lump of a free massive field, masses 1, 2, 4, 8
  * two bound lumps (sine-Gordon breathers), one weakly bound, one whose mass is
    69% binding energy
  * the same lump with block spacing changed too (A = 1/N), to see what spacing adds
"""
import numpy as np

g = 1e-3


def run(kind, m=1.0, omega=0.5, spacing=False, T=300.0, L=400.0):
    dx = min(0.25, 0.25/m)
    dt = 0.4*dx
    x = np.arange(-L/2, L/2, dx)
    N = 1 + g*x
    A = 1/N if spacing else np.ones_like(x)
    c = N/A
    ch = 0.5*(c[1:] + c[:-1])                  # c at half points
    if kind == "lump":
        sig = 20.0
        env = np.exp(-x**2/(2*sig**2))
        w = m*N                                # local frequency
        phi = env.copy()
        prev = env*np.cos(w*dt)
        pot = lambda f: N**2*m**2*f
        dens = lambda f, ft, fx: 0.5*(ft**2/c + c*fx**2 + N*A*m**2*f**2)
    else:
        kap = np.sqrt(1 - omega**2)
        phi = np.zeros_like(x)
        vel = 4*kap/np.cosh(kap*x)
        prev = phi - dt*vel
        pot = lambda f: N**2*np.sin(f)
        dens = lambda f, ft, fx: (0.5*(ft**2/c + c*fx**2) + N*A*(1 - np.cos(f)))
    def lap(f):
        out = np.zeros_like(f)
        flux = ch*(f[1:] - f[:-1])/dx
        out[1:-1] = c[1:-1]*(flux[1:] - flux[:-1])/dx
        return out
    steps = int(T/dt)
    ts, xs = [], []
    for k in range(steps + 1):
        if k % int(10/dt) == 0:
            ft = (phi - prev)/dt
            fx = np.gradient(phi, dx)
            e = dens(phi, ft, fx)
            ts.append(k*dt); xs.append(np.sum(x*e)/np.sum(e))
        nxt = 2*phi - prev + dt**2*(lap(phi) - pot(phi))
        prev, phi = phi, nxt
    ts, xs = np.array(ts), np.array(xs)
    # acceleration at the start: fit x(t) with a quartic (averages the internal wobble)
    a = 2*np.polyfit(ts, xs, 4)[2]
    return ts, xs, a


def rindler(t, x0=0.0):
    return (1/g + x0)/np.cosh(g*t) - 1/g


print("A. A lump at rest, clocks slower toward -x (N = 1 + g x, g = 1e-3)")
print("   Exact answer for this N with plain spacing: flat spacetime seen by an accelerated")
print("   observer, x(t) = (1/g)/cosh(g t) - 1/g, starting acceleration -g.  [exact]\n")
for m in [1, 2, 4, 8]:
    ts, xs, a = run("lump", m=m)
    dev = np.max(np.abs(xs - rindler(ts)))
    print(f"   mass {m}: fell {-xs[-1]:.2f} blocks in t = 300; starting acceleration {a:.5f} (exact -0.00100); "
          f"largest gap from the exact path {dev:.3f}  [numerical]")

print("\nB. Bound objects: two kinks held together (sine-Gordon breathers)")
for om in [0.3, 0.95]:
    kap = np.sqrt(1 - om**2)
    M = 16*kap
    ts, xs, a = run("breather", omega=om)
    print(f"   omega {om}: mass {M:.2f} vs 16 for the parts, binding = {100*(1-M/16):.0f}% of the parts; "
          f"starting acceleration {a:.5f}  [numerical]")
print("   Weakly and strongly bound objects fall alike: binding energy falls like any other energy.")

print("\nC. The same slow lump with block spacing changed as well (A = 1/N)")
for m in [1, 4]:
    ts, xs, a = run("lump", m=m, spacing=True)
    print(f"   mass {m}: starting acceleration {a:.5f}  [numerical]")
print("   Spacing does not change how slow matter starts to fall: everyday falling is a clock-rate")
print("   (time) effect. Spacing only relabels distances (the paths differ later because 'one block'")
print("   is a different length) and adds to the pull on fast things like light, at order v^2/c^2.")
print("   [numerical + exact]")

print("\nD. Why everything falls alike, in this model")
print("   Every kind of content steps on the same block counts, so N enters every equation the")
print("   same way and no material can 'opt out'. This is the equivalence principle for falling")
print("   (universal coupling to one metric). It holds by construction, not by luck.  [exact]")
print("   Each lump drifts toward slower clocks with a = -c^2 d(ln N)/dx; with N = exp(-U),")
print("   a = -c^2 dU/dx = -GM/r^2 using the shape from script 01.  [exact + numerical]")

print("\nE. Clock rates against measurements")
print("   Model: a clock's rate is its block's count rate, N = exp(-U) = 1 - GM/(r c^2) + ...")
print("   so clocks at heights differing by h differ by g h / c^2, with nothing to tune.  [exact]")
c0, gE = 2.998e8, 9.81
rows = [
    ("Pound-Rebka, 22.5 m tower (1960)", gE*22.5/c0**2, "agrees to ~1% (Pound-Snider 1965)"),
    ("Chou et al., 33 cm (Science 329, 1630, 2010)", gE*0.33/c0**2, "measured (4.1 +- 1.6)e-17"),
    ("Gravity Probe A rocket (Vessot 1980)", None, "agrees to 1.4e-4"),
    ("Galileo 5 and 6 (PRL 121, 231101 and 231102, 2018)", None, "deviation (0.19 +- 2.48)e-5 and (4.5 +- 3.1)e-5"),
]
for name, pred, meas in rows:
    p = f"model {pred:.2e}" if pred else "model: no deviation"
    print(f"   {name}: {p}; {meas}  [published]")
print("   Clock slowing is the rule itself, so it matches all of these at first order.")
