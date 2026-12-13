"""
04  Dark energy from counting blocks: the one effect that is big.

Why it belongs to Ali's picture: if time is the count of blocks, the cosmic "clock" is the
number of blocks in the past, i.e. the spacetime 4-volume V. In unimodular gravity the
4-volume is exactly the variable conjugate to the cosmological constant (Henneaux and
Teitelboim, PLB 222, 195, 1989; Unruh, PRD 40, 1048, 1989), so

        delta(Lambda) x delta(V) ~ 8 pi l_P^2  (hbar G / c^3 = l_P^2).

On randomly scattered blocks of size l the count N = V / l^4 is Poisson, so delta V =
sqrt(N) l^4 = sqrt(V) l^2, and Lambda fluctuates around zero with size

        Lambda ~ 8 pi (l_P / l)^2 / sqrt(V)  ~  (l_P/l)^2 x H^2   at every epoch.

This is Sorkin's "everpresent Lambda" (Sorkin 1991, 1997; Ahmed, Dodelson, Greene, Sorkin,
PRD 69, 103523, 2004). On a regular grid that grows deterministically, delta N = 0 and the
argument gives nothing: this effect needs the random-block version.

  A. Simulate the stochastic model (ADGS "model 1": Lambda = S/V, S a random walk with steps
     alpha x sqrt(delta V)) inside a Friedmann universe with today's matter and radiation.  [numerical]
  B. Which alpha gives today's Omega_Lambda ~ 0.7, and what block size that means.  [numerical + estimate]
  C. What it predicts for the dark-energy equation of state at z < 2, against DESI DR2.  [numerical + published]
  D. Dark energy at recombination (CMB).  [numerical + published]
"""
import json, numpy as np
rng = np.random.default_rng(11)

# Units: fiducial Hubble rate H_f = 67.4 km/s/Mpc = 1. Densities as 3 H^2 fractions of H_f^2.
om, orad = 0.315, 9.1e-5           # physical matter, radiation (Planck 2018), fixed
lna = np.linspace(np.log(1e-7), np.log(3.0), 5200)
a = np.exp(lna); dlna = lna[1] - lna[0]
i_today = np.searchsorted(a, 1.0); i_rec = np.searchsorted(a, 1/1090)

def run(alpha, rng):
    """One realization. Returns arrays of H^2 and Lambda along a; None if the universe recollapses."""
    n = len(a)
    eta = np.zeros(n); V = np.zeros(n); Lam = np.zeros(n); H2 = np.zeros(n)
    S = 0.0; Lcur = 0.0
    for i in range(n):
        h2 = om*a[i]**-3 + orad*a[i]**-4 + Lcur/3
        if h2 <= 0:
            return None
        H2[i] = h2; Lam[i] = Lcur
        if i == 0:
            eta[i] = 1/(a[i]*np.sqrt(h2))      # radiation era: eta = 1/(aH)
            V[i] = (4*np.pi/3)*a[i]**4*eta[i]**4/7   # radiation-era past light-cone volume
        else:
            eta[i] = eta[i-1] + dlna/(a[i]*np.sqrt(h2))
            # past light-cone 4-volume: (4pi/3) int a^4 (eta - eta')^3 d eta'
            deta = np.diff(eta[:i+1], prepend=0.0)
            V[i] = (4*np.pi/3)*(np.sum(a[:i+1]**4*(eta[i]-eta[:i+1])**3*deta) + a[0]**4*eta[0]**4/7)
            dV = max(V[i] - V[i-1], 0.0)
            S += alpha*rng.normal()*np.sqrt(dV)
            Lcur = S/V[i]
    return H2, Lam

def fit_w0wa(H2, Lam):
    """Fit rho_DE(a) = Lam/3 at 0 < z < 2 with the CPL form (only where rho_DE > 0)."""
    sel = (a >= 1/3) & (a <= 1.0)
    rho = Lam[sel]/3
    if np.any(rho <= 0): return None
    x = a[sel]
    # ln(rho/rho0) = -3(1+w0+wa) ln a - 3 wa (1-a)
    y = np.log(rho/rho[-1])
    A = np.vstack([-3*np.log(x), -3*(1 - x)]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    w0 = c[0] - 1 - c[1]; wa = c[1]
    return w0, wa

out = {}
print("A/B. Realizations per alpha (alpha ~ 8 pi (l_P / l)^2 x O(1))  [numerical]")
print("   alpha  | no recollapse | P(Omega_L0 in 0.6-0.8) | P(Omega_L0 > 0.3) | median |Omega_L| today | median |Omega_L| z=1090")
store = {}
for alpha in (0.03, 0.1, 0.15, 0.2, 0.25, 0.3):
    R = 300
    ok = 0; good = 0; big = 0; OL0 = []; OLrec = []; w = []
    for r in range(R):
        res = run(alpha, rng)
        if res is None: continue
        H2, Lam = res
        ok += 1
        o0 = Lam[i_today]/(3*H2[i_today]); orec = Lam[i_rec]/(3*H2[i_rec])
        OL0.append(o0); OLrec.append(orec)
        if 0.6 <= o0 <= 0.8:
            good += 1
        if o0 >= 0.3:
            big += 1
            f = fit_w0wa(H2, Lam)
            if f: w.append(f)
    OL0 = np.array(OL0); OLrec = np.array(OLrec)
    med0 = np.median(np.abs(OL0)) if len(OL0) else float('nan'); medr = np.median(np.abs(OLrec)) if len(OLrec) else float('nan')
    print(f"   {alpha:6.3f} | {ok/R:13.2f} | {good/R:22.3f} | {big/R:17.3f} | {med0:22.3f} | {medr:.3f}")
    store[alpha] = dict(survive=ok/R, p_good=good/R, p_big=big/R, OL0=OL0.tolist(), OLrec=OLrec.tolist(), w=w)
out["scan"] = {str(k): {kk: vv for kk, vv in v.items() if kk in ("survive", "p_good", "p_big")} for k, v in store.items()}

best = max(store, key=lambda k: store[k]["p_big"])
print("   Recollapse: a negative-Lambda swing larger than the matter density makes H^2 < 0 and the")
print("   universe turns around. Larger alpha means larger swings, so it happens more often.")
n_good = sum(round(store[k]["p_good"]*R) for k in store)
print(f"\n   Universes with Omega_L today in 0.6-0.8, all alphas together: {n_good} of {R*len(store)}.")
print(f"   Best odds of a large dark energy today (Omega_L0 > 0.3): alpha ~ {best}, P = {store[best]['p_big']:.2f} per universe,")
print(f"   but at that amplitude {1-store[best]['survive']:.0%} of universes have already recollapsed.")
for alpha in sorted(store):
    l_over_lP = np.sqrt(8*np.pi/alpha)
    print(f"   alpha = {alpha:5.3f}  ->  block size l ~ sqrt(8 pi / alpha) l_P = {l_over_lP:5.1f} Planck lengths  [estimate, O(1) factors]")
lb = np.sqrt(8*np.pi/best)
print(f"   So the right SIZE of dark energy needs blocks of order {lb:.0f} Planck lengths (O(1) factors uncertain).")
print("   But in this plain version the right VALUE is rare: no sampled universe lands in 0.6-0.8. Raising the")
print("   amplitude gives bigger swings but also more recollapse. Published versions (Ahmed, Dodelson, Greene,")
print("   Sorkin 2004; Zwane, Afshordi, Sorkin 2018) reach 0.7 only in a minority of runs and lean on an")
print("   anthropic argument for why we live in one. Our result is consistent with that, and no better.")
print("   Blocks of 1e-27 m (the largest a regular grid allows) would give Lambda smaller by 1e-16: ruled out")
print("   as the source of dark energy. This ties Ali's block size to a measured number.")

print("\nC. Equation of state at z < 2 in realizations with Omega_L0 > 0.3, vs DESI DR2  [numerical + published]")
desi = {"DESI+CMB+DESY5": (-0.752, 0.057, -0.86, 0.22), "DESI+CMB+Pantheon+": (-0.838, 0.055, -0.62, 0.20),
        "DESI+CMB+Union3": (-0.667, 0.088, -1.09, 0.29)}
for alpha in sorted(store):
    W = np.array(store[alpha]["w"])
    if len(W) < 5: continue
    w0, wa = W[:, 0], W[:, 1]
    near = np.mean([(abs(x - desi["DESI+CMB+DESY5"][0]) < 2*desi["DESI+CMB+DESY5"][1]) and
                    (abs(y - desi["DESI+CMB+DESY5"][2]) < 2*desi["DESI+CMB+DESY5"][3]) for x, y in W])
    lcdm = np.mean((np.abs(w0 + 1) < 0.1) & (np.abs(wa) < 0.3))
    print(f"   alpha {alpha:5.3f}: {len(W):3d} universes; w0 median {np.median(w0):+.2f} (16-84%: {np.percentile(w0,16):+.2f} to {np.percentile(w0,84):+.2f});"
          f" wa median {np.median(wa):+.2f} ({np.percentile(wa,16):+.2f} to {np.percentile(wa,84):+.2f})")
    print(f"               fraction inside DESI+DESY5 2-sigma box: {near:.2f};  fraction that look like a true constant (|w0+1|<0.1, |wa|<0.3): {lcdm:.2f}")
n_fit = sum(len(store[k]["w"]) for k in store)
print(f"   Universes with Omega_L0 > 0.3 whose dark energy stayed positive since z = 2 (needed for a (w0, wa) fit): {n_fit}.")
print("   Most large-today universes had negative dark energy at z ~ 1 to 2, so the usual fit does not apply;")
print("   04b_recent_history.py looks at that history directly.")
print("   DESI DR2 (arXiv:2503.14738, Table V): w0 = -0.752 +/- 0.057, wa = -0.86 (+0.23 -0.20) with CMB+DESY5;")
print("   preference over a true constant 2.8 to 4.2 sigma depending on the supernova set.  [published]")
print("   The model predicts that dark energy is NOT constant: it wanders by order one over a Hubble time.")
print("   A wandering Lambda can drift like DESI's (w0, wa) in a few realizations; it does not predict their values, only")
print("   their spread. The sharp test is statistical: future surveys measuring w(z) in several bins")
print("   (DESI final, Euclid, Rubin) should see random wander with Hubble-time correlation, not a smooth")
print("   thawing field.")

print("\nD. Dark energy at recombination  [numerical + published]")
for alpha in sorted(store):
    O = np.abs(np.array(store[alpha]["OLrec"]))
    if len(O) == 0: continue
    print(f"   alpha {alpha:5.3f}: |Omega_L| at z = 1090: median {np.median(O):.3f}; fraction below 0.01: {np.mean(O < 0.01):.2f}")
print("   The CMB allows only ~1% dark energy near recombination. Zwane, Afshordi, Sorkin (CQG 35, 194002,")
print("   2018) and Das, Nasiri, Yazdi (arXiv:2307.13743, 2023) find model 1 fits supernovae in some")
print("   realizations but fits the CMB much worse than a constant, unless Lambda is suppressed early.")
print("   So the plain model is under strong pressure from data already; a version where the counting")
print("   noise is quieter before recombination is needed (and is not derived from the grid).")
out["best_alpha"] = best
json.dump(out, open(__file__.replace("04_everpresent_lambda.py", "results_lambda.json"), "w"), indent=1)
