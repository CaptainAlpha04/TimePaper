"""
04b  Red team of 04 C: in the universes that end up with a large dark energy today, what did the
dark energy do over the last ten billion years (0 < z < 2)?

04 tried to fit the usual (w0, wa) form, which needs the dark energy density to stay positive.
It almost never could. This script counts why, using the same model, seed and amplitudes.
Labels: [numerical] unless marked.
"""
import json, os, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "04_everpresent_lambda.py")).read()
exec(src[src.index("import json, numpy"):src.index("out = {}")])    # same model, functions, seed 11

print("Universes with Omega_L today > 0.3: dark energy history at 0 < z < 2  [numerical]")
print("   alpha | large today | stayed positive | went negative | min Omega_L (median) | sign changes (median)")
res = {}
sel = (a >= 1/3) & (a <= 1.0)
for alpha in (0.1, 0.15, 0.2):
    big = pos = 0; mins = []; flips = []
    for r in range(300):
        out = run(alpha, rng)
        if out is None: continue
        H2, Lam = out
        o0 = Lam[i_today]/3/H2[i_today]
        if o0 < 0.3: continue
        big += 1
        OL = Lam[sel]/3/H2[sel]
        if np.all(OL > 0): pos += 1
        mins.append(OL.min())
        flips.append(int(np.sum(np.diff(np.sign(OL)) != 0)))
    res[alpha] = dict(big=big, pos=pos, min_med=float(np.median(mins)) if mins else None,
                      flips_med=float(np.median(flips)) if flips else None)
    if big:
        print(f"   {alpha:5.2f} | {big:11d} | {pos:15d} | {big-pos:13d} | {np.median(mins):20.2f} | {np.median(flips):.0f}")
print("""
   Reading: a large dark energy today usually arrived recently, as one upward swing of a random walk
   that sat near zero or below it a few billion years ago. So the model's typical signature is not a
   gently varying w(z) but a dark energy that was negative or near zero at z ~ 1 to 2.
   (The number of sign changes depends on the time step, since a random walk near zero crosses it
   many times; read it only as "it hovered around zero". The minimum value is the robust number.)
   Observations: the DESI DR2 extended analysis (Lodha et al., arXiv:2503.14743, 2025) finds binned
   and Gaussian-process reconstructions consistent with the smooth (w0, wa) form, with the evidence
   for change mainly at z < 0.3. They did not test a density that dips below zero at z ~ 1 to 2,
   so this is my reading, not their bound: such a dip is not what the data look like.  [published + estimate]
   So this is a real, falsifiable feature, and the typical realization already looks unlike the data;
   only the minority that stayed positive are candidates. It does not predict DESI's numbers.
""")
json.dump({str(k): v for k, v in res.items()}, open(os.path.join(here, "results_recent_history.json"), "w"), indent=1)
