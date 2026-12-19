"""
04  Why passive stretching cannot line the pole up in this model   [exact + numerical]

In the toy, every direction gets births at a rate proportional to its own length (h L_i). That is
a Yule process (Yule 1925; Kendall 1966): L_i(t) e^(-h t) settles to a random constant W_i (an
exponential variable for a one-block start). So the ratio of any two lengths stops changing once
the first few births are in: expansion does not get more lopsided with time. A pole carried by the
medium is turned by the ratios of the stretches, so it turns by a fixed amount set by early luck
and then stops turning. It never lines up with any set of directions unless the gate first makes
growth lopsided, and the gate only blocks births once the pole is already lined up.

A. [numerical] Ratios settle: for D = 9, no gate, the spread of log(L_i / L_j) over time.
B. [numerical] The pole's tilt out of the 3 largest directions over time, for stretch k = 1 and
   k = 10, no gate. k = 1 settles at an angle set by the length ratios; k = 10 gets close.
C. [numerical] With births that follow the pole, growth becomes lopsided and the tilt goes to 0.
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from atools import haar_frame, polar, Tee

out = Tee(os.path.join(HERE, "04_why_stretching_output.txt"))
D, h = 9, 0.008
CHECK = (100, 250, 400, 600, 800)


def run(k, follow, seed):
    rng = np.random.default_rng(seed)
    L = np.ones(D, dtype=np.int64)
    Q = haar_frame(D, rng, 3)
    B = Q.copy()
    t = 0.0
    rows = []
    nxt = 0
    while nxt < len(CHECK):
        rates = h * L * ((Q * Q).sum(1) if follow else 1.0)
        dt = rng.exponential(1 / rates.sum())
        while nxt < len(CHECK) and t + dt > CHECK[nxt]:
            top = np.argsort(L)[-3:]
            tilt = np.sqrt(max(0.0, 3 - (Q[top] ** 2).sum()) / 3)   # rms sine of the angle out of the top 3
            lr = np.log(L.astype(float))
            rows.append((np.sort(lr)[-3] - np.sort(lr)[-4], tilt))
            nxt += 1
        t += dt
        i = rng.choice(D, p=rates / rates.sum())
        B[i] *= ((L[i] + 1) / L[i]) ** k
        B /= np.abs(B).max()
        Q = polar(B)
        L[i] += 1
    return rows


for label, k, follow in (("stretch k = 1", 1.0, False), ("stretch k = 10", 10.0, False),
                         ("births follow the pole, k = 1", 1.0, True)):
    R = np.array([run(k, follow, s) for s in range(40)])   # (seeds, checks, 2)
    out(f"{label} (D = {D}, h = {h}, 40 universes, no gate):")
    for c, tt in enumerate(CHECK):
        gap = R[:, c, 0]
        tilt = R[:, c, 1]
        out(f"   time {tt:5d}: log(3rd largest / 4th largest) median {np.median(gap):.2f};"
            f"  tilt out of top 3 median {np.median(tilt):.3f}, share below 0.01: {np.mean(tilt < 0.01):.2f}")
    out()
out("Reading: with k = 1 the gap between the 3rd and 4th largest directions and the tilt both stop")
out("changing (Yule ratios settle), so the pole stays tilted by an amount fixed early on.")
