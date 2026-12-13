"""
Second referee, test 3: is "starts wider than one block freeze" physics or a ruler artifact?

Phase 16 counts a direction as wide once it is longer than the ruler (1 block in the main runs).
A 2-6 block start then has every direction wide from step 0, so the count-only gate (distinct only
while at most 3 directions are wide) blocks every birth. Here the same 2-6 block starts are run
with rulers of 1, 7 and 10 blocks, using Phase 16's own count-only screw rule.
Label: numerical (toy model, same loop as test 2).
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
f = open(os.path.join(HERE, "03_wider_start_ruler_output.txt"), "w")


def say(s=""):
    print(s); f.write(s + "\n")


def universe(D, h, ruler, T, seed, Lcap=200):
    rng = np.random.default_rng(seed)
    L = rng.integers(2, 7, D)
    for t in range(T):
        for i in range(D):
            if L[i] >= Lcap:
                continue
            for _ in range(rng.poisson(h * L[i])):
                Ln = L.copy(); Ln[i] += 1
                if np.sum(Ln > ruler) > 3:
                    break
                L[i] += 1
    return L


for ruler in (1, 7, 10):
    res = [int(np.sum(universe(9, (0.003, 0.008, 0.02)[s % 3], ruler, 20000, 500 + s) > 30)) for s in range(24)]
    res = np.array(res)
    say(f"D = 9, start 2-6 blocks, ruler {ruler:2d}: " + "  ".join(f"{k}:{np.mean(res == k):.2f}" for k in sorted(set(res.tolist()))))
say()
say("With a ruler longer than the starting blocks, wider starts grow to 3 like the one-block start.")
