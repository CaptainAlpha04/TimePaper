"""Shared helpers for Phase 9a. Rulers come from analysis/dimensions/dimtools.py (Phase 8)."""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "dimensions"))
from dimtools import to_csr, mean_distance, hausdorff, spectral  # noqa: E402

def rulers(adj, snaps_md, rng):
    """adj: final network; snaps_md: list of (N, mean distance) at doubling sizes.
    Returns per-doubling size-ruler readings, ball reading, walk readings, verdict."""
    A = to_csr(adj)
    per = []
    for (n1, l1), (n2, l2) in zip(snaps_md[:-1], snaps_md[1:]):
        per.append(np.log(n2/n1)/np.log(l2/l1) if l2 > l1 else np.inf)
    ball = hausdorff(A, rng)[0]
    walk = spectral(A, rng)
    return per, ball, walk, verdict(per, ball, walk)

def verdict(per, ball, walk):
    p = np.array(per[-2:], float)
    if not np.all(np.isfinite(p)):
        return "no single dimension (small world)"
    drift = abs(p[-1] - p[0])/max(p.mean(), 1e-9)
    w = np.array([x for x in walk if np.isfinite(x)])
    agree = len(w) and abs(w[-1] - p.mean())/p.mean() < 0.3 and abs(ball - p.mean())/p.mean() < 0.3
    if drift < 0.15 and agree:
        return f"settles near {p.mean():.1f}"
    return "no single dimension"

def fmt(per, ball, walk):
    s = "/".join(f"{x:4.1f}" if np.isfinite(x) else " inf" for x in per)
    w = "/".join(f"{x:.2f}" if np.isfinite(x) else "nan" for x in walk)
    return f"size ruler {s}  ball {ball:4.2f}  walk {w}"

class Tee:
    """Print to screen and to the output file next to the script."""
    def __init__(self, path):
        self.f = open(path, "w")
    def __call__(self, *a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True); self.f.write(s + "\n"); self.f.flush()
