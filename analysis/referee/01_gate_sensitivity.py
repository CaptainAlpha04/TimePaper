"""Referee check R1: does Phase 15's "exactly 3" come from the toy, or from the number written
into its handedness gate?

The handedness gate in analysis/flip/ftools.py (gate 8) allows a birth only if, after it, at most
2 wide directions besides the thread (or at most 2 in all if the thread is not wide). That is
"at most 3 wide directions", taken from the symmetry argument. Here the same toy is rerun with
the gate's cap replaced by K = 2..6 (everything else identical: D = 9, one-block start, Phase 13
floor, 16 universes per setting). If the final number of large directions follows K, the toy
only checks that the floor and the cap do not jam; it is not independent evidence for 3.
"""
import importlib.util, pathlib, sys
import numpy as np

SRC = pathlib.Path(__file__).resolve().parents[1] / "flip" / "ftools.py"
OUT = pathlib.Path(__file__).with_name("01_gate_sensitivity_output.txt")


def load_with_cap(K):
    text = SRC.read_text()
    old1 = "return 0 if nw - 1 > 2 else 1"
    old2 = "return 0 if nw > 2 else 1"
    assert old1 in text and old2 in text
    text = text.replace(old1, f"return 0 if nw - 1 > {K - 1} else 1")
    text = text.replace(old2, f"return 0 if nw > {K - 1} else 1")
    text = text.replace("@njit(cache=True)", "@njit(cache=False)")
    path = pathlib.Path("/tmp") / f"ftools_cap{K}.py"
    path.write_text(text)
    spec = importlib.util.spec_from_file_location(f"ftools_cap{K}", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


lines = []
def out(s=""):
    print(s, flush=True)
    lines.append(s)

out("R1. Handedness gate with its cap K changed (D = 9, one-block start, h = 0.008, 16 universes)")
out("K  share of final large-direction counts")
for K in (2, 3, 4, 5, 6):
    m = load_with_cap(K)
    res = []
    for s in range(16):
        L, t, t3 = m.universe(9, 0, 0.008, 8, 2, 1.0, 0, 0, 1.0, 1, 200, 60000, 97 * s + 11 + 63, 30)
        res.append(m.count_large(L))
    res = np.array(res)
    keys = sorted(set(res.tolist()))
    out(f"{K}  " + "  ".join(f"{k}:{np.mean(res == k):.2f}" for k in keys))
out()
out("Reading: the final count equals the cap K for every K >= 3 (and the floor blocks K = 2).")
out("So the toy's 48/48 is a check that floor and cap do not jam, not evidence for 3 by itself.")
OUT.write_text("\n".join(lines) + "\n")
