"""
03  The birth gate each pole shape implies, computed in a D-direction toy space  (Phase 16, part C)

The toy universe has D directions; at any moment nw of them are wide (longer than a birth's
reach) and the rest are small. The pole's thread sits on direction 0 (d0). For every (nw, whether
d0 is wide) the orbit search of part A decides whether the pole's two states are still distinct.
The gate allows a birth only if they stay distinct after it. Nothing in this script or in the
gate names a number of directions: each table is whatever the search returns.

Placement of the shape's other axes:
  wide-first: they lie along wide directions when there are any, then small ones;
  fixed:      they lie along fixed directions 1, 2, ... whatever their width.
Small-direction symmetry (see stools):
  A rigid (no mirror symmetry of the small space), B every small circle may be reflected.

Also computed: the charge route (Phase 15 A2 / part B2) as a table: once the wide directions can
carry ripples at all (ripple count from the transverse-traceless formula, > 0), a birth is allowed
only if a charged (turned) flip of the thread feeds at least one ripple shape there.

Output: a printed table per shape and setting, and gate_tables.npz for 04_growth.py.
Labels: tables are numerical (orbit search) or exact (linear algebra for the charge route).
"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "flip"))
from stools import SHAPES, generic_body, gate_table, Tee
from ftools import invariant_sources, shapes_fed, random_unit, n_tt

out = Tee(os.path.join(HERE, "03_gate_tables_output.txt"))
rng = np.random.default_rng(163)


def charge_table(D):
    T = np.zeros((D + 1, 2), dtype=np.int64)
    for nw in range(D + 1):
        for d0w in (0, 1):
            if (d0w and nw == 0) or (not d0w and nw == D):
                continue
            if n_tt(nw) == 0:
                T[nw, d0w] = 1  # no ripples possible yet: nothing to feed, birth is a seed
                continue
            fixed = (0,) if d0w else ()
            fed = 0
            for q in (1, 2):
                src = invariant_sources(nw, fixed=fixed, charge=q) if fixed else []
                if src:
                    fed = max(fed, max(shapes_fed(src, random_unit(nw, rng)) for _ in range(20)))
            T[nw, d0w] = 1 if fed > 0 else 0
    return T


def show(T, D):
    a = "".join(str(T[nw, 1]) if nw >= 1 else "-" for nw in range(D + 1))
    b = "".join(str(T[nw, 0]) if nw < D else "-" for nw in range(D + 1))
    return f"thread wide: {a}   thread small: {b}"


def max_allowed(T, D):
    """Largest nw reachable from nw = 0 by one-at-a-time births that stay allowed (either d0 state)."""
    reach = {(0, 0)}
    frontier = [(0, 0)]
    while frontier:
        nw, d = frontier.pop()
        for nxt in ((nw + 1, d), (nw + 1, 1)):
            if nxt[0] > D or (nxt[1] == 1 and d == 0 and False):
                continue
            if nxt[1] == 0 and nxt[0] == D:
                continue
            if nxt[1] == 1 and d == 0 and nxt[0] != nw + 1:
                continue
            if T[nxt[0], nxt[1]] and nxt not in reach:
                reach.add(nxt)
                frontier.append(nxt)
    return max(n for n, _ in reach)


tables = {}
out("Gate tables: digit nw (0..D) = 1 if a birth reaching nw wide directions keeps the states distinct")
for D in (5, 9, 12):
    out(f"\n=== D = {D} ===")
    shapes = dict(SHAPES)
    shapes.pop("flat ribbon")          # never distinct (part A)
    shapes.pop("twisted ribbon")       # same table as the screw (part A)
    shapes["generic body, span 5"] = lambda: generic_body(5)
    shapes["frame of every direction"] = lambda D=D: generic_body(D)
    for name, f in shapes.items():
        P = f()
        for branch in ("A", "B"):
            for rule in ("wide-first", "fixed"):
                if rule == "fixed" and branch == "B":
                    continue
                t0 = time.time()
                mf = 1 if (name.startswith("frame") and branch == "B") else None
                T, dist = gate_table(P, D, branch=branch, rule=rule, max_flips=mf)
                key = f"{name}|{branch}|{rule}|{D}"
                tables[key] = T
                out(f"{name:26s} {branch} {rule:10s} {show(T, D)}  max reachable nw = {max_allowed(T, D)}  ({time.time()-t0:.0f}s)")
    T = charge_table(D)
    tables[f"charge route|-|-|{D}"] = T
    out(f"{'charge route (turned thread)':26s} - {'-':10s} {show(T, D)}  max reachable nw = {max_allowed(T, D)}")

np.savez(os.path.join(HERE, "gate_tables.npz"), **{k.replace("|", "__").replace(" ", "_").replace(",", "").replace("(", "").replace(")", ""): v for k, v in tables.items()})
with open(os.path.join(HERE, "gate_tables_keys.txt"), "w") as fk:
    for k in tables:
        fk.write(k + "\n")
out("\nReading: in branch A every shape allows births up to its own span and no further (the frame of")
out("every direction never stops). In branch B, with any small circle reflectable, a shape that leaves")
out("any small direction unused is never distinct, so no birth is ever allowed.")
