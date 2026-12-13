"""
Second referee, test 1: is the Phase 16 cap hidden in where the pole sits?

Phase 16 computes one gate value per (number of wide directions, is the thread's own direction
wide). It computes that value for ONE choice of which directions are wide: the lowest-numbered
ones. Under the "wide-first" rule the pole's other axes are moved onto whatever directions are
wide, so the pole always lies along the big directions. Under the "fixed" rule the pole sits on
coordinates 0, 1, 2, and the table was computed with wide = {1..nw} or {0..nw-1}, which happen to
be exactly the pole's coordinates first.

Here the pole sits on fixed coordinates {0,1,2} (thread on 0, twist plane on 1,2) and we ask,
for EVERY subset of wide directions in D = 5, whether its two states are still distinct (branch A,
rigid small directions). If the answer depends on which directions are wide, and not only on how
many, the gate table cannot represent the geometry, and the cap comes from the pole turning to lie
along the big directions (wide-first), not from the shape alone.
Label: numerical (orbit search from Phase 16, unchanged).
"""
import os, sys, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "shapes"))
import numpy as np
from stools import screw, states_distinct, Tee

out = Tee(os.path.join(HERE, "01_placement_hidden_choice_output.txt"))
D = 5
P = screw()
place = [0, 1, 2]
out("Screw on fixed coordinates {0,1,2} in D = 5, branch A. distinct = births allowed.")
out("  wide set          nw  distinct  (min distance)")
by_nw = {}
for nw in range(D + 1):
    for wide in itertools.combinations(range(D), nw):
        ok, val = states_distinct(P, D, list(wide), place, "A", restarts=150)
        by_nw.setdefault(nw, []).append(ok)
        out(f"  {str(set(wide)) if wide else '{}':16s}  {nw}   {str(ok):5s}    ({val:.1e})")
out()
out("Summary: share of wide sets with distinct states, by number of wide directions")
for nw, v in by_nw.items():
    out(f"  nw = {nw}: {sum(v)}/{len(v)}")
