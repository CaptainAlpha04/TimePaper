"""
Second referee, test 2: grow the Phase 16 toy universe with a gate that knows WHICH directions are
wide, for a pole that stays where it is.

Phase 16's growth runs (04_growth.py) look up one gate value per number of wide directions. That
value was computed for the lowest-numbered wide directions, with the pole's twist plane moved onto
the wide directions first ("wide-first"). Test 1 showed that, for a pole that stays on fixed
directions, the answer depends on which directions are wide, not just how many.

Here the pole (the Phase 16 screw: thread on direction 0, twist plane on 1 and 2) stays put and
the gate is recomputed from the actual set of wide directions with Phase 16's own orbit search
(branch A, rigid small directions). Everything else copies stools.universe with W = 0 (no wound
poles; with W = 0 its particle code does nothing): each step, each direction below the cap gets
Poisson(h * L) births, each birth checked against the gate. "Wide" = longer than the ruler.

For comparison the same loop is run with Phase 16's own count-only table (wide-first).
Label: numerical (toy model).
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "shapes"))
import numpy as np
from stools import screw, states_distinct, Tee

out = Tee(os.path.join(HERE, "02_fixed_pole_growth_output.txt"))
P = screw()
SHAPE_AXES = (0, 1, 2)
_cache = {}


def distinct(wide):
    """Exact-geometry gate for the pole fixed on directions 0,1,2. By symmetry the answer depends
    only on which of 0,1,2 are wide and whether any other direction is wide; each such case is
    computed once with the Phase 16 orbit search in 5 directions."""
    key = (tuple(c for c in SHAPE_AXES if c in wide), any(c not in SHAPE_AXES for c in wide))
    if key not in _cache:
        w = list(key[0]) + ([3] if key[1] else [])
        _cache[key] = states_distinct(P, 5, w, list(SHAPE_AXES), "A", restarts=150)[0]
    return _cache[key]


def wide_first_table(D):
    """Phase 16's own rule for the screw: distinct while nw <= 3 (its computed table)."""
    return lambda wide: len(wide) <= 3


def universe(D, h, gate, ruler, L0, T, seed, Lcap=200):
    rng = np.random.default_rng(seed)
    L = np.full(D, L0, dtype=np.int64) if L0 > 0 else rng.integers(2, 7, D)
    for t in range(T):
        for i in range(D):
            if L[i] >= Lcap:
                continue
            k = rng.poisson(h * L[i])
            for _ in range(k):
                Ln = L.copy(); Ln[i] += 1
                wide = frozenset(np.nonzero(Ln > ruler)[0].tolist())
                if not gate(wide):
                    break
                L[i] += 1
        if (L >= Lcap).all():
            break
    return L


def summarize(res):
    res = np.array(res)
    return "  ".join(f"{k}:{np.mean(res == k):.2f}" for k in sorted(set(res.tolist())))


for D in (5, 7, 9):
    for name, gate in (("Phase 16 count-only table", wide_first_table(D)), ("pole stays on 0,1,2", distinct)):
        res = []
        for s in range(24):
            h = (0.003, 0.008, 0.02)[s % 3]
            L = universe(D, h, gate, 1.0, 1, 20000, 1000 + s + 31 * D)
            res.append(int(np.sum(L > 30)))
        out(f"D = {D}, one-block start, {name:28s}: {summarize(res)}")
out()
out("Gate cases computed (pole axes that are wide, any other direction wide) -> births allowed:")
for k, v in sorted(_cache.items()):
    out(f"  {k}: {v}")
