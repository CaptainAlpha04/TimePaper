"""Part B2 driver: growth with no background, free faces zipped shut by the edge rule."""
import numpy as np
from cubes import Complex, Degenerate


def grow_zip(kdraw, maxcubes, rng):
    X = Complex()
    X.kdraw = kdraw
    X.seed(rng)
    over = 0
    try:
        while X.free and len(X.cubes) < maxcubes:
            fl = list(X.free)
            c, f = fl[rng.integers(len(fl))]
            _, keys = X.attach(c, f, rng)
            queue = list(keys)
            while queue:
                k = queue.pop()
                if k not in X.edge_map:
                    continue
                n = len(X.edge_map[k])
                tgt = X.target.get(k)
                if tgt is None or n < tgt:
                    continue
                F = X.free_faces_at(k)
                if len(F) == 0:
                    if n > tgt:
                        over += 1
                    continue
                queue += X.close_edge(k, rng)
                for (cc, ff) in F:
                    for le in range(12):
                        try:
                            queue.append(X.ekey(cc, le))
                        except Degenerate:
                            raise
    except Degenerate as e:
        return X, "degenerate: " + str(e), over
    return X, ("closed" if not X.free else "still open"), over
