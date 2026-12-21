"""
05  Must a "3 blocks around every edge" space be the 3-sphere?   (third review)

Phase 18 B2 always got the 3-sphere (the 8-cube surface of a 4D cube). But the tesseract's surface
glued to its own opposite (antipodal map) is a closed space of 4 cubes in which every edge still
has exactly 3 blocks around it: real projective space RP3. Built here as a face gluing and checked
with the same vertex-link and homology code. If it passes, "curvature 3 always gives S3" is a
property of how the zipper grows (it only ever extends, never identifies far blocks), not of the
rule itself. Labels: exact (construction), checked numerically.
"""
import os, sys, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "topology")); sys.path.insert(0, os.path.join(HERE, "..", "align"))
from slots import Glued
from cubes import FACES
from atools import Tee


def build(antipodal):
    facets = [(i, s) for i in range(4) for s in ((1,) if antipodal else (1, -1))]
    index = {f: k for k, f in enumerate(facets)}

    def corner_point(f, j):
        i, s = f
        others = [a for a in range(4) if a != i]
        p = np.zeros(4); p[i] = s
        for b, a in enumerate(others):
            p[a] = 1 if (j >> b) & 1 else -1
        return p

    def locate(v, g):
        """Corner index of point v in facet g."""
        i, s = g
        assert v[i] == s
        others = [a for a in range(4) if a != i]
        return g, sum((1 << b) for b, a in enumerate(others) if v[a] > 0)

    X = Glued(len(facets))
    done = set()
    for f in facets:
        for face in range(6):
            if (index[f], face) in done:
                continue
            ca = FACES[face]
            pts = [corner_point(f, j) for j in ca]
            # the neighbouring facet across this face: the face lies at x_a = +-1 for some a != i
            ax, side = divmod(face, 2)
            a = [x for x in range(4) if x != f[0]][ax]
            sa = 1 if side == 1 else -1
            g = (a, sa)
            img = []
            for p in pts:
                if antipodal and sa == -1:
                    p = -p
                    g = (a, 1)
                img.append(p)
            gi = index[g]
            locs = [locate(p, g) for p in img]
            # find which face of g holds these 4 corners
            js = [l[1] for l in locs]
            for face2 in range(6):
                if set(FACES[face2]) == set(js):
                    break
            mapping = [FACES[face2].index(j) for j in js]
            if (gi, face2) == (index[f], face):
                raise ValueError("face glued to itself")
            X.glue((index[f], face), (gi, face2), mapping)
            done.add((index[f], face)); done.add((gi, face2))
    return X


out = Tee(os.path.join(HERE, "05_curvature3_other_shapes_output.txt"))
for name, anti in (("tesseract surface (S3), 8 cubes", False), ("tesseract surface / antipodal (RP3), 4 cubes", True)):
    X = build(anti)
    r = X.analyse()
    deg = {}
    for e in range(12 * X.n):
        root = X.edge.find(e)[0]
        deg[root] = deg.get(root, 0) + 1
    out(f"{name}: closed {r['closed']}, manifold {r['manifold']}, orientable {r['orientable']}, "
        f"Betti over Z2 {r['betti']}, blocks around every edge {sorted(set(deg.values()))}")
out("RP3 has Betti numbers (1, 1, 1, 1) over Z2, S3 has (1, 0, 0, 1): both obey the curvature-3 rule.")
