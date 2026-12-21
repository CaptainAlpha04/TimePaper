"""Phase 18 Part B3: closing a tree of cubes by pairing faces, read with no assumption that the
result is a regular cell complex (one cube can be glued to itself into a 3-torus, so vertices and
edges are tracked as classes of corner slots and edge slots, not as pairs of vertex labels).

A face gluing pairs face slot A = (cube, face) with B, with a corner map. It identifies the 4 corner
slots and the 4 edge slots of A with those of B (edge slots with a direction, so an edge glued to
itself backwards is caught: its midpoint is then not a manifold point).

Checks:
* vertex links: each cube corner is a triangle; triangles are glued along the face gluings; each
  connected piece of the result is the link of one vertex. A closed 3-manifold needs every piece to
  be a 2-sphere (chi = 2) and no edge glued to itself backwards.
* Betti numbers over Z2 from the cell complex (vertices = link pieces, edges = edge-slot classes,
  faces = face pairs, cubes).
* orientable: cube orientations agreeing across every gluing (sign stored at gluing time).
"""
import numpy as np
from cubes import FACES, EDGES, FACE_EDGES, rank2


class UF:
    def __init__(self, n=0):
        self.p = list(range(n)); self.par = [0] * n          # parity relative to parent

    def add(self):
        self.p.append(len(self.p)); self.par.append(0); return len(self.p) - 1

    def find(self, x):
        if self.p[x] == x:
            return x, 0
        r, q = self.find(self.p[x])
        self.par[x] ^= q
        self.p[x] = r
        return r, self.par[x]

    def union(self, a, b, rel=0):
        """Identify a and b with relative parity rel. Returns False if this contradicts an
        earlier identification (a class glued to itself with the opposite parity)."""
        (ra, pa), (rb, pb) = self.find(a), self.find(b)
        if ra == rb:
            return (pa ^ pb) == rel
        self.p[rb] = ra
        self.par[rb] = pa ^ pb ^ rel
        return True


class Glued:
    def __init__(self, ncubes):
        self.n = ncubes
        self.corner = UF(8 * ncubes)       # corner slots (c, j)
        self.edge = UF(12 * ncubes)        # edge slots (c, le), parity = direction
        self.pair = {}
        self.sign = {}                     # (A, B) -> +1 if orientation-coherent
        self.edge_flip = False

    def glue(self, A, B, mapping):
        (c1, f1), (c2, f2) = A, B
        ca, cb = FACES[f1], FACES[f2]
        self.pair[A] = (B, mapping)
        inv = [None] * 4
        for i in range(4):
            inv[mapping[i]] = i
        self.pair[B] = (A, inv)
        for i in range(4):
            self.corner.union(8 * c1 + ca[i], 8 * c2 + cb[mapping[i]])
        for i in range(4):
            p, q = ca[i], ca[(i + 1) % 4]
            P, Q = cb[mapping[i]], cb[mapping[(i + 1) % 4]]
            le1 = EDGES.index(tuple(sorted((p, q))))
            le2 = EDGES.index(tuple(sorted((P, Q))))
            d1 = 0 if p < q else 1
            d2 = 0 if P < Q else 1
            if not self.edge.union(12 * c1 + le1, 12 * c2 + le2, d1 ^ d2):
                self.edge_flip = True
        rev = mapping[1] == (mapping[0] - 1) % 4
        self.sign[(A, B)] = 1 if rev else -1

    # ------------------------------------------------------------------------------------------
    def links(self):
        """Vertex links as triangle complexes. Returns list of (V, E, F) per link piece."""
        n = self.n
        tri = UF(8 * n)                            # triangles (c, j) joined across face gluings
        lv = UF(8 * n * 3)                         # link vertices (c, j, axis)
        sides = 0
        for (c1, f1), ((c2, f2), mapping) in self.pair.items():
            if (c1, f1) > (c2, f2):
                continue
            ca, cb = FACES[f1], FACES[f2]
            for i in range(4):
                j1, j2 = ca[i], cb[mapping[i]]
                tri.union(8 * c1 + j1, 8 * c2 + j2)
                sides += 1
                # the two edges of face f1 at corner j1 go to the two edges of f2 at j2
                for nb in (ca[(i + 1) % 4], ca[(i - 1) % 4]):
                    a1 = (j1 ^ nb).bit_length() - 1
                    k = ca.index(nb)
                    nb2 = cb[mapping[k]]
                    a2 = (j2 ^ nb2).bit_length() - 1
                    lv.union(3 * (8 * c1 + j1) + a1, 3 * (8 * c2 + j2) + a2)
        comp = {}
        for t in range(8 * n):
            r, _ = tri.find(t)
            comp.setdefault(r, {"F": 0, "V": set()})
            comp[r]["F"] += 1
            for a in range(3):
                comp[r]["V"].add(lv.find(3 * t + a)[0])
        out = []
        for r, d in comp.items():
            F = d["F"]; E = 3 * F // 2; V = len(d["V"])
            out.append((V, E, F))
        return out, tri

    def analyse(self):
        closed = len(self.pair) == 6 * self.n
        links, tri = self.links()
        chis = [V - E + F for (V, E, F) in links]
        manifold = closed and not self.edge_flip and all(x == 2 for x in chis)
        # cells
        vclass = {}
        for t in range(8 * self.n):
            vclass[t] = tri.find(t)[0]
        Vs = sorted(set(vclass.values())); vi = {v: i for i, v in enumerate(Vs)}
        Es = sorted({self.edge.find(e)[0] for e in range(12 * self.n)}); ei = {e: i for i, e in enumerate(Es)}
        d1 = {}
        for e in range(12 * self.n):
            r = self.edge.find(e)[0]
            if r in d1:
                continue
            c, le = divmod(e, 12)
            a, b = EDGES[le]
            d1[r] = (1 << vi[vclass[8 * c + a]]) ^ (1 << vi[vclass[8 * c + b]])
        faces, seen = [], set()
        for c in range(self.n):
            for f in range(6):
                if (c, f) in seen:
                    continue
                seen.add((c, f))
                if (c, f) in self.pair:
                    seen.add(self.pair[(c, f)][0])
                faces.append((c, f))
        fi = {}
        for i, (c, f) in enumerate(faces):
            fi[(c, f)] = i
            if (c, f) in self.pair:
                fi[self.pair[(c, f)][0]] = i
        d2 = []
        for (c, f) in faces:
            m = 0
            for le in FACE_EDGES[f]:
                m ^= 1 << ei[self.edge.find(12 * c + le)[0]]
            d2.append(m)
        d3 = []
        for c in range(self.n):
            m = 0
            for f in range(6):
                m ^= 1 << fi[(c, f)]
            d3.append(m)
        r1, r2, r3 = rank2(list(d1.values())), rank2(d2), rank2(d3)
        nV, nE, nF, nC = len(Vs), len(Es), len(faces), self.n
        betti = (nV - r1, nE - r1 - r2, nF - r2 - r3, nC - r3)
        return dict(closed=closed, manifold=manifold, edge_flip=self.edge_flip,
                    link_chis=sorted(chis), betti=betti, chi=nV - nE + nF - nC,
                    orientable=self.orientable(), vertices=nV)

    def orientable(self):
        sign = {}
        for c0 in range(self.n):
            if c0 in sign:
                continue
            sign[c0] = 1; st = [c0]
            while st:
                c = st.pop()
                for f in range(6):
                    if (c, f) not in self.pair:
                        continue
                    (c2, f2), _ = self.pair[(c, f)]
                    s = self.sign.get(((c, f), (c2, f2)), self.sign.get(((c2, f2), (c, f))))
                    want = sign[c] * s
                    if c2 in sign:
                        if sign[c2] != want:
                            return False
                    else:
                        sign[c2] = want; st.append(c2)
        return True
