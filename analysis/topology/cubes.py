"""Phase 18 Part B tools: an abstract complex of cubes with no background space.

Each cube has 8 corners labelled by 3 bits (corner index a + 2b + 4c). Corners are vertex ids;
gluing identifies vertex ids (union-find). Face slot (cube, f) with f = 2 * axis + side. A face slot
is either free or paired with another face slot. Edges are keyed by their two (merged) end
vertices. Nothing here knows of any background space: "nearby" means nearby inside the complex.

Checks provided:
* closed: no free face slots
* manifold: every vertex link is a 2-sphere (connected, every link edge in 2 triangles, chi = 2)
  and no cube has two corners on the same vertex
* orientable: cubes can be given orientations that agree across every glued face
* Betti numbers over Z2 from the cell chain complex (vertices, edges, faces, cubes)
* fundamental group order for closed manifolds with b1 = 0 (2-skeleton presentation, coset
  enumeration in sympy), to tell the 3-sphere (order 1) from the Poincare space (order 120)
"""
import itertools
import numpy as np

EDGES = [(i, i ^ (1 << a)) for i in range(8) for a in range(3) if not i & (1 << a)]   # 12


def face_corners(f):
    """Corner indices of face f in outward cyclic order."""
    ax, s = divmod(f, 2)
    a1, a2 = [a for a in range(3) if a != ax]
    cyc = []
    for (u, v) in ((0, 0), (1, 0), (1, 1), (0, 1)):
        cyc.append((s << ax) | (u << a1) | (v << a2))
    perm_sign = 1 if (a1, a2, ax) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1
    if perm_sign * (1 if s == 1 else -1) < 0:
        cyc = cyc[::-1]
    return cyc


FACES = [face_corners(f) for f in range(6)]
FACE_EDGES = []
for f in range(6):
    cyc = FACES[f]
    es = []
    for t in range(4):
        p, q = sorted((cyc[t], cyc[(t + 1) % 4]))
        es.append(EDGES.index((p, q)))
    FACE_EDGES.append(es)
EDGE_FACES = [[f for f in range(6) if e in FACE_EDGES[f]] for e in range(12)]


class Degenerate(Exception):
    pass


class Complex:
    def __init__(self):
        self.parent = []
        self.cubes = []                 # list of 8 vertex ids
        self.pair = {}                  # (c, f) -> (c2, f2)
        self.free = set()
        self.edge_map = {}              # key -> list of (c, le)
        self.vinc = {}                  # root vertex -> set of (c, le)
        self.target = {}                # key -> k (blocks allowed around this edge)
        self.kdraw = None               # callable rng -> k, or None

    # union-find ------------------------------------------------------------------------------
    def newv(self):
        self.parent.append(len(self.parent))
        return len(self.parent) - 1

    def find(self, v):
        p = self.parent
        while p[v] != v:
            p[v] = p[p[v]]
            v = p[v]
        return v

    def ekey(self, c, le):
        a, b = EDGES[le]
        u, w = self.find(self.cubes[c][a]), self.find(self.cubes[c][b])
        if u == w:
            raise Degenerate("edge collapsed")
        return (u, w) if u < w else (w, u)

    def _add_edge(self, c, le, rng):
        k = self.ekey(c, le)
        lst = self.edge_map.setdefault(k, [])
        if not lst and self.kdraw is not None and k not in self.target:
            self.target[k] = self.kdraw(rng)
        lst.append((c, le))
        for v in k:
            self.vinc.setdefault(v, set()).add((c, le))
        return k

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return []
        inc = self.vinc.pop(rb, set()) | set()
        old = {}
        for (c, le) in inc:
            k = self.ekey(c, le)
            old.setdefault(k, []).append((c, le))
        tgt = {}
        for k, items in old.items():
            lst = self.edge_map.get(k, [])
            for it in items:
                lst.remove(it)
            if not lst:
                self.edge_map.pop(k, None)
                if k in self.target:
                    tgt[k] = self.target.pop(k)
            # the other endpoint's incidence keeps the item; it is re-keyed below
        self.parent[rb] = ra
        touched = set()
        for k, items in old.items():
            for (c, le) in items:
                nk = self.ekey(c, le)            # may raise Degenerate (edge between a and b)
                lst = self.edge_map.setdefault(nk, [])
                if nk not in self.target:
                    self.target[nk] = tgt.get(k, self.target.get(nk))
                    if self.target[nk] is None:
                        self.target.pop(nk)
                lst.append((c, le))
                touched.add(nk)
        self.vinc.setdefault(ra, set()).update(inc)
        return list(touched)

    # building --------------------------------------------------------------------------------
    def seed(self, rng):
        vs = [self.newv() for _ in range(8)]
        self.cubes.append(vs)
        for f in range(6):
            self.free.add((0, f))
        for le in range(12):
            self._add_edge(0, le, rng)

    def attach(self, c, f, rng):
        """New cube across free face (c, f), placed like the next cube of a straight grid."""
        ax, s = divmod(f, 2)
        old = self.cubes[c]
        new = []
        for j in range(8):
            if ((j >> ax) & 1) == 1 - s:
                new.append(self.find(old[j ^ (1 << ax)]))
            else:
                new.append(self.newv())
        c2 = len(self.cubes)
        self.cubes.append(new)
        f2 = 2 * ax + (1 - s)
        self.free.discard((c, f))
        self.pair[(c, f)] = (c2, f2)
        self.pair[(c2, f2)] = (c, f)
        for g in range(6):
            if g != f2:
                self.free.add((c2, g))
        keys = [self._add_edge(c2, le, rng) for le in range(12)]
        return c2, keys

    def free_faces_at(self, k):
        out = []
        for (c, le) in self.edge_map.get(k, []):
            for f in EDGE_FACES[le]:
                if (c, f) in self.free:
                    out.append((c, f))
        return out

    def face_cycle(self, c, f):
        return [self.find(self.cubes[c][j]) for j in FACES[f]]

    def glue(self, A, B, mapping):
        """Pair free faces A and B; mapping[i] = position in B's cycle matched to A's i-th corner."""
        ca, cb = self.face_cycle(*A), self.face_cycle(*B)
        self.free.discard(A); self.free.discard(B)
        self.pair[A] = B; self.pair[B] = A
        touched = []
        for i in range(4):
            touched += self.union(ca[i], cb[mapping[i]])
        return touched

    def chains_at(self, k):
        """Cubes around edge k grouped into chains (consecutive cubes glued across a face that
        contains k). Returns a list of (end face, end face) pairs: the free faces at each end."""
        items = self.edge_map.get(k, [])
        faces = {}
        for (c, le) in items:
            faces[(c, le)] = [(c, f) for f in EDGE_FACES[le]]
        owner = {}
        for it, fs in faces.items():
            for fc in fs:
                owner[fc] = it
        seen, out = set(), []
        for it in items:
            if it in seen:
                continue
            comp, st = [], [it]
            seen.add(it)
            while st:
                x = st.pop(); comp.append(x)
                for fc in faces[x]:
                    if fc in self.pair and self.pair[fc] in owner:
                        y = owner[self.pair[fc]]
                        if y not in seen:
                            seen.add(y); st.append(y)
            ends = [fc for x in comp for fc in faces[x] if fc in self.free]
            if len(ends) == 2:
                out.append(tuple(ends))
            elif len(ends) != 0:
                raise Degenerate("chain with %d free ends" % len(ends))
        return out

    def close_edge(self, k, rng):
        """Join every chain of cubes around edge k into one ring (random order when there is more
        than one chain: with no background nothing says which sheet is next to which)."""
        ch = self.chains_at(k)
        if not ch:
            return []
        order = list(rng.permutation(len(ch)))
        ch = [ch[i] if rng.random() < 0.5 else ch[i][::-1] for i in order]
        touched = []
        for t in range(len(ch)):
            A = ch[t][1]
            B = ch[(t + 1) % len(ch)][0]
            touched += self.zip_pair(A, B, k)
        return touched

    def zip_edge(self, k):
        F = self.free_faces_at(k)
        if len(F) != 2:
            raise Degenerate(f"{len(F)} free faces at an edge")
        return self.zip_pair(F[0], F[1], k)

    def zip_pair(self, A, B, k):
        """Glue free faces A and B, which both contain edge k, folding one onto the other."""
        ca, cb = self.face_cycle(*A), self.face_cycle(*B)
        u, w = self.find(k[0]), self.find(k[1])
        if u == w or u not in ca or w not in ca or u not in cb or w not in cb:
            raise Degenerate("sheets at an edge no longer share it")
        ia_u, ia_w = ca.index(u), ca.index(w)
        ib_u, ib_w = cb.index(u), cb.index(w)
        # A's i-th corner goes to the corner of B at the same cyclic distance from u, walking away
        # from w in both faces
        da = 1 if (ia_u + 1) % 4 != ia_w else -1
        db = 1 if (ib_u + 1) % 4 != ib_w else -1
        mapping = [None] * 4
        for t in range(4):
            mapping[(ia_u + da * t) % 4] = (ib_u + db * t) % 4
        return self.glue(A, B, mapping)

    # checks ----------------------------------------------------------------------------------
    def closed(self):
        return not self.free

    def cells(self):
        V = sorted({self.find(v) for cu in self.cubes for v in cu})
        E = sorted({self.ekey(c, le) for c in range(len(self.cubes)) for le in range(12)})
        Fs, seen = [], set()
        for c in range(len(self.cubes)):
            for f in range(6):
                if (c, f) in seen:
                    continue
                seen.add((c, f))
                if (c, f) in self.pair:
                    seen.add(self.pair[(c, f)])
                Fs.append((c, f))
        return V, E, Fs

    def manifold(self):
        for cu in self.cubes:
            if len({self.find(v) for v in cu}) < 8:
                return False, "cube with two corners on one vertex"
        links = {}
        for c, cu in enumerate(self.cubes):
            for j in range(8):
                v = self.find(cu[j])
                tri = []
                for a in range(3):
                    p, q = sorted((j, j ^ (1 << a)))
                    tri.append(self.ekey(c, EDGES.index((p, q))))
                links.setdefault(v, []).append(tuple(sorted(tri)))
        bad = 0
        for v, tris in links.items():
            verts = {x for t in tris for x in t}
            ecount = {}
            for t in tris:
                for e in itertools.combinations(t, 2):
                    ecount[e] = ecount.get(e, 0) + 1
            if self.closed() and any(n != 2 for n in ecount.values()):
                return False, "vertex link is not a closed surface"
            if len(set(tris)) < len(tris):
                return False, "repeated triangle in a link"
            chi = len(verts) - len(ecount) + len(tris)
            # connectivity
            adj = {x: set() for x in verts}
            for (p, q) in ecount:
                adj[p].add(q); adj[q].add(p)
            start = next(iter(verts)); seen = {start}; st = [start]
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y); st.append(y)
            if len(seen) != len(verts):
                return False, "vertex link not connected"
            if self.closed() and chi != 2:
                bad += 1
        if bad:
            return False, f"{bad} vertex links are not spheres"
        return True, "ok"

    def orientable(self):
        sign = {}
        n = len(self.cubes)
        for c0 in range(n):
            if c0 in sign:
                continue
            sign[c0] = 1
            st = [c0]
            while st:
                c = st.pop()
                for f in range(6):
                    if (c, f) not in self.pair:
                        continue
                    c2, f2 = self.pair[(c, f)]
                    A, B = self.face_cycle(c, f), self.face_cycle(c2, f2)
                    i = B.index(A[0])
                    rel = 1 if B[(i - 1) % 4] == A[1] else -1   # opposite cycles: coherent
                    want = sign[c] * rel
                    if c2 in sign:
                        if sign[c2] != want:
                            return False
                    else:
                        sign[c2] = want
                        st.append(c2)
        return True

    def betti_z2(self):
        V, E, Fs = self.cells()
        vi = {v: i for i, v in enumerate(V)}
        ei = {e: i for i, e in enumerate(E)}
        fi = {}
        for i, (c, f) in enumerate(Fs):
            fi[(c, f)] = i
            if (c, f) in self.pair:
                fi[self.pair[(c, f)]] = i
        d1 = [(1 << vi[a]) | (1 << vi[b]) for (a, b) in E]
        d2 = []
        for (c, f) in Fs:
            m = 0
            for le in FACE_EDGES[f]:
                m ^= 1 << ei[self.ekey(c, le)]
            d2.append(m)
        d3 = []
        for c in range(len(self.cubes)):
            m = 0
            for f in range(6):
                m ^= 1 << fi[(c, f)]
            d3.append(m)
        r1, r2, r3 = rank2(d1), rank2(d2), rank2(d3)
        nV, nE, nF, nC = len(V), len(E), len(Fs), len(self.cubes)
        b = (nV - r1, nE - r1 - r2, nF - r2 - r3, nC - r3)
        return b, nV - nE + nF - nC

    def pi1_presentation(self):
        V, E, Fs = self.cells()
        adj = {v: [] for v in V}
        for (a, b) in E:
            adj[a].append(b); adj[b].append(a)
        tree = set(); seen = {V[0]}; st = [V[0]]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y); st.append(y); tree.add((min(x, y), max(x, y)))
        gens = [e for e in E if e not in tree]
        gi = {e: i for i, e in enumerate(gens)}
        rels = []
        for (c, f) in Fs:
            cyc = self.face_cycle(c, f)
            word = []
            for t in range(4):
                a, b = cyc[t], cyc[(t + 1) % 4]
                e = (min(a, b), max(a, b))
                if e in gi:
                    word.append((gi[e], 1 if a < b else -1))
            rels.append(word)
        return len(gens), rels


def rank2(rows):
    """Rank over GF(2) of rows given as int bitmasks."""
    basis = {}
    r = 0
    for x in rows:
        while x:
            h = x.bit_length() - 1
            if h in basis:
                x ^= basis[h]
            else:
                basis[h] = x
                r += 1
                break
    return r


def group_order(ngen, rels, timeout=60):
    """Order of the group <ngen generators | rels> by coset enumeration (sympy), stopped after
    `timeout` seconds (SIGALRM). Returns an int, or None if it did not finish."""
    import signal
    from sympy.combinatorics.free_groups import free_group
    from sympy.combinatorics.fp_groups import FpGroup
    if ngen == 0:
        return 1

    def stop(*a):
        raise TimeoutError

    F, *g = free_group(" ".join(f"x{i}" for i in range(ngen)))
    R = []
    for w in rels:
        if not w:
            continue
        el = F.identity
        for (i, s) in w:
            el = el * (g[i] ** s)
        R.append(el)
    old = signal.signal(signal.SIGALRM, stop)
    signal.alarm(timeout)
    try:
        G = FpGroup(F, R)
        try:
            from sympy.combinatorics.fp_groups import simplify_presentation
            G = simplify_presentation(G)
        except Exception:
            pass
        return int(G.order())
    except TimeoutError:
        return None
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old)
