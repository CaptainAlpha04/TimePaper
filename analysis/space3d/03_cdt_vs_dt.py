"""
03  Causal dynamical triangulations (CDT) against plain gluing (DT), in 1+1 dimensions.

Claim in the literature (Ambjorn, Jurkiewicz, Loll 1998-2005): gluing simplices into a
spacetime gives a sensible large-scale dimension only when a global time order is kept
(a foliation: every simplex sits between two time slices). Without it (Euclidean dynamical
triangulations, DT) the result is a fractal: Hausdorff dimension 4 in 2D, crumpled or
branched-polymer in 4D. With it, the emergent dimension equals the dimension of the
building blocks (2 in 1+1, 3 in 2+1, 4 in 3+1 in the 'de Sitter' phase).

Why this matters for Ali's model: the block counts already are a foliation. A block's count
is its time slice, and the light-speed rule (neighbours differ by at most one) is the CDT
causality condition. So Ali's model supplies exactly the extra structure CDT needs. The
question is whether that structure chooses the dimension or only keeps the one put in.

Part A. 1+1 CDT. Slices of lengths l_t (periodic time, T slices), each strip between two
slices a random cyclic word of up and down triangles. Weight of a strip with lengths a, b:
C(a+b-1, a-1) (one marked point per slice; Ambjorn-Loll 1998). Fixed total length N0.
Metropolis moves shift one vertex between slices; then strips are filled uniformly.

Part B. 2D DT on the sphere. Fixed number of vertices; random edge flips (all flips that keep
a simplicial sphere are accepted: uniform measure).

Rulers: ball growth from central blocks, mean distance vs size, random-walk return.
Labels: numerical; known exact answers are published (1+1 CDT: 2; 2D DT: 4, Kawai et al
1993, Ambjorn-Watabiki 1995; spectral 2 in both).
"""
import numpy as np, os, sys
from math import lgamma
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s3tools import to_csr, mean_distance, hausdorff, spectral, Tee

def logW(a, b):
    return lgamma(a + b) - lgamma(a) - lgamma(b + 1)

def cdt_lengths(N0, T, sweeps, rng):
    l = np.full(T, N0//T); l[:N0 - l.sum()] += 1
    for _ in range(sweeps*N0):
        s, t = rng.integers(T, size=2)
        if s == t or l[s] <= 3: continue
        def local(ls):
            idx = {s, t, (s - 1) % T, (t - 1) % T}
            return sum(logW(ls[i], ls[(i + 1) % T]) for i in idx)
        old = local(l)
        l[s] -= 1; l[t] += 1
        new = local(l)
        if np.log(rng.random()) > new - old:
            l[s] += 1; l[t] -= 1
    return l

def cdt_graph(l, rng):
    T = len(l); off = np.concatenate([[0], np.cumsum(l)])
    adj = [[] for _ in range(off[-1])]
    def link(x, y):
        if y not in adj[x]:
            adj[x].append(y); adj[y].append(x)
    for t in range(T):
        for i in range(l[t]):
            link(off[t] + i, off[t] + (i + 1) % l[t])
    for t in range(T):
        a, b = l[t], l[(t + 1) % T]
        word = np.array([0]*a + [1]*b); rng.shuffle(word)
        i, j = int(rng.integers(a)), int(rng.integers(b))
        top = off[(t + 1) % T]
        link(off[t] + i, top + j)
        for w in word:
            if w == 0: i = (i + 1) % a
            else: j = (j + 1) % b
            link(off[t] + i, top + j)
    return adj

def dt_sphere(N, sweeps, rng):
    nbr = [set(x) for x in ([1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2])]
    faces = [frozenset(f) for f in ([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3])]
    where = {f: i for i, f in enumerate(faces)}
    def add_face(f):
        where[f] = len(faces); faces.append(f)
    def drop_face(f):
        i = where.pop(f); last = faces.pop()
        if i < len(faces):
            faces[i] = last; where[last] = i
    while len(nbr) < N:                      # grow by inserting vertices into random faces
        f = faces[rng.integers(len(faces))]; a, b, c = tuple(f); v = len(nbr)
        nbr.append({a, b, c})
        for x in (a, b, c): nbr[x].add(v)
        drop_face(f)
        for g in ((a, b, v), (a, c, v), (b, c, v)): add_face(frozenset(g))
    flips = 0
    for _ in range(sweeps*3*N):
        f = faces[rng.integers(len(faces))]; tri = tuple(f)
        k = rng.integers(3); w = tri[k]; u, v = tri[(k + 1) % 3], tri[(k + 2) % 3]
        x = None
        for c in nbr[u] & nbr[v]:
            if c != w and frozenset((u, v, c)) in where:
                x = c; break
        if x is None or len(nbr[u]) <= 3 or len(nbr[v]) <= 3 or x in nbr[w]: continue
        drop_face(f); drop_face(frozenset((u, v, x)))
        add_face(frozenset((w, x, u))); add_face(frozenset((w, x, v)))
        nbr[u].discard(v); nbr[v].discard(u); nbr[w].add(x); nbr[x].add(w)
        flips += 1
    return [list(s) for s in nbr], flips

if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "03_cdt_vs_dt_output.txt"))
    rng = np.random.default_rng(3)
    out("A. 1+1 CDT (time order kept), T = sqrt(N0) slices  [numerical; exact answer 2, published]")
    md = []
    for N0 in (1000, 2000, 4000, 8000, 16000):
        T = int(np.sqrt(N0))
        l = cdt_lengths(N0, T, 40, rng)
        adj = cdt_graph(l, rng); A = to_csr(adj)
        dist = mean_distance(A, rng, 60); md.append((N0, dist))
        hd = hausdorff(A, rng)[0]; sp = spectral(A, rng)
        out(f"   N0 {N0:6d}  slices {T:3d}  mean slice {l.mean():6.1f} (spread {l.std():5.1f})  "
            f"ball {hd:4.2f}  walk {'/'.join(f'{x:.2f}' for x in sp)}")
    per = [np.log(n2/n1)/np.log(d2/d1) for (n1, d1), (n2, d2) in zip(md[:-1], md[1:])]
    out(f"   size ruler per doubling: {'/'.join(f'{x:.2f}' for x in per)}")
    out("")
    out("B. 2D DT on the sphere (no time order), 200 flip sweeps, 3 samples per size  [numerical; exact answer 4, published]")
    md = []
    for N in (500, 1000, 2000, 4000, 8000):
        dists, hds, sps, flipsum, maxdeg = [], [], [], 0, 0
        for rep in range(3):
            adj, flips = dt_sphere(N, 200, rng); A = to_csr(adj)
            dists.append(mean_distance(A, rng, 200)); hds.append(hausdorff(A, rng)[0]); sps.append(spectral(A, rng))
            flipsum += flips; maxdeg = max(maxdeg, max(len(a) for a in adj))
        md.append((N, np.mean(dists))); sp = np.mean(sps, axis=0)
        out(f"   N {N:5d}  flips {flipsum//3:8d} per sample  max degree {maxdeg:3d}  mean distance {np.mean(dists):5.2f}  "
            f"ball {np.mean(hds):4.2f}  walk {'/'.join(f'{x:.2f}' for x in sp)}")
    per = [np.log(n2/n1)/np.log(d2/d1) for (n1, d1), (n2, d2) in zip(md[:-1], md[1:])]
    out(f"   size ruler per doubling: {'/'.join(f'{x:.2f}' for x in per)}")
    out("")
    out("Reading:")
    out("   With the time order kept (CDT) the glued triangles make a 2D world: rulers read about 2.")
    out("   Without it (DT) the same triangles make a fractal: the ball ruler climbs (toward the known 4;")
    out("   these sizes are far too small to reach it, and the size ruler is noisy); the walk reads 2.")
    out("   In both, the large-scale dimension is set by what is glued (2-simplices here). CDT in 2+1")
    out("   and 3+1 gives 3 and 4 the same way (Ambjorn-Jurkiewicz-Loll 2001, 2004, 2005): the time")
    out("   order rescues the dimension of the building blocks; it does not choose it.")
