"""
05  Space from entanglement: does connectivity built from entanglement choose a dimension?

Idea (Van Raamsdonk 2010; Cao, Carroll, Michalakis 2017 'Space from Hilbert space'): call two
blocks close when they share a lot of entanglement (mutual information). If the state has
an area law, the mutual-information network is a geometry. We use free fermions (exactly
solvable for 1,000 sites) in their gapped ground state:
    H = -sum over links (c_i^+ c_j + h.c.) + m * s_i * n_i     (s_i = +-1, m = 1)
at half filling. Single- and two-site entropies come from the correlation matrix.

Part A. Reconstruction. For each starting network (chain, square grid, cubic grid, random
regular network, all-to-all random hopping), link every site to its 6 strongest
mutual-information partners and measure the dimension of that entanglement network.
Also: does mutual information fall off with true distance (rank correlation)?

Part B. Area law. Entropy S of growing balls vs ball volume V: S ~ V^((d-1)/d) is an area law
in d dimensions; S ~ V is a volume law (no geometry).

Part C. Let the state choose its own connectivity (wild). 512 sites, every site has exactly 4
links; links are swapped by Monte Carlo (annealing) to (a) lower the ground-state energy,
or (b) lower the total entanglement (sum of single-site entropies). What network results?

Labels: numerical (exact diagonalization), published idea.
"""
import numpy as np, os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s3tools import to_csr, mean_distance, hausdorff, spectral, Tee
from scipy.sparse.csgraph import shortest_path, connected_components
from scipy.stats import spearmanr

def h2(p):
    p = np.clip(p, 1e-12, 1 - 1e-12)
    return -p*np.log(p) - (1 - p)*np.log(1 - p)

def ground_corr(Hm):
    w, U = np.linalg.eigh(Hm)
    occ = U[:, :len(w)//2]
    return occ @ occ.T

def mutual_info(C):
    n = len(C); d = np.diag(C); S1 = h2(d)
    a = d[:, None]; b = d[None, :]; c2 = C**2
    tr = a + b; det = a*b - c2
    disc = np.sqrt(np.maximum(tr**2/4 - det, 0))
    l1, l2 = tr/2 + disc, tr/2 - disc
    S2 = h2(l1) + h2(l2)
    I = S1[:, None] + S1[None, :] - S2
    np.fill_diagonal(I, 0)
    return np.maximum(I, 0)

def lattice(dims, periodic=True):
    pts = list(itertools.product(*[range(L) for L in dims]))
    idx = {p: i for i, p in enumerate(pts)}
    adj = [[] for _ in pts]
    for p, i in idx.items():
        for ax, L in enumerate(dims):
            q = list(p); q[ax] = (q[ax] + 1) % L if periodic else q[ax] + 1
            j = idx.get(tuple(q))
            if j is not None and j != i:
                adj[i].append(j); adj[j].append(i)
    stag = np.array([(-1)**sum(p) for p in pts], float)
    return adj, stag

def random_regular(n, k, rng):
    while True:
        stubs = np.repeat(np.arange(n), k); rng.shuffle(stubs)
        pairs = stubs.reshape(-1, 2)
        if np.any(pairs[:, 0] == pairs[:, 1]): continue
        s = set(map(tuple, np.sort(pairs, axis=1)))
        if len(s) < len(pairs): continue
        adj = [[] for _ in range(n)]
        for a, b in s: adj[a].append(b); adj[b].append(a)
        return adj

def hopping(adj):
    n = len(adj); H = np.zeros((n, n))
    for i, nb in enumerate(adj):
        for j in nb: H[i, j] = -1.0
    return H

def mi_graph(I, k=6):
    n = len(I); adj = [set() for _ in range(n)]
    nbrs = np.argsort(-I, axis=1)[:, :k]
    for i in range(n):
        for j in nbrs[i]:
            adj[i].add(int(j)); adj[int(j)].add(i)
    return [list(s) for s in adj]

def region_entropy(C, region):
    ev = np.linalg.eigvalsh(C[np.ix_(region, region)])
    return h2(ev).sum()

if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "05_entanglement_geometry_output.txt"))
    rng = np.random.default_rng(5)
    cases = []
    a, s = lattice([1000]); cases.append(("chain 1000", a, s, 1))
    a, s = lattice([32, 32]); cases.append(("square 32x32", a, s, 2))
    a, s = lattice([10, 10, 10]); cases.append(("cubic 10^3", a, s, 3))
    a = random_regular(1000, 6, rng); cases.append(("random 6-regular", a, rng.choice([-1.0, 1.0], 1000), None))
    out("A. Entanglement network (6 strongest partners per site) vs the network the state lives on  [numerical]")
    out("   source network       its ball/walk dims        entanglement net ball/walk dims     MI vs distance (rank corr.)")
    for name, adj, stag, d in cases:
        H = hopping(adj) + np.diag(stag)
        C = ground_corr(H); I = mutual_info(C)
        A0 = to_csr(adj); Ag = to_csr(mi_graph(I))
        b0 = hausdorff(A0, rng)[0]; w0 = spectral(A0, rng)
        b1 = hausdorff(Ag, rng)[0]; w1 = spectral(Ag, rng)
        idx_src = rng.choice(len(adj), 40, replace=False)
        D = shortest_path(A0, unweighted=True, indices=idx_src)
        rc = spearmanr(D.ravel(), -np.log(I[idx_src].ravel() + 1e-300)).correlation
        out(f"   {name:18s}   {b0:4.2f} / {w0[1]:4.2f}                  {b1:4.2f} / {w1[1]:4.2f}                       {rc:5.2f}")
    # all-to-all random hopping
    n = 1000
    G = rng.normal(size=(n, n)); G = (G + G.T)/np.sqrt(2*n)
    C = ground_corr(G); I = mutual_info(C); Ag = to_csr(mi_graph(I))
    b1 = hausdorff(Ag, rng)[0]; w1 = spectral(Ag, rng)
    out(f"   {'all-to-all random':18s}   (no network)                 {b1:4.2f} / {w1[1]:4.2f}      mean distance {mean_distance(Ag, rng):.2f} (small world)")
    out("   The entanglement network reproduces the dimension of the network the Hamiltonian lives on;")
    out("   with no locality in the Hamiltonian it is a small world. Entanglement reads a dimension, it")
    out("   does not choose one.")
    out("")
    out("B. Area law: entropy of balls vs ball volume, fitted S ~ V^p  [numerical]")
    out("   source network     p measured    p for an area law in d dims, (d-1)/d")
    for name, adj, stag, d in cases[:3]:
        H = hopping(adj) + np.diag(stag); C = ground_corr(H)
        A0 = to_csr(adj); centre = len(adj)//2 + (16 if d == 2 else 0)
        dist = shortest_path(A0, unweighted=True, indices=[centre])[0]
        Vs, Ss = [], []
        for r in range(2, int(dist.max()*0.45)):
            reg = np.nonzero(dist <= r)[0]
            Vs.append(len(reg)); Ss.append(region_entropy(C, reg))
        p = np.polyfit(np.log(Vs[1:]), np.log(Ss[1:]), 1)[0]
        out(f"   {name:18s}    {p:5.2f}        {(d-1)/d:4.2f}")
    G = rng.normal(size=(n, n)); G = (G + G.T)/np.sqrt(2*n); C = ground_corr(G)
    Vs = [10, 20, 40, 80, 160, 320]; Ss = [region_entropy(C, np.arange(v)) for v in Vs]
    p = np.polyfit(np.log(Vs), np.log(Ss), 1)[0]
    out(f"   {'all-to-all random':18s}    {p:5.2f}        volume law (1): no geometry")
    out("")
    out("C. Let the state choose its own links (512 sites, 4 links each, annealed link swaps)  [numerical]")
    def anneal(objective, steps, seed):
        r = np.random.default_rng(seed)
        adj = random_regular(512, 4, r)
        stag = r.choice([-1.0, 1.0], 512)
        def cost(adj_):
            H = hopping(adj_) + np.diag(stag)
            w, U = np.linalg.eigh(H)
            if objective == "energy":
                return w[:256].sum()
            occ = U[:, :256]; dC = (occ**2).sum(1)
            return h2(dC).sum()
        c = cost(adj)
        for t in range(steps):
            T = 0.5*(1 - t/steps) + 1e-3
            x, y = r.choice(512, 2, replace=False)
            if not adj[x] or not adj[y]: continue
            u = adj[x][r.integers(len(adj[x]))]; v = adj[y][r.integers(len(adj[y]))]
            if len({x, y, u, v}) < 4 or v in adj[x] or u in adj[y]: continue
            new = [list(nb) for nb in adj]
            new[x].remove(u); new[u].remove(x); new[y].remove(v); new[v].remove(y)
            new[x].append(v); new[v].append(x); new[y].append(u); new[u].append(y)
            cn = cost(new)
            if cn < c or r.random() < np.exp(-(cn - c)/T):
                adj, c = new, cn
        return adj, c
    def describe(adj):
        A = to_csr(adj); ncomp, lab = connected_components(A, directed=False)
        sizes = np.bincount(lab)
        big = np.nonzero(lab == np.argmax(sizes))[0]
        md = mean_distance(A[big][:, big], rng) if len(big) > 10 else float("nan")
        nb = [set(x) for x in adj]
        on_sq = np.mean([any(y != u and y in nb[x] for x in nb[u] - {v} for y in nb[v] - {u} if x != y)
                         for u in range(len(adj)) for v in nb[u]])
        return ncomp, sizes.max(), md, on_sq
    base = describe(random_regular(512, 4, rng))
    out(f"   start (random 4-regular):  pieces {base[0]:3d}  largest piece {base[1]:3d}  mean distance {base[2]:5.2f}  links on a square {base[3]:4.2f}")
    ref = {}
    for d, dims in ((1, [512]), (2, [16, 32]), (3, [8, 8, 8])):
        a_, _ = lattice(dims); ref[d] = mean_distance(to_csr(a_), rng)
    out(f"   reference mean distance with 512 sites: ring {ref[1]:.1f}, 2D torus {ref[2]:.1f} (4 links, every link on a square),")
    out(f"   3D torus {ref[3]:.1f} (needs 6 links). At this size mean distance alone cannot tell 3D from random; squares can.")
    for obj in ("energy", "entanglement"):
        adj, c = anneal(obj, 3000, 7 if obj == "energy" else 8)
        nc, big, md, sq = describe(adj)
        out(f"   minimize {obj:12s}:  pieces {nc:3d}  largest piece {big:3d}  mean distance {md:5.2f}  links on a square {sq:4.2f}")
    out("   A grid (any dimension) would show every link on a square. See the numbers above for what the")
    out("   energy and the entanglement push toward. Emergent geometry from entanglement needs locality put in first.")
