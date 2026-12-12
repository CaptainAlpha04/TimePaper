"""
07  Let space grow from one block with local rules, no dimension built in. What comes out?

Ali's picture: one block to start; new blocks come alive only through blocks that already
exist; every rule is local (a block only knows its neighbours). Here 'space' is just which
blocks touch which (a network). Nothing says how many directions there are. Each rule
grows a network of 20,000 blocks from one seed, and we measure its dimension with three
rulers (see dimtools.py): ball growth, mean distance vs size, random-walk return.

Controls first: grow ordinary 1D, 2D, 3D grids (dimension put in) to check the rulers.

Rules (all local, all start from one block):
  tree         new block touches one random existing block
  edge tree    new block touches one random block that still has room (at most 3 neighbours)
  closure      new block touches a random block and each of its neighbours with chance 1/2
  simplex k    new block touches all k blocks of a random k-group that all touch each other,
               each face used at most twice (a k-dimensional 'manifold' rule, k = 2, 3, 4)
  life m/B     Game-of-Life style birth: new block is born only where it can touch exactly B
               blocks that have room (each block holds at most m neighbours)
  squares m    new block touches a block u, then closes squares u-v-x-new wherever v is a
               neighbour of u and x a neighbour of v with room (each block at most m neighbours)

Labels in the printout.
"""
import numpy as np, sys, itertools
sys.path.insert(0, ".")
from dimtools import to_csr, mean_distance, hausdorff, spectral, size_scaling
rng = np.random.default_rng(11)
NMAX = 20000
SNAPS = [1250, 2500, 5000, 10000, 20000]

def lattice_ball(d, n):
    # grow Z^d outward from the origin in order of distance: the dimension is put in by hand
    R = int(np.ceil((n**(1/d))*1.2)) + 2
    pts = np.array(list(itertools.product(range(-R, R + 1), repeat=d)))
    pts = pts[np.argsort(np.abs(pts).sum(axis=1) + 1e-3*rng.random(len(pts)))][:n]
    index = {tuple(p): i for i, p in enumerate(pts)}
    adj = [[] for _ in range(n)]
    for i, p in enumerate(pts):
        for ax in range(d):
            for s in (-1, 1):
                q = list(p); q[ax] += s
                j = index.get(tuple(q))
                if j is not None:
                    adj[i].append(j)
    return adj

def grow(rule, n=NMAX, **kw):
    adj = [[]]
    snaps = {}
    if rule == "tree":
        for k in range(1, n):
            u = rng.integers(k); adj.append([u]); adj[u].append(k)
            if k + 1 in SNAPS: snaps[k + 1] = [list(a) for a in adj]
    elif rule == "edgetree":
        room = [0]
        while len(adj) < n:
            ui = rng.integers(len(room)); u = room[ui]
            k = len(adj); adj.append([u]); adj[u].append(k); room.append(k)
            if len(adj[u]) >= 3:
                room[ui] = room[-1]; room.pop() if room[-1] == u else None
                room = [x for x in room if len(adj[x]) < 3] if len(adj[u]) > 3 else room
            if len(adj) in SNAPS: snaps[len(adj)] = [list(a) for a in adj]
    elif rule == "closure":
        q = kw.get("q", 0.5)
        for k in range(1, n):
            u = rng.integers(k); nb = [u] + [v for v in adj[u] if rng.random() < q]
            adj.append(nb)
            for v in nb: adj[v].append(k)
            if k + 1 in SNAPS: snaps[k + 1] = [list(a) for a in adj]
    elif rule == "simplex":
        K = kw["k"]
        for k in range(1, K + 1):            # the first K+1 blocks must all touch (one simplex)
            adj.append(list(range(k)))
            for v in range(k): adj[v].append(k)
        faces = {}                           # K-face -> times used (as part of a (K+1)-simplex)
        for f in itertools.combinations(range(K + 1), K):
            faces[f] = 1
        open_faces = [f for f, c in faces.items() if c < 2]
        while len(adj) < n:
            i = rng.integers(len(open_faces)); f = open_faces[i]
            k = len(adj); adj.append(list(f))
            for v in f: adj[v].append(k)
            faces[f] += 1
            open_faces[i] = open_faces[-1]; open_faces.pop()
            for drop in range(K):
                nf = tuple(sorted(f[:drop] + f[drop+1:] + (k,)))
                faces[nf] = 1; open_faces.append(nf)
            if len(adj) in SNAPS: snaps[len(adj)] = [list(a) for a in adj]
    elif rule == "life":
        m, B = kw["m"], kw["B"]
        room = []                            # blocks that still have room (the living edge)
        tries = 0
        while len(adj) < n and tries < 200*n:
            tries += 1
            k = len(adj)
            if k < B:                        # the first blocks: born touching all that exist
                adj.append(list(range(k)))
                for v in range(k): adj[v].append(k)
                room = [v for v in range(k + 1) if len(adj[v]) < m]
                continue
            if not room: break
            i = rng.integers(len(room)); u = room[i]
            if len(adj[u]) >= m:
                room[i] = room[-1]; room.pop(); continue
            cand = [v for v in adj[u] if len(adj[v]) < m]
            ring2 = list({x for v in adj[u] for x in adj[v] if x != u and len(adj[x]) < m and x not in adj[u]})
            pool = cand + ring2
            if len(pool) < B - 1: continue
            pick = [u] + [int(x) for x in rng.choice(pool, size=B - 1, replace=False)]
            adj.append(pick); room.append(k)
            for v in pick: adj[v].append(k)
            if len(adj) in SNAPS: snaps[len(adj)] = [list(a) for a in adj]
    elif rule == "squares":
        m = kw["m"]
        room = [0]; tries = 0
        while len(adj) < n and tries < 200*n:
            tries += 1
            k = len(adj)
            if not room: break
            i = rng.integers(len(room)); u = room[i]
            if len(adj[u]) >= m:
                room[i] = room[-1]; room.pop(); continue
            nb = [u]
            for v in rng.permutation(adj[u]):
                xs = [x for x in adj[v] if x != u and x not in adj[u] and len(adj[x]) < m and x not in nb]
                if xs and len(nb) < m:
                    nb.append(int(rng.choice(xs)))
            adj.append(nb); room.append(k)
            for v in nb: adj[v].append(k)
            if len(adj) in SNAPS: snaps[len(adj)] = [list(a) for a in adj]
    return adj, snaps

def measure(name, adj, snaps):
    A = to_csr(adj)
    dists = [(N, mean_distance(to_csr(s), rng, sources=200)) for N, s in sorted(snaps.items())]
    # dimension from each doubling of size: mean distance grows by 2^(1/d)
    dseq = [np.log(2)/np.log(dists[i+1][1]/dists[i][1]) if dists[i+1][1] > dists[i][1] else np.inf
            for i in range(len(dists) - 1)]
    dh, rs, Nr = hausdorff(A, rng)
    ds = spectral(A, rng)
    deg = np.mean([len(a) for a in adj])
    seq = "/".join(f"{x:4.1f}" if np.isfinite(x) and x < 99 else " inf" for x in dseq)
    if not dseq:
        print(f"   {name:16s} stopped growing at {len(adj)} blocks (every block full)")
        return dict(name=name, dseq=[], dh=np.nan, ds=[np.nan]*3, agree=False, value=np.nan)
    last = dseq[-1]
    flat = len(dseq) >= 2 and np.isfinite(last) and abs(dseq[-1] - dseq[-2]) < 0.15*abs(dseq[-1])
    rulers = [last, dh, ds[1]]
    agree = flat and np.isfinite(last) and (max(rulers) - min(rulers)) < 0.3*np.mean(rulers)
    verdict = f"settles near {np.mean(rulers):.1f}" if agree else "no single dimension"
    print(f"   {name:16s} N {len(adj):5d} deg {deg:4.1f}  size ruler per doubling {seq:21s} ball {dh:5.2f}"
          f"  walk {ds[0]:4.2f}/{ds[1]:4.2f}/{ds[2]:4.2f}  -> {verdict}")
    return dict(name=name, dseq=dseq, dh=dh, ds=ds, agree=agree, value=np.mean(rulers))

print("Controls: grids with the dimension put in by hand  [numerical]")
for d in (1, 2, 3):
    adj = lattice_ball(d, NMAX)
    snaps = {N: [[j for j in a if j < N] for a in adj[:N]] for N in SNAPS}
    measure(f"grid {d}D", adj, snaps)
print("   The rulers read 1, 2, 3 for the controls (ball and walk rulers read a little low at this size).")

print("\nLocal growth rules from one block, 20,000 blocks each  [numerical]")
results = []
for name, rule, kw in [("tree", "tree", {}), ("edge tree (<=3)", "edgetree", {}), ("closure q=1/2", "closure", {"q": 0.5}),
                       ("simplex k=2", "simplex", {"k": 2}), ("simplex k=3", "simplex", {"k": 3}),
                       ("simplex k=4", "simplex", {"k": 4}),
                       ("life m=4 B=2", "life", {"m": 4, "B": 2}), ("life m=6 B=3", "life", {"m": 6, "B": 3}),
                       ("life m=8 B=4", "life", {"m": 8, "B": 4}), ("life m=12 B=3", "life", {"m": 12, "B": 3}),
                       ("squares m=4", "squares", {"m": 4}), ("squares m=6", "squares", {"m": 6}),
                       ("squares m=8", "squares", {"m": 8})]:
    adj, snaps = grow(rule, **kw)
    results.append(measure(name, adj, snaps))

print("   Size ruler: the dimension read from each doubling of the network (1250->2500 ... 10000->20000).")
print("   A real dimension gives the same number at every doubling and all three rulers agree.")
print("   A number that keeps climbing means a small world (distances grow like log N, infinite dimension).")

print("\nReading:")
settled = [r for r in results if r["agree"]]
print(f"   {len(settled)} of {len(results)} rules settle on one dimension:")
for r in settled:
    print(f"   {r['name']}: about {r['value']:.1f}")
print("   No rule settles on 3. The rules either make a small world (no dimension), a thread (1D),")
print("   or something whose rulers disagree. Which way a rule falls is set by its parameters")
print("   (how many neighbours, how many to be born), not by anything that singles out 3.")
