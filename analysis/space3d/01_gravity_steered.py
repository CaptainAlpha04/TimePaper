"""
01  Gravity steering growth: blocks are born and connect where the Phase 7 field says.

Phase 8 grew space with rules that ignore gravity. Here the field feeds back into growth.
At every stage the Newtonian limit of the Phase 7 rule is solved on the network itself
(graph Poisson equation, L phi = rho - mean rho, L = graph Laplacian), giving each block a
potential Phi (deep near energy) and a clock rate (lapse) alpha = exp(Phi / spread).

Growth (Ali's picture: a block that counts can spawn a neighbour):
  * pick the parent block with weight alpha^beta
        beta > 0  births where clocks run fast (away from energy)
        beta < 0  births where clocks run slow (near energy)
  * the newborn links to the parent and to m-1 of the parent's neighbours, chosen with
    weight alpha^gamma (gamma steers the connections; links stay local: triangles)
  * frontier mode: also allow linking to neighbours-of-neighbours, so the newborn can
    close a square instead of a triangle

Energy (the source), three choices:
  seeds   3% of blocks carry energy; a newborn carries energy with the same 3% chance
  clumps  a newborn copies its parent's energy with chance 0.9 (energy clusters)
  degree  every link carries energy (energy = number of links): the network sources itself

Rulers and verdict as in Phase 8 (dimtools): size ruler per doubling 1000->2000->4000->8000,
ball growth, random-walk return. Labels: numerical; field = exact solve of the graph Poisson
equation (model choice: Newtonian limit of Phase 7).
"""
import numpy as np, itertools, os, sys
from multiprocessing import Pool
from scipy.sparse import diags, identity
from scipy.sparse.linalg import cg
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s3tools import to_csr, mean_distance, rulers, fmt, Tee

SNAPS = [1000, 2000, 4000, 8000]

def potential(adj, rho):
    A = to_csr(adj); deg = np.asarray(A.sum(axis=1)).ravel()
    L = diags(deg) - A
    src = rho - rho.mean()
    phi, _ = cg(L + 1e-6*identity(len(adj)), src, rtol=1e-6, maxiter=400)
    Phi = -phi                                   # deep (negative) where energy sits
    s = Phi.std()
    return Phi/s if s > 0 else Phi

def grow(args):
    m, beta, gamma, energy, frontier, seed = args
    rng = np.random.default_rng(seed)
    adj = [list(x) for x in ([1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2])]  # start: 4 blocks all touching
    rho = np.zeros(SNAPS[-1])
    if energy in ("seeds", "clumps"):
        rho[0] = 1.0
    alpha = np.ones(4)
    md = []
    next_solve = 8
    while len(adj) < SNAPS[-1]:
        k = len(adj)
        if k >= next_solve:
            if energy == "degree":
                rho[:k] = [len(a) for a in adj]
            alpha = np.exp(potential(adj, rho[:k]))
            next_solve = int(k*1.08) + 1
        w = alpha[:k]**beta if len(alpha) >= k else np.concatenate([alpha, np.ones(k - len(alpha))])**beta
        w = w/w.sum()
        u = int(rng.choice(k, p=w))
        pool = list(adj[u])
        if frontier:
            pool += list({x for v in adj[u] for x in adj[v] if x != u and x not in adj[u]})
        pick = [u]
        if pool and m > 1:
            al = np.array([alpha[v] if v < len(alpha) else 1.0 for v in pool])**gamma
            al = al/al.sum()
            take = min(m - 1, len(pool))
            pick += [int(x) for x in rng.choice(pool, size=take, replace=False, p=al)]
        adj.append(pick)
        for v in pick:
            adj[v].append(k)
        if energy == "seeds":
            rho[k] = 1.0 if rng.random() < 0.03 else 0.0
        elif energy == "clumps":
            rho[k] = rho[u] if rng.random() < 0.9 else 1.0 - rho[u]
        if len(alpha) < k + 1:
            alpha = np.append(alpha, alpha[u])        # newborn starts at its parent's clock rate
        if k + 1 in SNAPS:
            md.append((k + 1, mean_distance(to_csr(adj), rng)))
    per, ball, walk, verd = rulers(adj, md, rng)
    return args, per, ball, walk, verd

def lattice(d, n, rng):
    R = int(np.ceil(n**(1/d)*1.2)) + 2
    pts = np.array(list(itertools.product(range(-R, R + 1), repeat=d)))
    pts = pts[np.argsort(np.abs(pts).sum(axis=1) + 1e-3*rng.random(len(pts)))][:n]
    index = {tuple(p): i for i, p in enumerate(pts)}
    adj = [[] for _ in range(n)]
    for i, p in enumerate(pts):
        for ax in range(d):
            for s in (-1, 1):
                q = list(p); q[ax] += s
                j = index.get(tuple(q))
                if j is not None: adj[i].append(j)
    return adj

if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "01_gravity_steered_output.txt"))
    rng = np.random.default_rng(1)
    out("Controls: grids with the dimension put in by hand, same rulers  [numerical]")
    for d in (1, 2, 3):
        md = []
        for n in SNAPS:
            md.append((n, mean_distance(to_csr(lattice(d, n, rng)), rng)))
        per, ball, walk, verd = rulers(lattice(d, SNAPS[-1], rng), md, rng)
        out(f"   grid {d}D   {fmt(per, ball, walk)}  -> {verd}")
    out("")
    jobs = []
    seed = 100
    for energy in ("seeds", "clumps", "degree"):
        for m in (2, 3, 4):
            for beta in (-4, -1, 0, 1, 4):
                for gamma in (-4, 0, 4):
                    for frontier in (False, True):
                        if frontier and gamma == 0 and beta == 0: pass
                        jobs.append((m, beta, gamma, energy, frontier, seed)); seed += 1
    out(f"Gravity-steered growth, {len(jobs)} rules, 8,000 blocks each  [numerical]")
    out("   energy  m  beta gamma frontier   size ruler per doubling / ball / walk -> verdict")
    with Pool(4) as pool:
        res = pool.map(grow, jobs, chunksize=2)
    hits, verdicts = [], {}
    for args, per, ball, walk, verd in res:
        m, beta, gamma, energy, frontier, _ = args
        out(f"   {energy:6s} {m}  {beta:+3d}  {gamma:+3d}  {str(frontier):5s}   {fmt(per, ball, walk)}  -> {verd}")
        key = verd if not verd.startswith("settles") else "settles near " + f"{round(float(verd.split()[-1]))}"
        verdicts[key] = verdicts.get(key, 0) + 1
        if verd.startswith("settles") and 2.4 <= float(verd.split()[-1]) <= 3.6:
            hits.append(args)
    out("")
    out("Tally of verdicts:")
    for k, v in sorted(verdicts.items()):
        out(f"   {v:3d}  {k}")
    out(f"Rules settling between 2.4 and 3.6 at 8,000 blocks: {len(hits)}")
    for h in hits:
        out(f"   {h}")
    if hits:
        out("")
        out("Red team: regrow each candidate to 32,000 blocks and re-read  [numerical]")
        SNAPS[:] = [4000, 8000, 16000, 32000]
        with Pool(4) as pool:
            res2 = pool.map(grow, [h[:-1] + (h[-1] + 7000,) for h in hits])
        for args, per, ball, walk, verd in res2:
            out(f"   {args[:5]}  {fmt(per, ball, walk)}  -> {verd}")
