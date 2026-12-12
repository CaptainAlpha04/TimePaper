"""
02  Let the rules run wild: 400 random local growth rules, no dimension put in.

Instead of choosing rules by hand, draw them at random from a broad family and see whether
any of them settles on 3 space dimensions. Each rule is a random mix of:

  parent choice   weight = degree^a * age^c * alpha^beta     a, c in [-2, 2], beta in [-4, 4]
                  (alpha = clock rate from the self-sourced Phase 7 field, energy = links;
                   beta = 0 for half the rules so gravity is sometimes switched off)
  links           newborn links to the parent and to m-1 more blocks (m = 1..5), each drawn
                  from the parent's neighbours (chance p1), its neighbours-of-neighbours
                  (chance p2) or anywhere (chance pg <= 0.05: a rare long jump)
  room            each block holds at most kmax links (kmax in 3..12 or unlimited)
  tidying         after each birth, with chance r close one triangle or one square around
                  the newborn

Each rule grows 4,000 blocks; dimension read at 500/1000/2000/4000 with the Phase 8 rulers.
Any rule that settles between 2.4 and 3.6 is regrown to 32,000 blocks as a red-team check.
Labels: numerical. The family is a model choice; 'none of 400' is not 'none possible'.
"""
import numpy as np, os, sys
from multiprocessing import Pool
from scipy.sparse import diags, identity
from scipy.sparse.linalg import cg
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s3tools import to_csr, mean_distance, rulers, fmt, Tee

def potential(adj):
    A = to_csr(adj); deg = np.asarray(A.sum(axis=1)).ravel()
    phi, _ = cg(diags(deg) - A + 1e-6*identity(len(adj)), deg - deg.mean(), rtol=1e-5, maxiter=300)
    Phi = -phi; s = Phi.std()
    return Phi/s if s > 0 else Phi

def draw_rule(rng):
    return dict(a=rng.uniform(-2, 2), c=rng.uniform(-2, 2),
                beta=0.0 if rng.random() < 0.5 else rng.uniform(-4, 4),
                m=int(rng.integers(1, 6)), p1=rng.random(), p2=rng.random(),
                pg=rng.uniform(0, 0.05) if rng.random() < 0.5 else 0.0,
                kmax=int(rng.choice([3, 4, 5, 6, 8, 10, 12, 10**9])),
                r=rng.random(), sq=bool(rng.random() < 0.5))

def grow(job):
    rule, seed, snaps = job
    rng = np.random.default_rng(seed)
    adj = [[1, 2], [0, 2], [0, 1]]
    alpha = np.ones(3); next_solve = 8; md = []; tries = 0
    nmax = snaps[-1]
    while len(adj) < nmax and tries < 30*nmax:
        tries += 1
        k = len(adj)
        if rule["beta"] != 0 and k >= next_solve:
            alpha = np.exp(potential(adj)); next_solve = int(k*1.1) + 1
        deg = np.array([len(x) for x in adj], float)
        room = deg < rule["kmax"]
        if not room.any(): break
        age = (np.arange(k) + 1.0)/k
        al = np.concatenate([alpha, np.ones(k - len(alpha))]) if len(alpha) < k else alpha[:k]
        w = room*np.maximum(deg, 1)**rule["a"]*age**rule["c"]*al**rule["beta"]
        if not np.isfinite(w).all() or w.sum() <= 0: break
        u = int(rng.choice(k, p=w/w.sum()))
        pick = [u]
        nb = [v for v in adj[u] if room[v]]
        d2 = list({x for v in adj[u] for x in adj[v] if x != u and x not in adj[u] and room[x]})
        for _ in range(rule["m"] - 1):
            x = rng.random()
            if x < rule["pg"]:
                cand = [int(rng.integers(k))]
            elif x < rule["pg"] + (1 - rule["pg"])*rule["p1"]/(rule["p1"] + rule["p2"] + 1e-9):
                cand = nb
            else:
                cand = d2
            cand = [v for v in cand if v not in pick and room[v]]
            if cand:
                pick.append(int(cand[rng.integers(len(cand))]))
        adj.append(pick)
        for v in pick: adj[v].append(k)
        if rng.random() < rule["r"] and len(pick) >= 2:
            if not rule["sq"]:
                x, y = rng.choice(pick, size=2, replace=False)
                if y not in adj[x] and len(adj[x]) < rule["kmax"] and len(adj[y]) < rule["kmax"]:
                    adj[x].append(int(y)); adj[int(y)].append(int(x))
            else:
                x = int(pick[rng.integers(len(pick))])
                far = [z for v in adj[x] for z in adj[v] if z not in adj[k] and z != k and len(adj[z]) < rule["kmax"]]
                if far and len(adj[k]) < rule["kmax"]:
                    z = int(far[rng.integers(len(far))])
                    adj[k].append(z); adj[z].append(k)
        if len(adj) in snaps:
            md.append((len(adj), mean_distance(to_csr(adj), rng)))
    if len(md) < len(snaps):
        return rule, seed, None
    per, ball, walk, verd = rulers(adj, md, rng)
    return rule, seed, (per, ball, walk, verd, float(np.mean([len(a) for a in adj])))

if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_wild_rule_search_output.txt"))
    rng = np.random.default_rng(2026)
    snaps = [500, 1000, 2000, 4000]
    jobs = [(draw_rule(rng), 5000 + i, snaps) for i in range(400)]
    with Pool(4) as pool:
        res = pool.map(grow, jobs, chunksize=4)
    tally, hits, stalled = {}, [], 0
    readings = []
    for rule, seed, r in res:
        if r is None:
            stalled += 1; continue
        per, ball, walk, verd, kbar = r
        key = verd if not verd.startswith("settles") else f"settles near {round(float(verd.split()[-1]))}"
        tally[key] = tally.get(key, 0) + 1
        if verd.startswith("settles"):
            readings.append(float(verd.split()[-1]))
            if 2.4 <= float(verd.split()[-1]) <= 3.6:
                hits.append((rule, seed, per, ball, walk, kbar))
    out("400 random local growth rules, 4,000 blocks each  [numerical]")
    out(f"   rules that stalled (ran out of room before 4,000 blocks): {stalled}")
    for k, v in sorted(tally.items()):
        out(f"   {v:3d}  {k}")
    if readings:
        h, e = np.histogram(readings, bins=[0.5, 1.5, 2.4, 3.6, 4.5, 6, 20])
        out("   settled readings by band: " + ", ".join(f"{e[i]:.1f}-{e[i+1]:.1f}: {h[i]}" for i in range(len(h))))
    out(f"   rules settling between 2.4 and 3.6: {len(hits)}")
    for rule, seed, per, ball, walk, kbar in hits:
        rs = ", ".join(f"{k}={v:.2f}" if isinstance(v, float) else f"{k}={v}" for k, v in rule.items())
        out(f"     seed {seed}  mean links {kbar:.1f}  {fmt(per, ball, walk)}")
        out(f"        rule: {rs}")
    if hits:
        out("")
        out("Red team: regrow each candidate to 32,000 blocks (new random seed)  [numerical]")
        big = [4000, 8000, 16000, 32000]
        with Pool(4) as pool:
            res2 = pool.map(grow, [(h[0], h[1] + 90000, big) for h in hits])
        for rule, seed, r in res2:
            if r is None:
                out(f"   seed {seed}: stalled before 32,000"); continue
            per, ball, walk, verd, kbar = r
            out(f"   seed {seed}  {fmt(per, ball, walk)}  -> {verd}")
