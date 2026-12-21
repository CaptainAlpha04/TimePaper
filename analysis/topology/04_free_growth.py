"""
04  No shape put in: let growth glue itself and read off the shape   (Phase 18, Part B)

Pure outward growth from one seed always stays a ball, so the gluing rule is the real input.
Three rules, stated plainly:

B1  Flat background. Blocks sit on a flat cubic grid that goes on forever. 1, 8 or 64 seeds at
    random places; each step a new block is born on a random free face (Eden growth); where two
    fronts meet, the blocks share the face and are glued. Topology of the union read off at
    checkpoints (Betti numbers from components, cavities and Euler characteristic).
B2  No background, one seed. A new block attaches to a random free face. Around every edge there
    may be k blocks: once k blocks sit around an edge, its free faces are zipped shut (with more
    than one sheet at an edge, the sheets are joined in a random order, because with no background
    nothing says which is next to which). k = 3 (positive curvature), 4 (flat), 5 (negative), or
    random per edge from {3, 4} and {3, 4, 5}.
B3  No background. Grow a tree of blocks (each new block glued on one face), then close every free
    face by gluing it to a free face of another block, nearer blocks preferred (weight exp(-d / 2),
    d = steps through the tree; a block is not glued to itself). Gluings that keep a handed pole (orientation-preserving) or any gluing.

Pre-registered bar: a rule 'gives a shape on its own' if it ends closed and a true 3-manifold in at
least 90% of runs, and one topology in at least 90% of those, without the rule naming it.
Labels: numerical (toy model); the closed-form statements in the write-up are exact.
"""
import os, sys, time
import numpy as np
from multiprocessing import Pool
from scipy import ndimage
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "align"))
from cubes import Complex, Degenerate, group_order, FACES
from slots import Glued
from b2lib import grow_zip
from atools import Tee

DIRS = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]


# ----------------------------------------------------------------------------------------------
# B1
# ----------------------------------------------------------------------------------------------

def _closed_union_chi(occ):
    """Euler characteristic of the union of closed unit cubes at the True cells (doubled grid)."""
    n = np.array(occ.shape)
    D = np.zeros(2 * n + 1, bool)
    P = np.argwhere(occ)
    D[tuple((2 * P + 1).T)] = True
    D = ndimage.binary_dilation(D, structure=np.ones((3, 3, 3)))
    dim = (np.indices(D.shape) % 2).sum(0)
    return int(np.sum(D * ((-1) ** dim)))


def topology_of_blocks(cells):
    """Betti numbers of the blocks glued across shared faces only (blocks that touch at an edge or
    a corner are not glued). b0 = face-connected pieces; b2 = enclosed cavities (empty regions,
    connected through edges and corners too, cut off from outside); b1 from Alexander duality:
    b1 equals b1 of the closed union of the empty cells in a padded box."""
    P = np.array(list(cells))
    P = P - P.min(0) + 2
    n = P.max(0) + 3
    occ = np.zeros(n, bool)
    occ[tuple(P.T)] = True
    b0 = ndimage.label(occ)[1]                                   # 6-connected
    nY = ndimage.label(~occ, structure=np.ones((3, 3, 3)))[1]     # 26-connected empty
    b2 = nY - 1
    chiY = _closed_union_chi(~occ)
    b1 = nY + b0 - chiY                                          # b1(Y) = b0(Y) + b2(Y) - chi(Y)
    chi = b0 - b1 + b2
    return int(b0), int(b1), int(b2), int(chi)


def core_topology(cells, depth=3):
    """Topology of the blocks at least `depth` blocks in from the surface (erosion), to separate
    the inside from the rough skin that Eden growth leaves."""
    P = np.array(list(cells))
    P = P - P.min(0) + depth + 2
    occ = np.zeros(P.max(0) + depth + 3, bool)
    occ[tuple(P.T)] = True
    core = ndimage.binary_erosion(occ, structure=np.ones((3, 3, 3)), iterations=depth)
    pts = np.argwhere(core)
    if len(pts) == 0:
        return (0, 0, 0, 0)
    return topology_of_blocks(map(tuple, pts))


def b1_run(job):
    nseeds, seed, total, checkpoints = job
    rng = np.random.default_rng(seed)
    S = 34
    occ = set()
    faces = []                                            # list of (cell, nbr)
    where = {}

    def add_face(a, b):
        key = (a, b)
        if key in where:
            return
        where[key] = len(faces); faces.append(key)

    def drop_face(key):
        i = where.pop(key)
        last = faces.pop()
        if i < len(faces):
            faces[i] = last; where[last] = i

    def occupy(c):
        occ.add(c)
        for d in DIRS:
            nb = (c[0] + d[0], c[1] + d[1], c[2] + d[2])
            if nb in occ:
                drop_face((nb, c))
            else:
                add_face(c, nb)

    for _ in range(nseeds):
        c = tuple(int(x) for x in rng.integers(0, S, 3))
        if c not in occ:
            occupy(c)
    out = []
    cps = list(checkpoints)
    while len(occ) < total:
        a, b = faces[rng.integers(len(faces))]
        occupy(b)
        if cps and len(occ) >= cps[0]:
            out.append((cps.pop(0), topology_of_blocks(occ), core_topology(occ)))
    return job, out


# ----------------------------------------------------------------------------------------------
# B2
# ----------------------------------------------------------------------------------------------

KRULES = {"k=3": (3,), "k=4": (4,), "k=5": (5,), "k in {3,4}": (3, 4), "k in {3,4,5}": (3, 4, 5)}


def classify(X, status):
    rec = dict(status=status, cubes=len(X.cubes), free=len(X.free))
    if status != "closed":
        return rec
    try:
        ok, why = X.manifold()
        rec["manifold"] = ok
        rec["why"] = why
        rec["orientable"] = X.orientable()
        b, chi = X.betti_z2()
        rec["betti"] = b
        rec["chi"] = chi
        if ok and b[1] == 0 and len(X.cubes) <= 400:
            ng, rels = X.pi1_presentation()
            rec["pi1"] = group_order(ng, rels, timeout=60)
    except Degenerate as e:
        rec["manifold"] = False
        rec["why"] = "degenerate: " + str(e)
    return rec


def b2_run(job):
    rule, seed, maxc = job
    rng = np.random.default_rng(seed)
    ks = KRULES[rule]
    X, status, over = grow_zip(lambda r: int(r.choice(ks)), maxc, rng)
    rec = classify(X, status)
    rec["overfull"] = over
    return job, rec


# ----------------------------------------------------------------------------------------------
# B3
# ----------------------------------------------------------------------------------------------

def b3_run(job):
    N, handed, seed = job
    rng = np.random.default_rng(seed)
    X = Glued(N)
    free = {(0, f) for f in range(6)}
    adj = {0: []}
    for c2 in range(1, N):
        fl = sorted(free)
        c, f = fl[rng.integers(len(fl))]
        ax, s_ = divmod(f, 2)
        f2 = 2 * ax + (1 - s_)
        X.glue((c, f), (c2, f2), [FACES[f2].index(j ^ (1 << ax)) for j in FACES[f]])
        free.discard((c, f))
        free |= {(c2, g) for g in range(6) if g != f2}
        adj[c2] = [c]; adj[c].append(c2)
    dist = np.zeros((N, N), int)
    for s in range(N):
        d = {s: 0}; st = [s]; q = 0
        while q < len(st):
            x = st[q]; q += 1
            for y in adj[x]:
                if y not in d:
                    d[y] = d[x] + 1; st.append(y)
        for y, v in d.items():
            dist[s, y] = v
    free = sorted(free)
    while free:
        A = free.pop(rng.integers(len(free)))
        w = np.array([np.exp(-dist[A[0], B[0]] / 2.0) if B[0] != A[0] else 0.0 for B in free])
        if w.sum() == 0:
            w = np.ones(len(free))
        B = free.pop(rng.choice(len(free), p=w / w.sum()))
        r = int(rng.integers(4))
        reverse = True if handed else bool(rng.random() < 0.5)
        X.glue(A, B, [((r - i) % 4) if reverse else ((r + i) % 4) for i in range(4)])
    res = X.analyse()
    res["status"] = "closed"
    res["cubes"] = N
    if res["manifold"] and res["betti"][1] == 0:
        res["why"] = "homology sphere over Z2 (pi1 not computed for this rule)"
    return job, res


# ----------------------------------------------------------------------------------------------

def run(job):
    kind = job[0]
    f = {"B1": b1_run, "B2": b2_run, "B3": b3_run}[kind]
    return job, f(job[1:])[1]


def topo_name(r):
    if r.get("status") != "closed":
        return "open (%s)" % r.get("status")
    if not r.get("manifold"):
        return "closed, not a manifold"
    b = r["betti"]
    o = "orientable" if r["orientable"] else "non-orientable"
    name = f"closed manifold, {o}, b1 = {b[1]}"
    if b[1] == 0 and r["orientable"]:
        p = r.get("pi1")
        name += {1: ", pi1 trivial: 3-sphere", 120: ", pi1 order 120: Poincare space",
                 None: ", pi1 not computed"}.get(p, f", pi1 order {p}")
    return name


if __name__ == "__main__":
    t0 = time.time()
    CPS = (1000, 5000, 20000, 50000)
    jobs = [("B1", m, 100 * m + s, 50000, CPS) for m in (1, 8, 64) for s in range(20)]
    jobs += [("B2", rule, s, 2000) for rule in KRULES for s in range(20)]
    jobs += [("B3", N, handed, 1000 * N + s) for N in (50, 100, 200, 400)
             for handed in (True, False) for s in range(50)]
    with Pool(4) as pool:
        R = dict(pool.imap_unordered(run, jobs, chunksize=1))
    import pickle
    pickle.dump(R, open(os.path.join(HERE, "04_free_growth_results.pkl"), "wb"))
    out = Tee(os.path.join(HERE, "04_free_growth_output.txt"))
    out("B1  Flat background, Eden growth, fronts glue where they meet (20 runs each).")
    out("    median (b0, b1, b2) at each size; b0 pieces, b1 handles, b2 enclosed cavities.")
    for m in (1, 8, 64):
        rows = [R[("B1", m, 100 * m + s, 50000, CPS)] for s in range(20)]
        line = []
        for i, cp in enumerate(CPS):
            B = np.array([r[i][1][:3] for r in rows])
            mx = B.max(0)
            line.append(f"{cp}: ({int(np.median(B[:,0]))},{int(np.median(B[:,1]))},{int(np.median(B[:,2]))}) max ({mx[0]},{mx[1]},{mx[2]})")
        fin = np.array([r[-1][1][:3] for r in rows])
        core = np.array([r[-1][2][:3] for r in rows])
        ball = np.mean((fin == np.array([1, 0, 0])).all(1))
        cball = np.mean((core == np.array([1, 0, 0])).all(1))
        out(f"   {m:2d} seeds: " + "; ".join(line))
        out(f"            whole cluster a solid ball (1, 0, 0) in {ball:.0%}; inside (3 blocks in from the surface) a ball in {cball:.0%},")
        out(f"            inside median ({int(np.median(core[:,0]))},{int(np.median(core[:,1]))},{int(np.median(core[:,2]))}); closed in 0% (a pile of cubes in flat space always has a surface)")
    out("\nB2  No background, one seed, edges zipped once k blocks surround them (20 runs, cap 2,000 blocks).")
    for rule in KRULES:
        rows = [R[("B2", rule, s, 2000)] for s in range(20)]
        names = {}
        for r in rows:
            nm = topo_name(r) if r["status"] == "closed" else (r["status"] if r["status"].startswith("degenerate") is False else "rule conflict (" + r["status"][12:] + ")")
            names[nm] = names.get(nm, 0) + 1
        cubes = [r["cubes"] for r in rows if r["status"] == "closed"]
        extra = f"; closed at {min(cubes)} to {max(cubes)} blocks" if cubes else ""
        out(f"   {rule:13s}: " + "; ".join(f"{v}/20 {k}" for k, v in sorted(names.items(), key=lambda x: -x[1])) + extra)
    out("\nB3  No background: tree of blocks, every free face glued to a nearby free face (50 runs each).")
    for N in (50, 100, 200, 400):
        for handed in (True, False):
            rows = [R[("B3", N, handed, 1000 * N + s)] for s in range(50)]
            names = {}
            for r in rows:
                if r["manifold"]:
                    nm = f"closed manifold, {'orientable' if r['orientable'] else 'non-orientable'}"
                elif r["edge_flip"]:
                    nm = "not a manifold (an edge glued to itself backwards)"
                else:
                    nm = "not a manifold (a vertex link is not a sphere)"
                names[nm] = names.get(nm, 0) + 1
            b1s = [r["betti"][1] for r in rows]
            vs = [r["vertices"] for r in rows]
            chis = [r["chi"] for r in rows]
            tag = "handed gluings only" if handed else "any gluing        "
            out(f"   {N:3d} blocks, {tag}: " + "; ".join(f"{v}/50 {k}" for k, v in sorted(names.items(), key=lambda x: -x[1]))
                + f"  (b1 over Z2 median {int(np.median(b1s))}, range {min(b1s)} to {max(b1s)}; vertices median {int(np.median(vs))}; chi median {int(np.median(chis))})")
    out(f"\n(total time {time.time()-t0:.0f}s on 4 CPUs)")
