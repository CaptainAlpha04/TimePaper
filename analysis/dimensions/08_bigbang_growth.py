"""
08  Ali's Big Bang: one block at count 0, only +1 steps, no dimension built in.

Every event is one block ticking +1 (or a new block being born). An event can happen only
after the events it depends on, so the history of all events is a causal order (a causal
set). We grow it from a single first event and measure its spacetime dimension D (space
dimension d = D - 1) with the Myrheim-Meyer ruler, as the universe grows.

Three families of rules:

  A. Pure +1 growth (originary transitive percolation, Rideout-Sorkin 1999): each new event
     depends on each earlier event with chance p, and on the first event always.

  B. Ali's full model: blocks with counts, spread through neighbours.
     - a block may tick from n to n+1 only when no neighbour is below n (light speed)
     - new blocks are born touching existing blocks (by one of the space rules of 07) and
       start at their neighbours' count (Phase 6, Lean)
     - each tick depends on the block's own last tick and its neighbours' last ticks
     The space rule is the only free choice. Controls: fixed 1D, 2D, 3D grids.

  C. Game-of-Life birth on the present: the 'present' is the set of latest events. A new
     event is born above a random present event x and above the present events next to x
     (those sharing a direct cause with x), but only if that group has exactly B members.

Labels in the printout. Myrheim-Meyer: Myrheim 1978, Meyer 1988.
"""
import numpy as np, sys, itertools
from math import gamma
sys.path.insert(0, ".")
rng = np.random.default_rng(21)

def mm_fraction(D):
    return gamma(D + 1)*gamma(D/2)/(2*gamma(3*D/2))
DS = np.linspace(1.0, 14, 8000); FS = np.array([mm_fraction(D) for D in DS])
def mm_dim(f):
    if f <= FS[-1]: return ">14"
    return f"{DS[np.argmin(abs(FS - f))]:.2f}"

def interval_dimension(past, top):
    """past[i] = bitset (int) of all events strictly before i. Interval = everything below top.
    Returns (size, MM dimension) of the interval [first event, top]."""
    members = past[top]
    idx = [i for i in range(top) if (members >> i) & 1]
    n = len(idx)
    if n < 20: return n, "-"
    rel = sum(bin(past[i] & members).count("1") for i in idx)
    f = rel/(n*(n - 1)/2)
    return n, mm_dim(f)

# ---------------------------------------------------------------- A
print("A. Pure +1 growth from one first event (originary percolation)  [numerical]")
print("   p      dimension D (interval below the latest event) at N = 250 / 500 / 1000 / 2000")
def percolate(N, p):
    past = [0]
    for k in range(1, N):
        direct = np.nonzero(rng.random(k) < p)[0]
        b = 1                                   # always above the first event
        for j in direct:
            b |= (1 << int(j)) | past[j]
        for j in [0]:
            b |= past[j]
        past.append(b)
    return past
for p in (0.005, 0.02, 0.05, 0.2):
    row = []
    for N in (250, 500, 1000, 2000):
        past = percolate(N, p)
        row.append(interval_dimension(past, N - 1)[1])
    print(f"   {p:5.3f}  " + "  /  ".join(f"{x:>5s}" for x in row))
print("   The dimension depends on p and keeps drifting as the universe grows: pure growth picks no")
print("   dimension (Rideout-Sorkin 1999; Phase 6 found the same).  [numerical + published]")

# ---------------------------------------------------------------- B
sys.path.insert(0, ".")
import importlib
g07 = importlib.import_module("07_emergence_graphs".replace("07_", "_07_")) if False else None

def lattice_adj(d, L):
    pts = list(itertools.product(range(L), repeat=d))
    index = {p: i for i, p in enumerate(pts)}
    adj = [[] for _ in pts]
    for p, i in index.items():
        for ax in range(d):
            for s_ in (-1, 1):
                q = list(p); q[ax] += s_; j = index.get(tuple(q))
                if j is not None: adj[i].append(j)
    return adj, index[tuple([L//2]*d)]

def grow_space(rule, n, kw):
    """Space networks grown from one block by the local rules of 07 (same code, smaller)."""
    adj = [[]]
    if rule == "tree":
        for k in range(1, n):
            u = int(rng.integers(k)); adj.append([u]); adj[u].append(k)
    elif rule == "closure":
        for k in range(1, n):
            u = int(rng.integers(k)); nb = [u] + [v for v in adj[u] if rng.random() < 0.5]
            adj.append(nb)
            for v in nb: adj[v].append(k)
    elif rule == "simplex3":
        for k in range(1, 4):
            adj.append(list(range(k)))
            for v in range(k): adj[v].append(k)
        faces = {f: 1 for f in itertools.combinations(range(4), 3)}
        open_f = list(faces)
        while len(adj) < n:
            i = int(rng.integers(len(open_f))); f = open_f[i]; k = len(adj)
            adj.append(list(f))
            for v in f: adj[v].append(k)
            open_f[i] = open_f[-1]; open_f.pop()
            for drop in range(3):
                open_f.append(tuple(sorted(f[:drop] + f[drop+1:] + (k,))))
    elif rule == "life":
        m, B = kw["m"], kw["B"]; room = []; tries = 0
        while len(adj) < n and tries < 200*n:
            tries += 1; k = len(adj)
            if k < B:
                adj.append(list(range(k)))
                for v in range(k): adj[v].append(k)
                room = [v for v in range(k + 1) if len(adj[v]) < m]; continue
            i = int(rng.integers(len(room))); u = room[i]
            if len(adj[u]) >= m: room[i] = room[-1]; room.pop(); continue
            pool = [v for v in adj[u] if len(adj[v]) < m]
            pool += list({x for v in adj[u] for x in adj[v] if x != u and x not in adj[u] and len(adj[x]) < m})
            if len(pool) < B - 1: continue
            pick = [u] + [int(x) for x in rng.choice(pool, size=B - 1, replace=False)]
            adj.append(pick); room.append(k)
            for v in pick: adj[v].append(k)
    return adj

from scipy.sparse.csgraph import shortest_path
from dimtools import to_csr

def history_dimension(adj, seed, T, cap=30000):
    """Ali's dynamics on a space network: event 0 is the seed's first +1; blocks come alive through
    neighbours and tick +1 under the light-speed rule. Phase 6 showed every tick order gives the same
    causal order, in which tick s of block v comes before tick u of block w exactly when the hop
    distance from v to w is at most u - s. The history below the seed's tick T is every (v, s) with
    dist(seed, v) <= s <= T - dist(seed, v). Returns (events, MM dimension)."""
    A = to_csr(adj)
    d0 = shortest_path(A, unweighted=True, indices=[seed])[0]
    blocks = np.nonzero(d0 <= T/2)[0]
    ev_b, ev_s = [], []
    for k, v in enumerate(blocks):
        for t in range(int(d0[v]), int(T - d0[v]) + 1):
            ev_b.append(k); ev_s.append(t)
    n = len(ev_b)
    if n > cap: return n, None
    Db = shortest_path(A, unweighted=True, indices=blocks)[:, blocks]
    eb = np.array(ev_b); es = np.array(ev_s)
    rel = 0
    for i0 in range(0, n, 2000):
        sl = slice(i0, i0 + 2000)
        gap = es[None, :] - es[sl, None]
        rel += np.count_nonzero((gap > 0) & (Db[eb[sl]][:, eb] <= gap))
    f = rel/(n*(n - 1)/2)
    return n, mm_dim(f)

print("\nB. Ali's model: one block ticks first, the rest come alive through neighbours, only +1,  [numerical]")
print("   light speed (a block waits for slower neighbours). History below the first block's T-th tick,")
print("   measured with the Myrheim-Meyer ruler.")
print("   space network                    T   events   dimension D (space d = D - 1)")
cases = [("fixed grid 1D (control)", "grid", {"d": 1, "L": 801}, [40, 80, 160, 240]),
         ("fixed grid 2D (control)", "grid", {"d": 2, "L": 81}, [12, 20, 28]),
         ("fixed grid 3D (control)", "grid", {"d": 3, "L": 29}, [8, 12, 16, 22]),
         ("fixed grid 4D (control)", "grid", {"d": 4, "L": 13}, [4, 6, 8, 11]),
         ("grown: tree", "tree", {}, [6, 10, 14, 18]),
         ("grown: closure", "closure", {}, [2, 4, 6]),
         ("grown: simplex k=3", "simplex3", {}, [2, 4, 6, 8]),
         ("grown: life m=6 B=3", "life", {"m": 6, "B": 3}, [40, 80, 160]),
         ("grown: life m=12 B=3", "life", {"m": 12, "B": 3}, [4, 6, 8, 10])]
for name, rule, kw, Ts in cases:
    if rule == "grid":
        adj, seed = lattice_adj(kw["d"], kw["L"])
    else:
        adj = grow_space(rule, 8000, kw); seed = int(rng.integers(len(adj)//4))
    for T in Ts:
        n, D = history_dimension(adj, seed, T)
        print(f"   {name:30s} {T:3d}   {n:6d}   {D if D else '(too many events to measure here)'}")
print("   Controls: the ruler climbs toward grid dimension + 1 as the history grows (slowly in 3D and 4D;")
print("   a grid's light cone is a diamond, not a ball). Grown networks: the history's dimension is")
print("   whatever the space network gives (07). Threads read 2 (one space dimension). Small worlds keep")
print("   climbing with T and pass through 4 on the way up without stopping, so a single reading of 4")
print("   would be a false positive. The +1 counts add exactly one time dimension; nothing in the counts")
print("   or the light-speed rule chooses the number of space ones.  [numerical + exact]")

# ---------------------------------------------------------------- C
print("\nC. Events alone, with no blocks that persist: Game-of-Life birth on the present  [exact + numerical]")
print("   The 'present' is the set of latest events (nothing after them yet). Rule: a new event must be")
print("   born above B events of the present (its living parents). Each birth removes its B parents")
print("   from the present and adds itself, so the present can only shrink (or stay, for B = 1).")
for B in (1, 2, 3):
    present = 1; widths = []
    for k in range(2000):
        if present >= B:
            present = present - B + 1
        widths.append(present)
    print(f"   B={B}: starting from one first event, width of the present after 10/100/2000 births: "
          f"{widths[9]}/{widths[99]}/{widths[-1]}")
print("   From a single first event the present is one event forever: the universe is a single")
print("   thread (D = 1 exactly; Lean: present_never_widens). Space can only open up if something")
print("   persists beside the events, which is exactly Ali's blocks (B above) or births above older")
print("   events (percolation, A). So 'blocks that last' is a needed ingredient, not a detail.")
