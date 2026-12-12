"""
08  Threads that must meet to annihilate: a dynamical reason for 3 (Brandenberger-Vafa type).

Brandenberger and Vafa (1989) proposed that space starts small in every direction, with
strings wound around each direction. A wound string holds its direction small (it costs
energy to stretch). Opposite windings can annihilate, but only if they meet. Two strings
moving in d space dimensions trace 2D worldsheets in d+1 spacetime; two 2D surfaces
generically meet only if 2 + 2 >= d + 1, i.e. d <= 3. So at most 3 directions can free
themselves and grow large. This is a mechanism, not a filter. It needs wound threads,
which Ali's model does not have yet (his 1D arrow 'pole' is the nearest object).

Part A (numerical; Polya 1921, Erdos-Taylor 1960). The meeting rule on a grid: a random walker
returns home with certainty only for d <= 2; two walkers' tracks keep crossing for d <= 4
(marginally at 4). Return chance and track crossings by dimension.

Part B (numerical toy, own code). The self-consistency test behind BV: suppose K directions are
already large and growing together (one block inserted at a random place per direction every
g ticks, so everything spreads apart like real expansion), with 3 more directions staying 3
blocks wide. Each large direction holds 10 thread pairs (+ and -) wound around it; a thread
wound around direction i is a point in the other directions and random-walks there. A + and a
- of the same direction annihilate when they land on the same point. Threads left over hold
their direction back. Measure the share of threads that annihilate before expansion freezes
them, for K = 1..6 and g = 2, 8, 32 (fast to slow growth), 12 universes each.

Labels: numerical; mechanism published (BV 1989; Sakellariadou 1996 numerics); the threads
are a model choice added to Ali's grid.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s3tools import Tee

def walk_stats(d, n, trials, rng):
    ret = 0; cross = 0
    for _ in range(trials):
        steps = np.zeros((n, d), int)
        ax = rng.integers(d, size=n); sg = rng.choice([-1, 1], size=n)
        steps[np.arange(n), ax] = sg
        path = np.cumsum(steps, axis=0)
        if np.any(np.all(path == 0, axis=1)): ret += 1
        steps2 = np.zeros((n, d), int)
        ax = rng.integers(d, size=n); sg = rng.choice([-1, 1], size=n)
        steps2[np.arange(n), ax] = sg
        path2 = np.cumsum(steps2, axis=0); path2[:, 0] += 2      # second walker starts 2 blocks away
        a = set(map(tuple, path)); b = set(map(tuple, path2))
        if a & b: cross += 1
    return ret/trials, cross/trials

def universe(job):
    K, g, seed = job
    rng = np.random.default_rng(seed)
    C = 3; dtot = K + C; L0 = 6
    L = np.array([L0]*K + [3]*C)
    pairs = 10
    th_dir = np.repeat(np.arange(K), 2*pairs)
    th_sgn = np.tile(np.repeat([1, -1], pairs), K)
    th_pos = np.stack([rng.integers(L[j], size=len(th_dir)) for j in range(dtot)], axis=1)
    alive = np.ones(len(th_dir), bool)
    T = 20000
    for t in range(T):
        if t % g == 0:                                   # every large direction gains one block
            for j in range(K):
                r = rng.integers(L[j] + 1)
                th_pos[:, j] += (th_pos[:, j] >= r)
                L[j] += 1
        idx = np.nonzero(alive)[0]
        if len(idx) == 0: break
        n = len(idx)
        ax = (th_dir[idx] + 1 + rng.integers(dtot - 1, size=n)) % dtot
        th_pos[idx, ax] = (th_pos[idx, ax] + rng.choice([-1, 1], size=n)) % L[ax]
        for i in range(K):
            plus = idx[(th_dir[idx] == i) & (th_sgn[idx] == 1)]
            minus = idx[(th_dir[idx] == i) & (th_sgn[idx] == -1)]
            if len(plus) == 0 or len(minus) == 0: continue
            mask = np.ones(dtot, bool); mask[i] = False
            eq = np.all(th_pos[plus][:, None, mask] == th_pos[minus][None, :, mask], axis=2)
            if not eq.any(): continue
            usedm = set()
            for a_, b_ in zip(*np.nonzero(eq)):
                if not alive[plus[a_]] or b_ in usedm: continue
                alive[plus[a_]] = False; alive[minus[b_]] = False; usedm.add(b_)
    return K, g, 1.0 - alive.mean()

if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "08_thread_annihilation_output.txt"))
    rng = np.random.default_rng(8)
    out("A. Random walks on a grid: return home, and two tracks crossing (start 2 apart)  [numerical; Polya, Erdos-Taylor]")
    out("   d   return within 4,000 steps   tracks cross within 4,000 steps")
    for d in range(1, 7):
        r, c = walk_stats(d, 4000, 300, rng)
        out(f"   {d}          {r:5.2f}                       {c:5.2f}")
    out("   (Infinite walks: return is certain only for d <= 2, Polya 0.34 for d = 3; tracks cross")
    out("   forever for d <= 4, finitely for d >= 5.) Worldsheets of strings meet generically iff d <= 3.")
    out("")
    out("B. Thread toy: share of wound threads that annihilate before expansion freezes them  [numerical; model choice]")
    out("   (K large directions growing together, 3 small ones; walkers live in K-1 large + 3 small directions)")
    jobs = []
    for K in range(1, 7):
        for g in (2, 8, 32):
            jobs += [(K, g, 1000*K + 100*g + s) for s in range(12)]
    with Pool(4) as pool:
        res = pool.map(universe, jobs, chunksize=3)
    table = {}
    for K, g, f in res:
        table.setdefault((K, g), []).append(f)
    out("   K large   growth fast (g=2)   medium (g=8)   slow (g=32)")
    for K in range(1, 7):
        out(f"   {K:4d}      " + "      ".join(f"{np.mean(table[(K, g)]):5.2f} +- {np.std(table[(K, g)])/np.sqrt(12):4.2f}" for g in (2, 8, 32)))
    out("   Reading: where nearly all threads annihilate, those K directions can keep growing; where many")
    out("   are left, the leftovers hold the directions back. The drop is where walkers in K-1 large")
    out("   directions stop being sure to meet (Polya: K-1 >= 3).")
