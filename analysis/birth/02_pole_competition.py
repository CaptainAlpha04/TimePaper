"""
02  Do wound poles let only 3 directions open up? (3D connectivity, part b)

Phase 9a found one dynamical route to 3 (Brandenberger-Vafa type): space starts small in every
direction, threads (Ali's 1D poles, with a polarity) are wound around each direction, and a wound
direction cannot grow. Opposite poles cancel only when they meet. Phase 9a's toy fixed how many
directions were large and grew them by hand. Here the birth rule decides, with every direction
competing:

  * D directions (D = 6 or 9), all 3 blocks wide, wrapped around (torus).
  * Each direction starts with W pairs of opposite poles wound around it (W = 2 or 6). A pole wound
    around direction i is a point in the other D - 1 directions and takes one random step per tick.
  * A + and a - pole wound around the same direction cancel when they land on the same point.
  * Birth rule (Ali: each block can spawn when it counts): every block of a direction spawns a new
    slice with chance h per tick, but only if that direction is free. Growth is exponential, like
    expansion. Two branches:
        "block": a direction with any pole still wound around it gets no births;
        "slow":  births are slowed by a factor 1 / (1 + number of poles still wound around it).
  * Run until every direction is either large (> 200 blocks) or the run reaches 60,000 ticks.
  * Growth rates h = 0.0005, 0.002, 0.008 (slow to fast). 12 universes per setting.

Then the 'regrow larger' check: rerun the settings that give 3 with directions allowed to reach
2,000 blocks and 240,000 ticks, and see whether a 4th direction ever opens.

Labels: numerical (all); mechanism published (Brandenberger-Vafa 1989); poles as wound threads are
a model choice. The meeting rule (walkers in K - 1 large directions meet surely only if K <= 3) is
Lean in proofs/lean/WhyThree.lean (`walkers_meet_iff`, Phase 9a).
"""
import numpy as np, os, sys
from multiprocessing import Pool


def universe(job):
    D, W, h, branch, seed, Lcap, T = job
    rng = np.random.default_rng(seed)
    L = np.full(D, 3, dtype=np.int64)
    th_dir = np.repeat(np.arange(D), 2 * W)
    th_sgn = np.tile(np.repeat([1, -1], W), D)
    pos = np.stack([rng.integers(L[j], size=len(th_dir)) for j in range(D)], axis=1)
    alive = np.ones(len(th_dir), bool)
    opened_at = np.full(D, -1)
    for t in range(T):
        idx = np.nonzero(alive)[0]
        wound = np.bincount(th_dir[idx], minlength=D)
        # births
        for i in range(D):
            if L[i] >= Lcap:
                continue
            rate = h * L[i]
            if branch == "block":
                if wound[i] > 0:
                    continue
            else:
                rate /= (1 + wound[i])
            k = rng.poisson(rate)
            for _ in range(k):
                r = rng.integers(L[i] + 1)
                pos[:, i] += (pos[:, i] >= r)
                L[i] += 1
            if L[i] > 30 and opened_at[i] < 0:
                opened_at[i] = t
        if len(idx) == 0:
            if np.all(L >= Lcap):
                break
            continue
        n = len(idx)
        ax = (th_dir[idx] + 1 + rng.integers(D - 1, size=n)) % D
        pos[idx, ax] = (pos[idx, ax] + rng.choice([-1, 1], size=n)) % L[ax]
        for i in np.unique(th_dir[idx]):
            pl = idx[(th_dir[idx] == i) & (th_sgn[idx] == 1)]
            mi = idx[(th_dir[idx] == i) & (th_sgn[idx] == -1)]
            if len(pl) == 0 or len(mi) == 0:
                continue
            m = np.ones(D, bool); m[i] = False
            eq = np.all(pos[pl][:, None, m] == pos[mi][None, :, m], axis=2)
            if not eq.any():
                continue
            used = set()
            for a, b in zip(*np.nonzero(eq)):
                if alive[pl[a]] and b not in used:
                    alive[pl[a]] = False; alive[mi[b]] = False; used.add(b)
        # stop early once nothing can change: all free directions at cap and the rest frozen far apart
        if t % 5000 == 4999 and np.all((L >= Lcap) | (np.bincount(th_dir[alive], minlength=D) > 0)):
            big = L >= Lcap
            if big.sum() >= 3 and t > T // 4:
                pass
    big = int(np.sum(L > 30))
    left = int(alive.sum())
    return D, W, h, branch, big, left, sorted(L.tolist(), reverse=True)


if __name__ == "__main__":
    jobs = []
    for D in (6, 9):
        for W in (2, 6):
            for h in (0.0005, 0.002, 0.008):
                for branch in ("block", "slow"):
                    for s in range(12):
                        jobs.append((D, W, h, branch, hash((D, W, h, branch, s)) % 2**31, 200, 60000))
    with Pool(4) as pool:
        res = pool.map(universe, jobs, chunksize=2)
    table = {}
    for D, W, h, branch, big, left, Ls in res:
        table.setdefault((D, W, h, branch), []).append(big)
    print("A. How many directions open up (> 30 blocks), 12 universes per row  [numerical]")
    print("   D  W  growth h  branch | share of universes with 0,1,2,3,4,5,6+ large directions | mean")
    for key in sorted(table):
        b = np.array(table[key])
        hist = [np.mean(b == k) for k in range(6)] + [np.mean(b >= 6)]
        print(f"   {key[0]}  {key[1]}  {key[2]:7.4f}  {key[3]:6s} | " + " ".join(f"{x:4.2f}" for x in hist) + f" | {b.mean():4.2f}")
    # regrow larger for settings whose modal answer is 3
    modal3 = [k for k, v in table.items() if np.bincount(v, minlength=10).argmax() == 3]
    print(f"\nB. Regrow larger (cap 2,000 blocks, 240,000 ticks) for the {len(modal3)} settings whose usual answer is 3  [numerical]")
    jobs2 = [(k[0], k[1], k[2], k[3], 7777 + s + 100 * i, 2000, 240000) for i, k in enumerate(modal3) for s in range(8)]
    if jobs2:
        with Pool(4) as pool:
            res2 = pool.map(universe, jobs2, chunksize=1)
        t2 = {}
        for D, W, h, branch, big, left, Ls in res2:
            t2.setdefault((D, W, h, branch), []).append(big)
        for key in sorted(t2):
            b = np.array(t2[key])
            print(f"   {key}: large directions per universe {sorted(b.tolist())}; share still 3: {np.mean(b == 3):.2f}")
