"""
01  Can energy conservation replace the 'born empty' rule? (the orderly start, part a)

Phase 9c: the arrow of time survives only if every new block is born empty; copy births weaken
it tenfold and random births kill it. That was an assumption. Here the content has a conserved,
positive energy (HPP lattice gas: particle number), and we let the birth rule run wild.

Start: a 64 x 64 torus at equilibrium (each channel filled with chance 0.3, the HPP equilibrium).
Growth: on average h x L new rows and h x L new columns per step (h = 0.004), at random places,
until the grid is ~3x wider. The arrow is the coarse-entropy production between births (birth
jumps excluded), per block per step.

Named birth rules:
  blank      new blocks empty                                   (conserves energy)
  move       new line takes the particles of the line before it that move toward it (stretching)
  split      new line takes every second block's particles from the line before it
  copy       new line is a copy of the line before it           (creates energy)
  random     new line filled at random with the mean density    (creates energy, adds information)
  fixed      new line in one fixed pattern (E+W channels full)   (creates energy, adds no information)

Wild families (rules drawn at random, 40 of each):
  conserving: the 12 channels of (left line, new line, right line) at each place are permuted by a
              fixed random permutation (new line starts empty). Deterministic, local, conserves energy.
  free:       the new block's 4 channels are a fixed random function (16 -> 16 table) of the left
              neighbour's 4 channels. Deterministic and local; energy is not conserved.

Labels: numerical (all); the two facts behind it are Lean (proofs/lean/BirthRule.lean:
`vacuum_birth_empty`, `uneven_spread_lowers`).
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from btools import step, coarse

L0, RHO, H, P = 96, 0.3, 0.002, 8
T = 500


def make_rule(kind, rng):
    if kind == "conserving":
        return ("conserving", rng.permutation(10))
    if kind == "free":
        return ("free", rng.random(16) < rng.random())
    return (kind, None)


def lines_at(g, axis, pos):
    """Return views (as copies) of lines pos-2, pos-1, pos, pos+1 along `axis` (0 = rows, 1 = columns)."""
    L = g.shape[axis]
    return [np.take(g, (pos + k) % L, axis=axis).copy() for k in (-2, -1, 0, 1)]


def new_line(g, axis, pos, rule, rng):
    kind, par = rule
    l2, l1, r1, r2 = lines_at(g, axis, pos)
    new = np.zeros_like(l1)
    if kind == "blank":
        pass
    elif kind == "split":                       # new line takes every second particle of the line before it
        new[::2] = l1[::2]; l1[::2] = False
    elif kind == "share":                       # takes even blocks from the left line, odd from the right
        new[::2] = l1[::2]; l1[::2] = False
        new[1::2] = r1[1::2]; r1[1::2] = False
    elif kind == "copy":
        new = l1.copy()
    elif kind == "random":
        new = rng.random(new.shape) < g.mean()
    elif kind == "fixed":
        new[::2] = True
    elif kind == "conserving":                  # fixed random permutation of 5 lines x 2 blocks
        n2 = len(new) // 2 * 2
        st = np.stack([l2, l1, new, r1, r2])[:, :n2].reshape(5, n2 // 2, 2)
        st = st.transpose(1, 0, 2).reshape(n2 // 2, 10)[:, par].reshape(n2 // 2, 5, 2).transpose(1, 0, 2).reshape(5, n2)
        l2[:n2], l1[:n2], new[:n2], r1[:n2], r2[:n2] = st
    elif kind == "free":                        # fixed random function of 4 neighbouring bits
        code = l1.astype(int) + 2 * l2 + 4 * np.roll(l1, 1) + 8 * np.roll(l1, -1)
        new = par[code]
    return (l2, l1, r1, r2), new


def grow(g, rule, rng):
    for axis in (0, 1):
        k = rng.poisson(H * g.shape[axis])
        for _ in range(k):
            L = g.shape[axis]
            pos = int(rng.integers(2, L - 1))
            nb, new = new_line(g, axis, pos, rule, rng)
            g = g.copy()
            for kk, line in zip((-2, -1, 0, 1), nb):
                idx = [slice(None)] * 2; idx[axis] = (pos + kk) % L
                g[tuple(idx)] = line
            g = np.insert(g, pos, new, axis=axis)
    return g


def run(job):
    rule, seed = job
    rng = np.random.default_rng(seed)
    g = rng.random((L0, L0)) < RHO
    t = 0
    for _ in range(40):
        g = step(g, t); t += 1
    N0 = g.sum()
    prod = 0.0; blocks_steps = 0
    for i in range(T):
        g = grow(g, rule, rng)
        s0, _, _ = coarse(g, P)
        g = step(g, t); t += 1
        s1, smax, _ = coarse(g, P)
        if i >= T // 2:
            prod += s1 - s0
            blocks_steps += g.size
    s, smax, _ = coarse(g, P)
    # equilibrium floor: same particles shuffled at random over the same grid
    sh = rng.permutation(g.ravel()).reshape(g.shape)
    s_eq, smax_eq, _ = coarse(sh, P)
    return dict(prod=prod / blocks_steps, gap=(smax - s) / g.size, gap_eq=(smax_eq - s_eq) / g.size,
                dN=g.sum() / N0 - 1, L=g.shape[0])


def summarize(name, rs):
    p = np.array([r["prod"] for r in rs]); gf = np.array([r["gapfrac"] for r in rs]); dn = np.array([r["dN"] for r in rs])
    return p.mean(), p.std() / np.sqrt(len(p)), gf.mean(), dn.mean()


def table(jobs, res):
    by = {}
    for (rule, _), r in zip(jobs, res):
        by.setdefault(rule[0], []).append(r)
    return by


def stats(rs):
    p = np.array([r["prod"] for r in rs]); x = np.array([r["gap"] - r["gap_eq"] for r in rs]); dn = np.array([r["dN"] for r in rs])
    return p.mean(), p.std() / np.sqrt(len(p)), x.mean(), x.std() / np.sqrt(len(x)), dn.mean()


if __name__ == "__main__":
    named = ["blank", "split", "share", "copy", "random", "fixed"]
    jobs = [((k, None), 100 + s) for k in named for s in range(8)]
    with Pool(4) as pool:
        res = pool.map(run, jobs)
    by = table(jobs, res)
    print("A. Named birth rules (8 universes each; grid grows from 96 to ~%d wide)  [numerical]" % by["blank"][0]["L"])
    print("   'missing entropy' = how far below equilibrium the universe sits because of births, in nats per block,")
    print("   after subtracting the floor of a shuffled (equilibrium) copy. 'arrow' = entropy production per block")
    print("   per step between births (second half of the run).")
    print("   rule     | missing entropy (x1e-3)  | arrow (x1e-6)     | energy created (fraction of start)")
    ref = {}
    for k in named:
        pm, pe, xm, xe, dn = stats(by[k]); ref[k] = xm
        print(f"   {k:8s} | {xm*1e3:7.2f} +- {xe*1e3:5.2f}        | {pm*1e6:6.2f} +- {pe*1e6:5.2f}   | {dn:+.2f}")

    sig1 = np.std([r["gap"] - r["gap_eq"] for r in by["blank"]])
    print(f"   one-universe noise (spread of the 8 blank universes): {sig1*1e3:.2f} x1e-3")
    rng = np.random.default_rng(7)
    wild = [make_rule("conserving", rng) for _ in range(40)] + [make_rule("free", rng) for _ in range(40)]
    jobs = [(r, 500 + i) for i, r in enumerate(wild)]
    with Pool(4) as pool:
        res = pool.map(run, jobs)
    print("\nB. Wild birth rules, 40 drawn at random in each family (1 universe each)  [numerical]")
    for fam in ("conserving", "free"):
        rs = [r for (rule, _), r in zip(jobs, res) if rule[0] == fam]
        x = np.array([r["gap"] - r["gap_eq"] for r in rs]); dn = np.array([r["dN"] for r in rs])
        print(f"   {fam:10s}: missing entropy min {x.min()*1e3:6.2f}, median {np.median(x)*1e3:6.2f}, max {x.max()*1e3:6.2f} (x1e-3);"
              f" below 1/4 of blank: {np.sum(x < ref['blank']/4)}/40; clearly below equilibrium floor (< -2 x noise): {np.sum(x < -2*sig1)}/40;"
              f" energy created median {np.median(dn):+.2f}")
        if fam == "free":
            dens = np.array([r["dN"] for r in rs])
            order = np.argsort(x)
            print("      weakest five (missing entropy x1e-3, energy created):",
                  ", ".join(f"({x[i]*1e3:.2f}, {dens[i]:+.2f})" for i in order[:5]))
            print("      strongest five:", ", ".join(f"({x[i]*1e3:.2f}, {dens[i]:+.2f})" for i in order[-5:]))
