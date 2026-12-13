"""
02  Grow toy universes with a pole that can point anywhere   (Phase 17, main runs)

Grid and pass criterion: PREREGISTRATION.md (committed before this script was run).
Writes 02_growth_results.json (every universe's final sizes) and 02_growth_output.txt (one line per
setting: the share of universes ending with 0, 1, 2, ... directions above 30 blocks).
Labels: every line is numerical (toy model).
"""
import os, sys, json, itertools, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from atools import Body, screw, universe, count_large, Tee

HS = (0.003, 0.008, 0.02)
EPS = (1e-3, 1e-2, 1e-1)
DS = (5, 9, 12)
RULERS = (1, 10)
STARTS = ("one", "wide")
CONFIGS = [("fixed", 0.0, "axis", True), ("fixed", 0.0, "haar", True)]
CONFIGS += [("turns", r, "haar", True) for r in (1e-4, 1e-3, 1e-2, 1e-1)]
CONFIGS += [("stretch", k, "haar", True) for k in (0.01, 0.1, 1.0, 10.0)]
CONFIGS += [("tension", r, "haar", True) for r in (1e-4, 1e-3, 1e-2, 1e-1)]
CONFIGS += [("follow", 1.0, "haar", True), ("follow", 1.0, "haar", False)]

BODY = Body(screw())


def run(job):
    (rule, par, frame0, gate), eps, D, ruler, start = job
    res = []
    for hi, h in enumerate(HS):
        for s in range(16):
            seed = 100000 * hi + 1000 * D + s
            L, stopped = universe(D, h, rule, par, eps, ruler, start, seed, BODY, gate=gate,
                                  frame0=frame0)
            res.append([h, L.tolist(), bool(stopped)])
    return job, res


def label(cfg):
    rule, par, frame0, gate = cfg
    s = rule
    if rule == "fixed":
        s += " (on axes)" if frame0 == "axis" else " (random direction)"
    elif rule == "follow":
        s += " (gate on)" if gate else " (gate off)"
    else:
        s += f" {par:g}"
    return s


def summarize(res):
    k = np.array([count_large(r[1]) for r in res])
    return "  ".join(f"{v}:{np.mean(k == v):.2f}" for v in sorted(set(k.tolist())))


if __name__ == "__main__":
    jobs = list(itertools.product(CONFIGS, EPS, DS, RULERS, STARTS))
    # the exact cases do not depend on eps beyond the first value
    jobs = [j for j in jobs if not ((j[0][0] == "fixed" and j[0][2] == "axis") or not j[0][3]) or j[1] == EPS[1]]
    jobs.sort(key=lambda j: -(j[2] * (10 if j[0][0] in ("turns", "tension") else 1)))
    t0 = time.time()
    part = os.path.join(HERE, "02_growth_partial.jsonl")
    results = {}
    if os.path.exists(part):                      # resume an interrupted run
        for line in open(part):
            k, v = json.loads(line)
            results[k] = v
    todo = [j for j in jobs if repr(j) not in results]
    with Pool(4) as pool, open(part, "a") as fpart:
        for n, (job, res) in enumerate(pool.imap_unordered(run, todo)):
            results[repr(job)] = res
            fpart.write(json.dumps([repr(job), res]) + "\n")
            fpart.flush()
            if n % 25 == 0:
                print(f"{n+1}/{len(todo)} done, {time.time()-t0:.0f}s", flush=True)
    json.dump(results, open(os.path.join(HERE, "02_growth_results.json"), "w"))
    out = Tee(os.path.join(HERE, "02_growth_output.txt"))
    out("Share of universes ending with k directions above 30 blocks (k:share), 48 per line.")
    out("Branch A (rigid small directions), the screw pole.")
    for cfg in CONFIGS:
        out()
        out(f"== {label(cfg)} ==")
        for eps in EPS:
            for start in STARTS:
                for ruler in RULERS:
                    for D in DS:
                        key = repr((cfg, eps, D, ruler, start))
                        if key not in results:
                            continue
                        out(f"   eps {eps:g}  start {start:4s}  ruler {ruler:2d}  D {D:2d}:  {summarize(results[key])}")
    out(f"\n(total time {time.time()-t0:.0f}s on 4 CPUs)")
