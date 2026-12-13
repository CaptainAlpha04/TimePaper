"""
04  Growing toy universes with each pole shape's own computed gate  (Phase 16, part D)

The toy universe of Phases 10-15 (stools.universe, a copy of analysis/flip/ftools.universe).
The only change from Phase 15: the gate is no longer gate 8 with its hand-written "more than 2 wide
directions -> blocked". It is the table that 03_gate_tables.py computed for each pole shape from
the orbit search, so the shape's own symmetry decides when births stop. A line reads: the share of
universes ending with 0, 1, 2, ... directions larger than 30 blocks.

D1  [numerical] standard runs, D = 5, 9, 12, one-block start (Ali) and 2-6 block starts,
    h = 0.003 / 0.008 / 0.02 (48 universes per line).
D2  [numerical] slow growth, D = 9, h = 0.001 and 0.0005.
D3  [numerical] the ruler that defines "wide": 1, 3, 10 blocks, D = 9.
D4  [numerical] with Phase 10's wound poles (W = 1), D = 9.
Labels: every line is numerical (toy model). The tables themselves are numerical (orbit search).
"""
import os, sys
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from stools import universe, count_large, Tee

with np.load(os.path.join(HERE, "gate_tables.npz")) as _z:
    Z = {k: _z[k].copy() for k in _z.files}
KEYS = [k.strip() for k in open(os.path.join(HERE, "gate_tables_keys.txt")) if k.strip()]


def npzkey(k):
    return k.replace("|", "__").replace(" ", "_").replace(",", "").replace("(", "").replace(")", "")


def table(setting, D):
    if setting == "no gate":
        return np.ones((D + 1, 2), dtype=np.int64), 0
    name, branch, rule = setting.split("|")
    return Z[npzkey(f"{name}|{branch}|{rule}|{D}")].astype(np.int64), 1


SETTINGS = ["no gate",
            "thread end|A|wide-first",
            "planar spiral|A|wide-first",
            "screw (twist)|A|wide-first",
            "screw (twist)|A|fixed",
            "trefoil|A|wide-first",
            "twisted sheet|A|wide-first",
            "generic body, span 5|A|wide-first",
            "frame of every direction|A|wide-first",
            "screw (twist)|B|wide-first",
            "charge route|-|-"]


def run(job):
    setting, D, W, h, L0, par2, T = job
    tab, use = table(setting, D)
    res = []
    for s in range(16):
        L, t, t3 = universe(D, W, h, tab, use, par2, 0, 1.0, L0, 200, T, 97 * s + 11 + 7 * D, 30)
        res.append(count_large(L))
    return job, res


def fmt(res):
    res = np.array(res)
    return "  ".join(f"{k}:{np.mean(res == k):.2f}" for k in sorted(set(res.tolist())))


def label(s):
    return s.replace("|", " ").replace(" wide-first", "").replace(" -", "")


if __name__ == "__main__":
    out = Tee(os.path.join(HERE, "04_growth_output.txt"))
    jobs = []
    for st in SETTINGS:
        for D in (5, 9, 12):
            for L0 in (1, 0):
                for h in (0.003, 0.008, 0.02):
                    jobs.append((st, D, 0, h, L0, 1.0, 60000))
    slow = ["no gate", "thread end|A|wide-first", "screw (twist)|A|wide-first", "trefoil|A|wide-first",
            "twisted sheet|A|wide-first", "charge route|-|-"]
    for st in slow:
        for h in (0.001, 0.0005):
            for L0 in (1, 0):
                jobs.append((st, 9, 0, h, L0, 1.0, 120000))
    for st in ("screw (twist)|A|wide-first", "twisted sheet|A|wide-first", "charge route|-|-"):
        for par2 in (1.0, 3.0, 10.0):
            for L0 in (1, 0):
                jobs.append((st, 9, 0, 0.008, L0, par2, 60000))
    for st in ("no gate", "screw (twist)|A|wide-first", "twisted sheet|A|wide-first", "charge route|-|-"):
        for L0 in (1, 0):
            for h in (0.003, 0.008):
                jobs.append((st, 9, 1, h, L0, 1.0, 60000))
    with Pool(4) as p:
        R = dict(p.map(run, jobs))

    out("D1. Standard runs: share of universes by number of large directions (48 per line)  [numerical]")
    for st in SETTINGS:
        for D in (5, 9, 12):
            for L0 in (1, 0):
                agg = sum((R[(st, D, 0, h, L0, 1.0, 60000)] for h in (0.003, 0.008, 0.02)), [])
                start = "one block " if L0 == 1 else "2-6 blocks"
                out(f"    {label(st):30s} D = {D:2d}, start {start}: {fmt(agg)}")
    out("\nD2. Slow growth, D = 9 (16 per line)  [numerical]")
    for st in slow:
        for h in (0.001, 0.0005):
            for L0 in (1, 0):
                start = "one block " if L0 == 1 else "2-6 blocks"
                out(f"    {label(st):30s} h = {h:<6}, start {start}: {fmt(R[(st, 9, 0, h, L0, 1.0, 120000)])}")
    out("\nD3. Ruler that defines wide, D = 9, h = 0.008 (16 per line)  [numerical]")
    for st in ("screw (twist)|A|wide-first", "twisted sheet|A|wide-first", "charge route|-|-"):
        for par2 in (1.0, 3.0, 10.0):
            for L0 in (1, 0):
                start = "one block " if L0 == 1 else "2-6 blocks"
                out(f"    {label(st):30s} ruler {par2:4.0f}, start {start}: {fmt(R[(st, 9, 0, 0.008, L0, par2, 60000)])}")
    out("\nD4. With Phase 10's wound poles W = 1, D = 9 (32 per line)  [numerical]")
    for st in ("no gate", "screw (twist)|A|wide-first", "twisted sheet|A|wide-first", "charge route|-|-"):
        for L0 in (1, 0):
            agg = sum((R[(st, 9, 1, h, L0, 1.0, 60000)] for h in (0.003, 0.008)), [])
            start = "one block " if L0 == 1 else "2-6 blocks"
            out(f"    {label(st):30s} start {start}: {fmt(agg)}")
    out("\nReading: from a one-block start the final number of large directions equals the span of the")
    out("pole shape: flat curl 2, twist, knot or turned thread 3, twisted sheet 4, generic body its own")
    out("span. The thread end never stops growth (D - 1, the last direction is its own thread). The number")
    out("has moved from the gate into the choice of shape. Starts wider than one block freeze for every")
    out("handed shape, as in Phase 15. Branch B (reflectable small circles) freezes from any start.")
