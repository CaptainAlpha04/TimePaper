"""
07  Which side sets the number? A control with made-up thresholds.

The tensor count says a wave along i needs at least 2 across-directions (n_T >= 2, so 3 in
all). Replace that with a made-up demand of n_T >= 1, 2, 3 or 4 (control gate 5) and keep the
poles as they are. If the final number of large directions follows the demand (2, 3, 4, 5),
the number comes from the ripple side and the poles only keep the rest small. If it stays at
3 whatever the demand, the poles set it.

D = 9, W = 2, start 3 blocks, c = 0.5, extent ruler, 24 universes, 240,000 ticks, expansion
continuing (batched births). Labels: numerical.
"""
import numpy as np, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqtools import universe, count_large, Tee


def run(job):
    D, h, need = job
    b = [count_large(universe(D, 2, h, 5, 1, 0.5, float(need), 3, 10**9, 240000, 999 + 7 * s, 0.0, 3.0, 2000)[0])
         for s in range(24)]
    return job, b


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "07_which_side_sets_three_output.txt"))
    jobs = [(D, h, need) for D in (9, 10) for h in (0.003, 0.012, 0.03) for need in (1, 2, 3, 4)]
    with Pool(4) as p:
        res = dict(p.map(run, jobs, chunksize=1))
    out("Final number of large directions when the gate demands n_T across-directions  [numerical]")
    out("   (n_T = 2 is the real tensor count; 1, 3, 4 are made up)")
    for D in (9, 10):
        for h in (0.003, 0.012, 0.03):
            row = []
            for need in (1, 2, 3, 4):
                b = np.array(res[(D, h, need)])
                vals, cnt = np.unique(b, return_counts=True)
                row.append(f"n_T>={need}: usual {vals[np.argmax(cnt)]} ({cnt.max()}/24)")
            out(f"   D={D} h={h:5.3f}: " + "; ".join(row))
