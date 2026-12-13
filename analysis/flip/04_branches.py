"""
04  Alternate branches: flips per birth, number of states, number of poles, what "polarity" means,
    and where the pole sits  (Phase 15, part D)

Each branch is mapped to a birth gate by the results of parts A and B, then run in the toy
universe (D = 9 small directions to start, no wound poles). Columns: share of 32 universes ending
with exactly 3 large directions, from one block (ruler 1) and from 2-6 blocks (ruler 5, so the
start is not frozen by the rule of part C), and the most common final count.

Counting route (assumption P1, Phase 14: a birth must feed every ripple shape on the wide
directions; B = most shapes one birth can feed, from part A):
  two-state pole, one flip per birth        B = 2 (sigma_x, sigma_y)
  same pole flips twice per birth           B = 2 (the same two channels; net turn 0)
  2 / 3 different poles flip per birth      B = 4 / 6
  3 / 4 states                              B = 6 / 12
  pole whose two states are its two ends    B = 1 per pole (no turn: one shape, part A2)
  ... with 2 / 4 such poles per birth       B = 2 / 4
  time pole, or no flip at all              B = 0 (no ripple)
Symmetry route (assumption P2: a flip must be a rotation-respecting change of the pole's state):
  screw thread along a big direction (any number of handedness levels, any flips per birth,
  flips that cancel): every flip vertex carries turn, so left and right must stay distinct:
  gate 8 (part B1)
  screw thread with energy per length (tension): gate 8 with births along it forbidden
  pole whose two states are its ends: the flip is rotation-respecting in any number of
  directions (part A2): no ceiling
  time pole: feeds no ripple, so births that need ripples stop (B = 0)
Labels: the gate for each branch is exact given its route's assumption; the outcome is numerical.
"""
import os, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ftools import Tee, universe, count_large

BR = [
    ("P1", "two states, one flip per birth", 6, 2.0, 0),
    ("P1", "same pole flips twice per birth", 6, 2.0, 0),
    ("P1", "two poles flip per birth", 6, 4.0, 0),
    ("P1", "three poles flip per birth", 6, 6.0, 0),
    ("P1", "three-state pole", 6, 6.0, 0),
    ("P1", "four-state pole", 6, 12.0, 0),
    ("P1", "two ends (no turn), 1 pole", 6, 1.0, 0),
    ("P1", "two ends, 2 poles per birth", 6, 2.0, 0),
    ("P1", "two ends, 4 poles per birth", 6, 4.0, 0),
    ("P1", "time pole / no flip", 6, 0.0, 0),
    ("P2", "screw thread, big direction", 8, 0.0, 0),
    ("P2", "screw thread with tension", 8, 0.0, 1),
    ("P2", "two ends (no turn)", 0, 0.0, 0),
    ("P2", "time pole", 6, 0.0, 0),
]


def run(job):
    idx, L0, par2 = job
    _, _, g, B, tens = BR[idx]
    res = []
    for h in (0.003, 0.008):
        for s in range(16):
            L, t, t3 = universe(9, 0, h, g, B, par2, 0, tens, 1.0, L0, 200, 60000, 131 * s + 17, 30)
            res.append(count_large(L))
    return job, res


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "04_branches_output.txt"))
    jobs = [(i, L0, par2) for i in range(len(BR)) for (L0, par2) in ((1, 1.0), (0, 5.0))]
    with Pool(4) as p:
        R = dict(p.map(run, jobs))
    out("D. Branches  [gate: exact given the route's assumption; outcome: numerical, 32 universes each]")
    out("   route | branch                              | gate        | 3 large: one block / 2-6 blocks | usual end")
    for i, (route, name, g, B, tens) in enumerate(BR):
        a = np.array(R[(i, 1, 1.0)]); b = np.array(R[(i, 0, 5.0)])
        gname = {0: "none", 6: f"budget {B:g}", 8: "hand" + ("+tens" if tens else "")}[g]
        vals, cnt = np.unique(np.concatenate([a, b]), return_counts=True)
        out(f"   {route:5s} | {name:35s} | {gname:11s} | {np.mean(a == 3):.2f} / {np.mean(b == 3):.2f}" + " " * 18 + f"| {vals[np.argmax(cnt)]}")
    out("")
    out("   Counting route: 3 for one or two two-state poles per birth (B = 2 or 4) and for 2-4")
    out("   two-ends poles; more states or more poles give 4 or 5. The '2' is real only if exactly one")
    out("   two-state pole flips per birth (or two).")
    out("   Symmetry route: 3 for every screw-thread branch whose thread can stretch; the number of")
    out("   states and flips per birth do not matter (the circle of rotations does the work). A thread")
    out("   with tension stops at 2 (no ripples there, so no 3D). Two-ends poles give no ceiling.")
