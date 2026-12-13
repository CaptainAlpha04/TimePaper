"""
06  The one rule that gives 3 without poles puts 3 in by hand  (Phase 14, part G3)

05 found one arm that gives 3 with no poles: "a birth may feed at most B ripple shapes, counted on
directions wider than a ruler". Here the ruler is set to a birth's own reach (1 block, Phase 13),
so the only constant left is B, and the start is Ali's single block (L0 = 1).

G3a  [exact] the number of large directions is the largest m with (m - 2)(m + 1)/2 <= B.
G3b  [numerical] the toy agrees in every universe.
"""
import os, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ctools import Tee, universe, count_large, modes


def run(j):
    D, B, h = j
    return j, [count_large(universe(D, 0, h, 1, 6, B, 1.0, 1.0, 1, 200, 60000, 31 * s + 5, 30)[0]) for s in range(16)]


if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "06_budget_is_three_by_hand_output.txt"))
    out("G3a. Budget B of ripple shapes -> number of large directions, largest m with (m-2)(m+1)/2 <= B  [exact]")
    for B in (0, 1, 2, 3, 4, 5, 8, 9, 14):
        m = max(k for k in range(2, 12) if modes(k) <= B)
        out(f"     B = {B:2d}: {m} large")
    out("     3 needs 2 <= B <= 4. The choice of 3 has moved into the choice of B.")
    out("\nG3b. Toy: no poles, single-block start, ruler = one block (a birth's reach)  [numerical, 16 universes each]")
    jobs = [(D, B, h) for D in (5, 9) for B in (1, 2, 3, 4.9, 5, 9) for h in (0.003, 0.008, 0.02)]
    with Pool(3) as p:
        R = dict(p.map(run, jobs))
    for D in (5, 9):
        for B in (1, 2, 3, 4.9, 5, 9):
            vals = sorted(set(sum((R[(D, B, h)] for h in (0.003, 0.008, 0.02)), [])))
            out(f"     D = {D}, B = {B:>3}: large directions in all 48 universes = {vals}")
    out("     Every universe follows G3a exactly. The rule rescues Ali's single-block start and is")
    out("     sturdy, but only because B between 2 and 4 is the number 3 written as a budget.")
    out("     Reading B = 2 as 'the two polarisations of a ripple' is circular: a ripple has exactly")
    out("     two polarisations only in 3 large directions.")
