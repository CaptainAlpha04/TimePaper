"""
07  Does the size or symmetry of the per-block tensor force a number of dimensions?

Phase 7: each block must hold the full symmetric tensor (the metric). In D spacetime
dimensions it has D(D+1)/2 numbers; D are coordinate freedom, D more are fixed by constraints,
leaving D(D-3)/2 wave polarizations. We list every counting fact that singles out one
dimension and ask whether it is a mechanism or a coincidence.

Part A (exact). Counting table for D = 2..11.
Part B (numerical check). Swirls: a rotation in d space dimensions is an antisymmetric
d x d matrix with d(d-1)/2 numbers. It is described by an axis (a vector, like Ali's arrow)
only when d(d-1)/2 = d, i.e. d = 3. Random rotations: dimension of the fixed (axis) space.
Part C (red team). The 'neighbours = tensor numbers' coincidence: a cubic grid block has 2d
neighbours and a symmetric spatial tensor has d(d+1)/2 numbers, equal only for d = 3. Is it
a mechanism? Count links per block and simplices instead.

Labels: exact (counting), numerical (B), published (cross products: Massey 1983; knots:
classical knot theory; dimensions of couplings: standard power counting).
"""
import numpy as np, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s3tools import Tee

if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "07_tensor_rank_output.txt"))
    out("A. Counting table, spacetime D = d + 1  [exact]")
    out("   D  d   tensor  gauge+constraints  waves   swirl planes vs axes   2-form dual   [Newton G]  [Maxwell e^2]")
    for D in range(2, 12):
        d = D - 1
        out(f"   {D:2d} {d:2d}  {D*(D+1)//2:6d}  {2*D:10d}         {max(D*(D-3)//2, 0):5d}   "
            f"{d*(d-1)//2:5d} vs {d:2d}{' (equal)' if d*(d-1)//2 == d else '        '}   "
            f"{'2 <-> ' + str(D-2) + '-form':12s}{' self' if D == 4 else '     '}   {2-D:+4d}        {4-D:+4d}")
    out("   [x] = mass dimension of the coupling; 0 means scale-free (renormalizable by power counting).")
    out("   Singled out: swirl = axis only at d = 3; 2-forms self-dual and Maxwell scale-free only at D = 4;")
    out("   waves need D >= 4; Newton's G is scale-free only at D = 2.")
    out("")
    out("B. Random rotations: dimension of the fixed space (axis) of a random antisymmetric matrix  [numerical]")
    rng = np.random.default_rng(7)
    for d in range(2, 9):
        null = []
        for _ in range(200):
            M = rng.normal(size=(d, d)); M = M - M.T
            s = np.linalg.svd(M, compute_uv=False)
            null.append(int(np.sum(s < 1e-9*s.max())))
        k = int(np.round(np.mean(null)))
        out(f"   d = {d}: fixed directions {k}   numbers in a swirl {d*(d-1)//2:2d}   "
            + ("one axis carries it all (swirl = pole)" if d == 3 else
               "one number (a sense); its axis would stick out of space" if d == 2 else
               "axis exists but the swirl has more numbers than the axis" if k == 1 else
               "no axis: a swirl turns planes, not around a pole"))
    out("   A swirl that can be drawn as a pole with a sense (like Ali's 1D arrow) exists only in 3D.")
    out("   This fixes d = 3 if one demands it; the demand is a model choice, not a derivation.")
    out("")
    out("C. Red team of the neighbours coincidence  [exact]")
    out("   d   cubic: neighbours 2d  links owned per block d   tensor d(d+1)/2   simplex edges d(d+1)/2")
    for d in range(1, 8):
        out(f"   {d}        {2*d:3d}                {d:3d}               {d*(d+1)//2:3d}              {d*(d+1)//2:3d}")
    out("   2d = d(d+1)/2 only at d = 3, but each link is shared by two blocks, so a block owns d links,")
    out("   which matches the tensor only at d = 1. And a simplex always has exactly as many edges as the")
    out("   tensor has numbers (that is why Regge calculus works in every dimension). Coincidence, not a mechanism.")
    out("")
    out("D. Other dimension-specific facts, and whether Ali's model uses them  [published]")
    out("   cross product of two vectors exists only in d = 3 and 7 (Massey 1983): picks 3 or 7, not 3")
    out("   circles can be knotted only in d = 3: picks 3, but only for line-like objects. A swirl core in")
    out("   d dims is (d-2)-dimensional, and codimension-2 knots exist in every d, so knotted swirls do not pick 3")
    out("   2-form self-duality, scale-free Maxwell, chiral split of gravity: pick D = 4 (d = 3), but each is")
    out("   a property of fields living on the grid; the grid rule works the same in every D (Phase 8).")
    out("Reading: the block tensor's size follows the dimension; it does not set it. The only counting facts that")
    out("pick 3 need an extra demand (swirls are poles; strings knot), each a model choice.")
    out("")
    out("E. Check of forman_flat on real grids: augmented Forman curvature of an edge of the d-dim torus grid  [numerical]")
    import itertools
    for d in range(1, 5):
        Lg = 6
        pts = list(itertools.product(range(Lg), repeat=d)); ix = {p: i for i, p in enumerate(pts)}
        nb = [set() for _ in pts]
        for p, i in ix.items():
            for a in range(d):
                q = list(p); q[a] = (q[a] + 1) % Lg; j = ix[tuple(q)]; nb[i].add(j); nb[j].add(i)
        u, v = 0, next(iter(nb[0]))
        tri = len(nb[u] & nb[v])
        sq = sum(1 for x in nb[u] - {v} for y in nb[v] - {u} if x != y and y in nb[x])
        F = 4 - len(nb[u]) - len(nb[v]) + 3*tri + 2*sq
        out(f"   d = {d}: degree {len(nb[u])}, triangles {tri}, squares {sq}, curvature {F}")
    out("   Flat in every dimension: requiring a flat (vacuum) network does not choose d (Lean: forman_flat).")
