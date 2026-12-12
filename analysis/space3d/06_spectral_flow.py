"""
06  Spectral dimension flowing with scale: does it say anything about why space is 3D?

The spectral dimension ds(sigma) is read from how fast a diffusing particle (a random walker)
forgets its start: return probability P(sigma) ~ sigma^(-ds/2). In several quantum-gravity
approaches ds runs from 4 at large scales to about 2 at small scales (CDT: Ambjorn,
Jurkiewicz, Loll 2005; asymptotic safety: Lauscher, Reuter 2005; Horava 2009; review Carlip 2017).

Part A (exact). Ali's grid. The Phase 7 update next = F(now) - previous is a wave equation on a
regular grid of blocks; its Euclidean version is the grid Laplacian in D = d + 1 dimensions, whose
heat kernel is exact: P(sigma) = [exp(-2 sigma) I_0(2 sigma)]^D. What does ds do?

Part B (numerical integral; published formula). Modified dispersion omega^2 = k^2 + l^4 k^6 etc.
(Horava's z): ds_UV = 1 + d/z. What block rule would Ali's grid need to flow to 2?

Part C (numerical). Random-walk ds at several scales on networks: 3D grid, randomly sprinkled
3D blocks (random geometric network).

Part D (exact arithmetic). Two published UV rules and what they would select:
  asymptotic safety ds_UV = D/2; Horava with power-counting renormalizable z = d: ds_UV = 2 for all d.
"""
import numpy as np, os, sys
from scipy.special import ive
from scipy.integrate import quad
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s3tools import to_csr, spectral, Tee

def ds_lattice(D, sig):
    lnP = lambda s: D*np.log(ive(0, 2*s))
    h = 1e-4
    return -2*(lnP(sig*np.exp(h)) - lnP(sig*np.exp(-h)))/(2*h)

def lnP_disp(d, z, sig, l=1.0):
    # P = int d^dk domega exp(-sig(omega^2 + k^2 + l^(2z-2) k^(2z))) ~ sig^-1/2 * int k^(d-1) exp(-sig E(k)) dk
    f = lambda k: k**(d - 1)*np.exp(-sig*(k**2 + (l**(2*z - 2))*k**(2*z)))
    kmax = 30.0/np.sqrt(sig) if sig >= 1 else 30.0/sig**(0.5/z) + 30
    val, _ = quad(f, 0, kmax, limit=400)
    return -0.5*np.log(sig) + np.log(val)

def ds_disp(d, z, sig):
    h = 1e-3
    return -2*(lnP_disp(d, z, sig*np.exp(h)) - lnP_disp(d, z, sig*np.exp(-h)))/(2*h)

if __name__ == "__main__":
    out = Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), "06_spectral_flow_output.txt"))
    out("A. Ali's regular grid, Euclidean heat kernel, exact  [exact]")
    sigs = [0.01, 0.1, 0.3, 1, 3, 10, 100, 1000]
    out("   scale sigma (blocks^2):  " + "  ".join(f"{s:>6g}" for s in sigs))
    for D in (2, 3, 4, 5):
        out(f"   D = {D} (space {D-1}+1):     " + "  ".join(f"{ds_lattice(D, s):6.2f}" for s in sigs))
    out("   Large scales read D; near one block it overshoots, and below the block scale ds falls to 0, not 2.")
    out("   A grid has a smallest step,")
    out("   so a walker that has taken less than one step has not left home: ds -> 0.")
    out("")
    out("B. Continuum with dispersion omega^2 = k^2 + l^(2z-2) k^(2z), d = 3, l = 1  [numerical integral; ds_UV = 1 + d/z published]")
    sigs = [1e-6, 1e-4, 1e-2, 1, 1e2, 1e3]
    out("   scale sigma:   " + "  ".join(f"{s:>7g}" for s in sigs))
    for z in (1, 2, 3):
        out(f"   z = {z}:         " + "  ".join(f"{ds_disp(3, z, s):7.2f}" for s in sigs) + f"    (1 + d/z = {1 + 3/z:.2f})")
    out("   To flow 4 -> 2 the block rule would need a term reaching like k^6 (z = 3) at scales above")
    out("   the block size. Ali's nearest-neighbour rule has z = 1. Adding z = 3 is a model choice.")
    out("")
    out("C. Random-walk spectral dimension at short / middle / long walks (4-16, 16-64, 64-200 steps)  [numerical]")
    rng = np.random.default_rng(6)
    L = 22
    idx = np.arange(L**3).reshape(L, L, L)
    adj = [[] for _ in range(L**3)]
    for ax in range(3):
        a = idx; b = np.roll(idx, -1, axis=ax)
        for i, j in zip(a.ravel(), b.ravel()):
            adj[i].append(j); adj[j].append(i)
    out(f"   3D grid (torus 22^3)          " + " / ".join(f"{x:.2f}" for x in spectral(to_csr(adj), rng)))
    for k in (6, 12):
        pts = rng.random((12000, 3))
        tree = cKDTree(pts, boxsize=1.0)
        dd, ii = tree.query(pts, k=k + 1)
        adj = [set() for _ in range(len(pts))]
        for i in range(len(pts)):
            for j in ii[i, 1:]:
                adj[i].add(int(j)); adj[int(j)].add(i)
        out(f"   sprinkled 3D, {k:2d} nearest     " + " / ".join(f"{x:.2f}" for x in spectral(to_csr([list(s) for s in adj]), rng)))
    out("   Grids and sprinklings read 3 at long walks and less at short ones (lattice effect), with no")
    out("   plateau at 2. The 2 found in CDT and other approaches comes from their own dynamics.")
    out("")
    out("D. What the published small-scale rules would select  [exact arithmetic; premises published]")
    out("   asymptotic safety: ds_UV = D/2. Requiring ds_UV = 2 (where Newton's constant is dimensionless)")
    for D in range(2, 8):
        out(f"      D = {D}: ds_UV = {D/2:.1f}" + ("   <- equals 2 only here" if D == 4 else ""))
    out("   Horava with z = d (power-counting renormalizable): ds_UV = 1 + d/d = 2 in every d: selects nothing.")
    out("   So 'small-scale dimension 2' picks D = 4 only if you also take the asymptotic-safety halving.")
    out("   Ali's grid gives neither: its flow ends at 0 (Part A).")
