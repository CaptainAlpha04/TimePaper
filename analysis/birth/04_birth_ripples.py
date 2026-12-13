"""
04  Can the births themselves seed the ripples in the early universe? (prediction, part d)

Idea. Early on, blocks are born at a steady rate per block, so the count grows exponentially:
that is inflation driven by births (Yule growth), with no inflaton field. Births are random, and
Lorentz invariance forces them to be Poisson (Bombelli, Henson and Sorkin 2009). A region that by
chance got more births has expanded a little more: a curvature ripple zeta = delta N (extra
e-folds). Every e-fold, each Hubble patch gets ~3 N_H new blocks (N_H = blocks per Hubble volume),
so the ripple added per e-fold has variance 1/(3 N_H) = (H l)^3 / (4 pi) with l the block size.

  [exact, given the model]   P_zeta = c (H l)^p     (p = 3 spatial births; p = 4 spacetime births;
                                                      c of order 1/(4 pi) to 1/700, a model choice)
  [exact]                    n_s - 1 = -p eps,  n_t = -2 eps   =>   n_t = (2/p)(n_s - 1)
  [exact]                    gravitational waves are the usual ones, P_t = 16 (H l_P)^2 / pi
  [estimate]                 r = P_t / P_zeta = A / x^2,  x = l / l_P,  A ~ 2e4 to 3e5
Standard single-field inflation instead has n_t = -r/8.

Numerical part: an octree toy on a 128^3 grid. Each level j (one factor of 2 in scale, ln 2
e-folds) gives every cell of that level a Poisson kick (n - lam_j)/lam_j. lam_j constant is de
Sitter; lam_j growing as (H l)^-p with H falling gives a tilt. We check (1) the spectrum is flat
(scale-invariant) for constant lam, (2) the measured tilt matches -p eps, (3) the equilateral
bispectrum, converted to an equivalent f_NL by calibrating against a local-type field built on a
Gaussian octree of the same spectrum.

Labels: numerical (toy); formulas exact given the model; whether Poisson count noise is a real
curvature ripple is a model choice (block count tracks volume, as in causal sets, so delta(count)
= delta(volume) = 3 delta N). The tilt relation in integers is Lean: `tilt_relation` in
proofs/lean/BirthRule.lean.
"""
import numpy as np

n = 128
LEV = 7              # levels 2^0 ... 2^6 cells per side (cells of 128 down to 2 grid points)
rng = np.random.default_rng(2026)


def octree(lams, poisson=True):
    f = np.zeros((n, n, n))
    for j, lam in enumerate(lams):
        m = 2 ** j
        if poisson:
            k = (rng.poisson(lam, size=(m, m, m)) - lam) / lam
        else:
            k = rng.normal(0, 1 / np.sqrt(lam), size=(m, m, m))
        # random shift per level so cell edges do not line up (removes grid artefacts)
        rep = np.repeat(np.repeat(np.repeat(k, n // m, 0), n // m, 1), n // m, 2)
        s = rng.integers(n, size=3)
        f += np.roll(rep, tuple(s), axis=(0, 1, 2))
    return f - f.mean()


kf = np.fft.fftfreq(n) * n
KX, KY, KZ = np.meshgrid(kf, kf, kf, indexing="ij")
KK = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2)
bins = np.array([2, 3, 4, 6, 8, 11, 16, 22, 32])


def power(f):
    F = np.fft.fftn(f)
    P = np.abs(F) ** 2
    out = []
    for a, b in zip(bins[:-1], bins[1:]):
        m = (KK >= a) & (KK < b)
        kc = KK[m].mean()
        out.append((kc, kc ** 3 * P[m].mean()))   # k^3 P(k): flat = scale-invariant
    return np.array(out)


def equilateral_B(f, a, b):
    F = np.fft.fftn(f)
    m = ((KK >= a) & (KK < b)).astype(float)
    fk = np.fft.ifftn(F * m).real
    ik = np.fft.ifftn(m).real
    num = (fk ** 3).sum()
    den = (ik ** 3).sum()
    Pk = (np.abs(F) ** 2 * m).sum() / m.sum()
    return num / den, Pk


def fit_slope(tab):
    x, y = np.log(tab[:, 0]), np.log(tab[:, 1])
    return np.polyfit(x, y, 1)[0]


if __name__ == "__main__":
    lam0 = 400.0  # toy amplitude; the reduced bispectrum does not depend on it (B ~ 1/lam^2, P ~ 1/lam)
    REPS = 6
    mid = slice(1, 7)  # fit k = 3 ... 22, away from the coarsest and finest levels

    def mean_power(lams):
        return np.mean([power(octree(lams)) for _ in range(REPS)], axis=0)

    print("1. Scale invariance, constant birth rate per block (de Sitter)  [numerical]")
    flat = mean_power([lam0] * LEV)
    print(f"   slope of k^3 P(k) vs k over k = 3-22: {fit_slope(flat[mid]):+.3f}   (0 = scale-invariant)")
    print("   (the blocky cells of the toy and its 6 octaves leave a small offset; see the exact sum below)")

    print("\n2. Tilt: H falls slowly, eps per e-fold, so lam grows as (H l)^-p  [numerical, expected spectrum]")
    print("   The 128^3 toy has only 6 octaves and its tilt estimate is noisy, so here the octree's expected")
    print("   spectrum is summed directly over 40 levels: sum_j var_j s_j^3 <prod sinc^2(k_i s_j / 2)>.")
    dirs = rng.normal(size=(2000, 3)); dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    ks = 2.0 ** np.linspace(12, 28, 33)
    def expected(p, eps, J=40):
        out = np.zeros(len(ks))
        for j in range(J):
            sj = 2.0 ** (-j)
            var = 2.0 ** (-p * eps * j)
            w = np.prod(np.sinc(np.outer(ks * sj / 2 / np.pi, np.ones(3))[:, None, :] * dirs[None, :, :]) ** 2, axis=2).mean(axis=1)
            out += var * sj ** 3 * w
        return np.column_stack([ks, ks ** 3 * out])
    print("   p   eps     measured n_s-1   predicted -p*eps")
    print(f"   -   0.00    {fit_slope(expected(3, 0.0)):+.4f}          +0.0000")
    for p in (3, 4):
        for eps in (0.0117, 0.05):
            print(f"   {p}   {eps:.4f}  {fit_slope(expected(p, eps)):+.4f}          {-p*eps:+.4f}")

    print("\n3. Non-Gaussianity: equilateral bispectrum as an equivalent f_NL, mean +- error over 6 universes  [numerical]")
    for lam in (100.0, 1600.0):
        res = {}
        for rep in range(REPS):
            zp = octree([lam] * LEV, poisson=True)
            g = octree([lam] * LEV, poisson=False)
            a_loc = 0.5 * np.sqrt(lam) * 1e-2      # small local term, linear regime
            zl = g + a_loc * (g ** 2 - (g ** 2).mean())
            for (a, b) in ((4, 6), (8, 11), (16, 22)):
                Bp, Pp = equilateral_B(zp, a, b)
                Bl, Pl = equilateral_B(zl, a, b)
                Bg, Pg = equilateral_B(g, a, b)
                fnl = (5.0 / 3.0) * a_loc * (Bp / Pp ** 2) / ((Bl - Bg) / Pl ** 2)
                res.setdefault((a, b), []).append(fnl)
        for (a, b), v in res.items():
            v = np.array(v)
            print(f"   lam {lam:6.0f}  k {a:2d}-{b:2d}:  f_NL(equil) equivalent {v.mean():+6.2f} +- {v.std()/np.sqrt(len(v)):.2f}")
    print("   Planck 2018: f_NL(equil) = -26 +- 47; next-generation surveys reach ~ +-10.")

    print("\n4. Tensor tilt and r against block size  [exact / estimate]")
    ns = 0.9649
    for p in (3, 4):
        eps = (1 - ns) / p
        print(f"   p={p}: eps = {eps:.4f}, n_t = (2/p)(n_s-1) = {2/p*(ns-1):+.4f}")
    Pz = 2.1e-9
    for c, lab in ((1 / (4 * np.pi), "c=1/(4 pi)"), (1 / 716, "c=1/716")):
        Hl = (Pz / c) ** (1 / 3)
        A = 16 * Hl ** 2 / (np.pi * Pz)
        xmin = np.sqrt(A / 0.036)
        print(f"   {lab}: H l = {Hl:.2e}, r = {A:.2e} / x^2; r < 0.036 needs x > {xmin:.0f} Planck lengths")
        for x in (10, 30, 1000, 3000, 10000):
            print(f"       x = {x:5d}: r = {A/x**2:.3g}")
    print("   Standard inflation at r = 0.01 has n_t = -0.00125; births give n_t ~ -0.02 at any r.")
