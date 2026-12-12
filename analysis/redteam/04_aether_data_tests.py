"""
Red-team 4: does the fixed-length time field (Einstein-aether bulk) survive the data?

Formulas (Jacobson-Mattingly 2004; Foster-Jacobson 2006; as collected in
Oost, Mukohyama, Wang, PRD 97, 124023 (2018), arXiv:1802.04303):
  c13 = c1+c3, c14 = c1+c4, c123 = c1+c2+c3
  spin-2 speed^2  cT2 = 1/(1-c13)
  spin-1 speed^2  cV2 = (2c1 - c13(2c1-c13)) / (2 c14 (1-c13))
  spin-0 speed^2  cS2 = c123 (2-c14) / (c14 (1-c13) (2+c13+3c2))
  alpha1 = -8 (c3^2 + c1 c4) / (2c1 - c1^2 + c3^2)
  alpha2 = alpha1/2 - (c1+2c3-c4)(2c1+3c2+c3+c4) / (c123 (2-c14))
  G_N = G/(1 - c14/2),  G_cos = G/(1 + (c13+3c2)/2)
Tests:
  GW170817:   -3e-15 < cT - 1 < 7e-16
  Solar system PPN: |alpha1| <= 1e-4, |alpha2| <= 1e-7
  Vacuum Cherenkov (cosmic rays lose energy to slower modes): cT2, cV2, cS2 >= 1
  BBN: |G_cos/G_N - 1| <= 1/8
  Positive energy: c14 > 0, c123 > 0, 1 - c13 > 0
Label: exact formulas, numerical scan with mpmath (50 digits) so c13 ~ 1e-15 is resolved.
"""
import mpmath as mp, random
mp.mp.dps = 50

def tests(c1, c2, c3, c4):
    c13, c14, c123 = c1+c3, c1+c4, c1+c2+c3
    out = {}
    if not (c14 > 0 and c123 > 0 and 1-c13 > 0):
        return {'positive energy': False}
    cT2 = 1/(1-c13); cV2 = (2*c1 - c13*(2*c1-c13))/(2*c14*(1-c13))
    cS2 = c123*(2-c14)/(c14*(1-c13)*(2+c13+3*c2))
    a1 = -8*(c3**2 + c1*c4)/(2*c1 - c1**2 + c3**2)
    a2 = a1/2 - (c1+2*c3-c4)*(2*c1+3*c2+c3+c4)/(c123*(2-c14))
    ratio = (1 - c14/2)/(1 + (c13+3*c2)/2)
    cT = mp.sqrt(cT2)
    out['positive energy'] = True
    out['GW170817'] = (-3e-15 < cT-1 < 7e-16)
    out['PPN alpha1'] = abs(a1) <= 1e-4
    out['PPN alpha2'] = abs(a2) <= 1e-7
    out['Cherenkov'] = (cT2 >= 1 and cV2 >= 1 and cS2 >= 1)
    out['BBN'] = abs(ratio-1) <= mp.mpf(1)/8
    out['_vals'] = dict(cT2=cT2, cV2=cV2, cS2=cS2, a1=a1, a2=a2, ratio=ratio)
    return out

names = ['positive energy', 'GW170817', 'PPN alpha1', 'PPN alpha2', 'Cherenkov', 'BBN']
random.seed(1)

# 1) Generic couplings of order 0.01-1: how many survive?
N = 20000; passed = 0; killers = {n: 0 for n in names}
for _ in range(N):
    c = [mp.mpf(random.choice([-1, 1]) * 10**random.uniform(-3, 0)) for _ in range(4)]
    r = tests(*c)
    ok = all(r.get(n, False) for n in names)
    passed += ok
    for n in names:
        if not r.get(n, False): killers[n] += 1
print(f"1) generic couplings (|c_i| in 1e-3..1, random signs): {passed}/{N} pass all tests")
for n in names: print(f"   fails {n:16s}: {killers[n]}")

# 2) Inside the reported allowed region: c13 = 0 (c3 = -c1), small c14, c2 just above c14
print("2) points in the reported allowed region (c3 = -c1 + d, |d| < 1e-15):")
pts = [  # (c1, c14, c2, d)
    (0.1, 1e-7, 0.05, 0), (0.1, 1e-7, 0.09, 1e-16), (0.3, 2e-7, 0.01, -5e-16),
    (0.05, 1e-5, 1e-5 + 1e-7, 0), (0.2, 2.4e-5, 2.4e-5 + 1.5e-7, 2e-16),
]
for c1, c14, c2, d in pts:
    c1, c14, c2, d = map(mp.mpf, (c1, c14, c2, d))
    r = tests(c1, c2, -c1 + d, c14 - c1)
    v = r['_vals']
    flags = ' '.join(f"{n.split()[0] if n != 'PPN alpha1' else 'a1'}{'' if n not in ('PPN alpha2',) else ''}:{'ok' if r[n] else 'X'}" for n in names)
    print(f"   c1={float(c1):.2g} c14={float(c14):.1e} c2={float(c2):.6g} c13={float(d):.0e} | "
          f"a1={float(v['a1']):+.1e} a2={float(v['a2']):+.1e} cV2={float(v['cV2']):.3g} cS2={float(v['cS2']):.3g} | "
          f"{'PASS' if all(r[n] for n in names) else 'FAIL ' + str([n for n in names if not r[n]])}")

# 3) Just outside: c13 = 1e-14 (GW), c14 = 1e-4 (alpha1 / Cherenkov), c2 < c14 (Cherenkov)
print("3) just outside the region:")
for label, (c1, c14, c2, d) in [('c13 = 1e-14', (0.1, 1e-7, 0.05, 1e-14)),
                                ('c14 = 1e-4', (0.1, 1e-4, 0.05, 0)),
                                ('c2 < c14', (0.1, 1e-5, 5e-6, 0)),
                                ('c2 = 0.12', (0.1, 1e-7, 0.12, 0))]:
    c1, c14, c2, d = map(mp.mpf, (c1, c14, c2, d))
    r = tests(c1, c2, -c1 + d, c14 - c1)
    print(f"   {label:12s}: {'PASS' if all(r[n] for n in names) else 'FAIL ' + str([n for n in names if not r[n]])}")
