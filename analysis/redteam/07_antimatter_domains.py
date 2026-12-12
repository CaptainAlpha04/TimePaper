"""Red-team 6: early-universe antimatter domains in the surviving version.

Surviving version (red-team 5b): line field U = u(x)u in the bulk, arrow label
eps(x) = +/-1 with u = eps * (future-pointing unit vector), and a membrane of
tension sigma wherever eps changes (model choice).

Result 9/10 bonus (form B): L = (1/M*) d_mu(div u) J_B^mu.
In the cosmic frame div u = 3 eps H, so mu_B = eps * 6 H^2 / M* in radiation:
the sign of the matter excess follows eps. A region with eps = -1 during
baryogenesis makes antimatter.

Data: Cohen, De Rujula, Glashow, ApJ 495 (1998) 539, astro-ph/9707087:
annihilation at domain boundaries after recombination overproduces the diffuse
gamma-ray background "unless d_0 is comparable in size to the visible universe";
X-ray clusters alone already need d_0 > ~20 Mpc.

So eps must be uniform across the visible universe during baryogenesis.
Questions: (1) what keeps eps ordered at T_D, (2) what does that imply for
walls today and for flips in the lab.
Run: python3 -P -E 07_antimatter_domains.py
"""
import math

GeV_per_m = 1 / 1.97327e-16          # 1 m = 5.068e15 GeV^-1
J_per_GeV = 1.602177e-10
MPl = 1.22089e19                      # GeV (G = 1/MPl^2)
H0 = 2.133e-42 * 0.674                # GeV
Msun_J = 1.989e30 * (2.998e8) ** 2
MW_J = 1.5e12 * Msun_J

def sigma_J_per_m2(sig_GeV3):
    return sig_GeV3 * GeV_per_m ** 2 * J_per_GeV

out = []
P = out.append
P("RED-TEAM 6: antimatter domains, ordered arrow, and walls today")
P("")
P("(a) Sign: mu_B = eps * 6 H^2/M*  [exact, from div(eps u~) = 3 eps H for a comoving field].")
P("    Background expansion uses G_cos = G/(1+(c13+3c2)/2); with c2 <= 0.095 (RT4)")
P("    H changes by at most %.1f%%, so M* from result 9 moves by < 10%% [estimate]." % (100 * (1 - 1 / math.sqrt(1 + 3 * 0.095 / 2))))
P("    Wall term: div u jumps by 6H across a comoving eps-wall, giving (6H/M*) delta J^n.")
P("    It integrates by parts to -(div u/M*) d_mu J_B^mu, so it does nothing once")
P("    baryon number is conserved [exact].")
P("")
P("(b) Data: eps = -1 regions during baryogenesis are antimatter domains;")
P("    CdRG 1998 excludes any inside the visible universe. So eps must be uniform")
P("    across the visible universe at T_D.")
P("")
TD = 1.6e13      # lowest baryogenesis temperature allowed in result 10 (generous)
sig_order = TD ** 3
P("(c) What keeps eps ordered at T_D [estimate].")
P("    sigma = 0: eps has no stiffness, so it is whatever the initial state was;")
P("    a generic initial label has structure on all scales (inflation stretches")
P("    all scales alike), giving antimatter domains -> BROKEN unless uniformity is")
P("    simply postulated, which is the same as fixing one arrow everywhere.")
P("    sigma > 0: walls cost sigma per area; thermal walls proliferate when")
P("    T^3 >~ sigma (wall free energy sigma - O(T^3)). Disordered eps at T_D gives")
P("    microscopic domains that annihilate, so no net excess. Needed:")
P("    sigma >~ T_D^3 = (%.1e GeV)^3 = %.1e GeV^3 = %.1e J/m^2" % (TD, sig_order, sigma_J_per_m2(sig_order)))
P("")
sig_cmb = 1e-5 * MPl ** 2 * H0        # G sigma / H0 <~ 1e-5 (Zeldovich-Kobzarev-Okun)
P("(d) Walls today [estimate]: a wall across our horizon distorts the CMB by")
P("    ~ G sigma / H0, which must be < 1e-5 (Zeldovich, Kobzarev, Okun 1974):")
P("    sigma <~ %.1e GeV^3 = (%.2f MeV)^3 = %.1e J/m^2" % (sig_cmb, sig_cmb ** (1 / 3) * 1e3, sigma_J_per_m2(sig_cmb)))
P("    Gap between (c) and (d): %.0f orders of magnitude in sigma." % math.log10(sig_order / sig_cmb))
P("    So with arrow-driven baryogenesis, no eps-wall can exist anywhere in the")
P("    visible universe, i.e. no flipped region we could ever see.")
P("")
R_bh = MPl ** 2 / (8 * math.pi * sig_order) / GeV_per_m
E1 = 4 * math.pi * sigma_J_per_m2(sig_order)
P("(e) Lab flips if sigma >~ T_D^3 [estimate]:")
P("    a bubble of radius R is inside its own Schwarzschild radius when")
P("    4 pi sigma R^2 >= R/(2G), i.e. R >= 1/(8 pi G sigma) = %.1e m" % R_bh)
P("    1 m bubble wall energy = %.1e J = %.0f Milky Way rest energies" % (E1, E1 / MW_J))
P("    -> any flip bigger than ~1e-19 m makes a black hole: lab reversal BROKEN.")
P("")
E_small = 4 * math.pi * sigma_J_per_m2(sig_cmb)
P("(f) Way out: drop arrow-driven baryogenesis (results 9-10). Then sigma can be")
P("    as low as the CMB cap; a 1 m flip costs <= %.1e J = %.0f kt TNT." % (E_small, E_small / 4.184e12))
P("    But the matter excess then needs another cause, and the arrow is seen")
P("    only through couplings already bounded near 1e-22 eV (result 3).")
P("")
P("VERDICT: the two goals exclude each other. Arrow-driven matter excess survives")
P("only if time never flipped anywhere in the visible universe, which kills lab")
P("reversal (black holes). Lab-scale flips survive only if the arrow did NOT make")
P("the matter excess. Either way one of Ali's two links (arrow -> matter excess,")
P("reversal possible) has to go.")

text = "\n".join(out)
print(text)
open(__file__.replace('.py', '_output.txt'), 'w').write(text + "\n")
