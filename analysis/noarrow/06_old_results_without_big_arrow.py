"""
No big arrow, part A: the numbers behind the rerun of earlier verdicts when the
universe-wide arrow (aether u plus +/- label) is removed and the local arrow is
read off matter (entropy current; matter frame).
Labels: exact, estimate, published.
"""
hbar = 6.582119569e-16   # eV s
c = 2.99792458e8
print("1. Results 7-8 (constant arrow-baryon coupling lam u.J_B), u = matter's own frame now")
mp = 938.272e6
dm = 16e-12*mp
print(f"   [estimate] in matter's rest frame the term gives baryons +lam and antibaryons -lam: a")
print(f"              particle/antiparticle mass gap 2 lam. BASE (Borchert et al., Nature 601, 53, 2022)")
print(f"              compares p and pbar charge-to-mass to 16 ppt -> mass gap below ~{dm:.1e} eV")
print(f"              (assuming equal charges), so lam < ~{dm/2:.0e} eV. Needed: ~400 eV (result 7).")
print("              Verdict: still broken, now by a direct CPT test instead of gravity.\n")
print("2. Form A (c div(u) u.J_B), u = matter frame: mu_B = 3 c theta (theta = local expansion rate)")
cA = 2e-4
for name, th in [("today, Hubble flow (H0 = 2.2e-18 /s)", 3*2.2e-18),
                 ("supernova core bounce (~1e4 /s)", 1e4),
                 ("a lab explosion (~1e6 /s)", 1e6)]:
    print(f"   [estimate] {name:42s} mu_B ~ {cA*hbar*th:.0e} eV  (c = 2e-4, from RT9)")
print("              Baryon-number violation is off today, so nothing is made. Verdict: unchanged, survives.\n")
print("3. Form B ((1/M*) d_mu(div u) J_B^mu): needs one sign of u across the visible universe.")
print("   [exact]    with u = matter frame, that sign is the time orientation of spacetime, fixed once")
print("              for the whole (connected, time-orientable) spacetime by the low-entropy boundary.")
print("              A strictly local rule (sign of entropy production at each point) agrees wherever")
print("              any entropy is made: in the radiation era that is tiny (1e-3 or less per Hubble time,")
print("              script 01) but positive. Only an exactly conformal plasma would leave the sign unset.")
print("              Verdict: survives with either rule.")
print("              Aether tuning no longer needed: 4 conditions instead of 5.\n")
print("4. Is the matter arrow always a time direction? s^mu = s u^mu + q^mu/T (heat flux q)")
rho, sm = 2e-4, 20*1.380649e-23/1.6726e-27   # photosphere density kg/m^3, entropy per kg ~20 k/m_p
s = rho*sm
q, T = 6.3e7, 5800.0
print(f"   [estimate] Sun's surface: s ~ {s:.0f} J/K/m^3, heat flux q/T ~ {q/T:.1e} J/K/m^2/s vs s c ~ {s*c:.1e}:")
print(f"              ratio {q/T/(s*c):.0e}. Timelike unless heat flow nears light speed times the entropy,")
print("              where hydrodynamics itself has failed. Causal versions of dissipative hydrodynamics")
print("              exist (Israel-Stewart); first-order Eckart/Landau forms are unstable (Hiscock &")
print("              Lindblom, PRD 31, 725, 1985), so the arrow must be read in a causal formulation.\n")
print("5. Observational tunings of the old aether (RT4):")
for name in ["GW170817 speed of gravity (|c13| < 1e-15)", "PPN alpha1, alpha2 (preferred frame)",
             "gravitational Cherenkov (c14 > 0)", "BBN (G_cosmo / G_Newton)"]:
    print(f"   [exact]    {name:44s}: rules 1 and 3 add no field -> GR + Standard Model -> passes exactly")
print("   [exact]    rule 2 (own field) brings every one of them back (script 04).")
