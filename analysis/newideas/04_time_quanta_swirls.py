"""Time quanta as small swirls of the time field (new ideas, item 5).

Labels: [exact] proven by standard topology or algebra here, [estimate].
"""
import sympy as sp

print("== Q1. Topology: can a swirl be locked in (unable to unwind)? [exact] ==")
print("A unit timelike field takes values on the future unit hyperboloid H^3,")
print("u = (cosh chi, sinh chi n). H^3 is a smooth copy of ordinary 3-space (contractible),")
print("so every homotopy group vanishes: pi_1 = pi_2 = pi_3 = 0.")
print("  -> no locked-in strings (pi_1), no hedgehogs (pi_2), no knots (pi_3).")
print("Allowing flips adds the past sheet: pi_0 = Z_2 -> only domain walls (the seam).")
print("The unsigned line field u u also lives on a contractible space -> nothing.")
print("Twist the arrow's spatial part n in S^2 and you could wind it (pi_2(S^2) = Z,")
print("pi_3(S^2) = Z), but it unwinds by passing through chi = 0, which costs nothing")
print("topologically. A barrier would need a second preferred frame (extra Lorentz breaking).")

print("\n== Q2. Even an energy-trapped swirl shrinks away (Derrick scaling) [exact] ==")
lam, E2 = sp.symbols('lambda E_2', positive=True)
d = 3
E = lam**(d-2)*E2           # gradient energy of a swirl rescaled x -> x/lam ... size lam
print("energy of a swirl of size lam with only gradient energy:", E,
      "-> lowest at lam -> 0: it shrinks and radiates away")

print("\n== Q3. Energy of a swirl of size R [estimate] ==")
G, c = 6.674e-11, 2.998e8
for ci in [3e-5, 0.1]:                    # range of allowed aether couplings (red-team 4)
    for R in [1.0, 1e-15, 1.6e-35]:
        Eswirl = 4*sp.pi.evalf()*ci*c**4*R/(16*sp.pi.evalf()*G)   # (c_i/16 pi G) * |grad u|^2 * vol, |grad u|~1/R
        print(f"  c_i = {ci:g}, R = {R:g} m: E ~ {float(Eswirl):.1e} J")
print("A 1 m swirl holds ~1e39 to 1e43 J. A Planck-size one ~1e4 to 5e7 J (1e14 to 3e17 GeV).")

print("\n== Q4. Swirls as the field's own waves (quanta) [exact + estimate] ==")
print("Small twists of u travel as the aether's spin-1 waves; small tilts as spin-0 waves.")
print("Quantized, each wave comes in quanta, as every field does. These are the honest")
print("'time quanta' of this model. They couple to matter only through gravity and the")
print("odd couplings (<= 1.5e-22 eV), so like gravitons a single one is far too weak to detect.")
lP2 = 6.674e-11*1.055e-34/c**3
print(f"  gravity-strength cross-section ~ Planck area = {lP2:.1e} m^2")
print("Tension with result 3/4: a twisting field has no single shared time (it is not")
print("hypersurface orthogonal), and that shared time is what kept fast signals")
print("paradox-free. Small, wavy twists are fine; a field with lasting twist everywhere")
print("loses the guarantee.")
