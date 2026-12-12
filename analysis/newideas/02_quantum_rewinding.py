"""Quantum rewinding literature check (new ideas, item 2). [published] + [estimate].

Read and cited (only these):
- M. Navascues, Resetting uncontrolled quantum systems, PRX 8, 031008 (2018), arXiv:1710.02470
- D. Trillo, B. Dive, M. Navascues, A universal quantum rewinding protocol with an
  arbitrarily high probability of success, arXiv:2205.01131 (qubits only; higher
  dimensions left open)
- P. Schiansky et al., Demonstration of universal time-reversal for qubit processes,
  Optica (2023), doi:10.1364/OPTICA.469109 (photons, average fidelity > 95%)
- G. B. Lesovik et al., Arrow of time and its reversal on the IBM quantum computer,
  Sci. Rep. 9, 4396 (2019): return probability 85.3% (2 qubits), 49.1% (3 qubits);
  spontaneous reversal ~ 2^-N; reversal needs an outside controller; effort grows
  with the size of the state space, exponential in particle number.
"""
import math
print("Published success rates: 2 qubits 85.3%, 3 qubits 49.1% (Lesovik 2019);")
print("photonic qubit rewinding fidelity > 95% (Schiansky 2023).\n")

print("[estimate] size of the state space the controller must handle:")
for name, n in [("1 qubit", 1), ("3 qubits", 3), ("a virus, ~1e8 atoms", 1e8),
                ("an egg, ~6e24 atoms", 6e24)]:
    log10_dim = n*math.log10(2)          # two states per particle, the most generous case
    print(f"  {name:22s} log10(dimension) >= {log10_dim:.3g}")

print("\n[estimate] spontaneous reversal (no controller), Lesovik's 2^-N:")
for N in [10, 100, 1e6]:
    print(f"  N = {N:g} cells: chance ~ 10^-{N*math.log10(2):.3g}")

print("\nLink to the time field: none. These protocols use only ordinary quantum")
print("mechanics (evolution is reversible, so the information is still there), and")
print("they work whichever way the time field points. They are a machine acting on")
print("every part of the system at once, which is Ali's 'act on the cause of motion of")
print("every part' picture, done by a controller, not by the field.")
