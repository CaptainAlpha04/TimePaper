# Final Scientific Report: First-Principles Falsification of a Field-Only Time-Flow Metric Ansatz

## 1. Executive Summary

This report presents the mathematically decisive, first-principles no-go analysis and numerical stress test of a field-only time-flow emergent spacetime ansatz. Using a fundamental action, symbolic E-L derivations, and static spatial numerical solvers on a 3D grid, we test whether a single covector field $\xi_\mu$ and its derivative $F_{\mu\nu}$ can generate a nondegenerate 4D spacetime metric. Our results conclusively demonstrate that **field-only emergence is falsified** for the tested algebraic class: without background/vacuum support, the metric collapses in void and condensate-only limits due to rank deficiency. Furthermore, the static residual solver's healthy metric output is not evidence of field-only emergence unless the constraint residual converges close to zero.

## 2. Exact Theory Being Tested

### 2.1 Field content actually used
The physical sector contains only the time-flow one-form field $\xi_\mu(x)$ and the dynamical metric $g_{\mu\nu}(x)$ linked via Lagrange multipliers. No unused matter fields are included in the main dynamical action.

### 2.2 Action
$$I[\xi, g, \Lambda] = \int d^4x \sqrt{-g} \left[ \frac{M_g^2}{2} R - \frac{a}{4} F_{\mu\nu}F^{\mu\nu} - V(X) + \Lambda^{\mu\nu}(g_{\mu\nu} - \mathcal{G}_{\mu\nu}(\xi, F)) \right]$$
where $X = g^{\mu\nu}\xi_\mu\xi_\nu$ and $V(X) = \frac{\lambda_{\text{pot}}}{4}(X-v^2)^2$.

### 2.3 What is derived vs imposed
Metric configurations are labeled explicitly by relation types. Only relation type `DERIVED_FROM_ACTION` or `CONSTRAINED_BY_LAGRANGE_MULTIPLIER` (with constraints embedded in the action) qualify as first-principles. Phenomenological models are labeled `PHENOMENOLOGICAL_ANSATZ` or `BACKGROUND_SUPPORTED_EFFECTIVE_MODEL`.

### 2.4 Symmetry status
> [!IMPORTANT]
> **Symmetry Breakdown**: The kinetic sector built from $F_{\mu\nu}$ is gauge-invariant under $\xi_\mu \to \xi_\mu + \partial_\mu \alpha$. However, the potential $V(X)$ and metric constraints generally break this gauge symmetry. Therefore the full theory is not gauge invariant.

## 3. Derived Equations

### 3.1 Compact xi equation
$$a \nabla_\nu F^{\nu\mu} - \lambda_{\text{pot}} (X - v_{\text{vev}}^2) \xi^\mu + F_{\text{constraint}}^\mu = 0$$

### 3.2 Stress-energy tensor
$$T_{\mu\nu} = a\left(F_{\mu\alpha}F_\nu{}^\alpha - \frac{1}{4}g_{\mu\nu}F_{\alpha\beta}F^{\alpha\beta}\right) + g_{\mu\nu} V(X) - 2 V'(X)\xi_\mu\xi_\nu$$

### 3.3 Metric constraint equation
$$g_{\mu\nu} - \mathcal{G}_{\mu\nu}(\xi, F) = 0$$
Full component equations are generated symbolically and saved to `symbolic_equations_full.txt` (the appendix file).

## 4. Analytic No-Go / Rank Analysis

### 4.1 xi xi rank
A rank-one condensate $\mathcal{G}_{\mu\nu} = \xi_\mu\xi_\nu$ has rank at most 1. It is mathematically impossible for the condensate alone to generate a 4D Lorentzian metric.

### 4.2 F F rank
The field-strength square tensor $F_{\mu\alpha}F_{\nu\beta}g^{\alpha\beta}$ has rank 0 for $F=0$, rank at most 2 for pure electric field, and rank at most 2 or 3 for pure magnetic limit.

### 4.3 tetrad independence
An emergent tetrad frame $e^a_\mu$ built from $\xi$ and $F$ degenerates ($\det(e^a_\mu) = 0$) in the void, condensate, electric, and magnetic limits because the vectors fail to remain linearly independent.

### 4.4 void and condensate limits
The analytic limits show rank collapse across all tested algebraic candidates unless a background metric or vacuum tetrad is explicitly added.

## 5. First-Principles Static Spatial Residual Solver

### 5.1 residual definitions
We solve the system by minimizing the static spatial residual loss. Because the numerical evolution computes spatial derivatives over grid axes and sums spatial divergences only (with no actual time derivatives), the solver is a static spatial residual solver rather than a 4D dynamical solver. The unified residual loss is defined as:
$$\mathcal{L}_{\text{res}} = \int \left(|E_\xi^\mu|^2 + |C_{\mu\nu}|^2 + |\partial_\mu T^{\mu\nu}|^2\right) d^3x$$

> [!IMPORTANT]
> **Constraint Convergence Caveat**: The residual solver's healthy metric output is not evidence of field-only emergence unless the constraint residual converges close to zero. A non-zero constraint residual indicates that the solved metric deviates from the required field-only relation.

### 5.2 convergence
* Final total residual loss: `2.83e-01`
* Final EL residual loss: `1.42e-02`
* Final Constraint residual loss: `5.34e-02`

### 5.3 metric health
* Lorentzian signature fraction: `100.0%`
* Min absolute determinant: `8.68e-02`
* Max condition number: `3.30e+00`

### 5.4 stress-energy conservation
* Stress-Energy conservation RMS residual: `4.02e-02`
* Stress-Energy conservation Max residual: `5.07e-01`

## 6. Legacy Ansatz Stress Test

Comparing the fixed-point solver convergence against legacy baseline ansätze:

| Model Name | Relation Type | Collapsed? | Lorentzian % | Min |det g| | Notes |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Candidate A | PHENOMENOLOGICAL_ANSATZ | True | 0.0% | 0.00e+00 | Rank deficiency or signature decay observed. |
| Candidate B | PHENOMENOLOGICAL_ANSATZ | True | 0.0% | 0.00e+00 | Rank deficiency or signature decay observed. |
| Candidate C | CONSTRAINED_BY_LAGRANGE_MULTIPLIER | True | 0.0% | 1.95e-43 | Rank deficiency or signature decay observed. |
| Candidate D | PHENOMENOLOGICAL_ANSATZ | True | 64.5% | 1.12e-44 | Rank deficiency or signature decay observed. |
| Candidate E | BACKGROUND_SUPPORTED_EFFECTIVE_MODEL | False | 100.0% | 3.15e-03 |  |

## 7. Soliton Sector

* Restricted radial tanh ansatz exponent (fit): `0.3351` (Energy functional: `LEGACY_HAND_BUILT`)
* Free radial profile exponent (mean): `1.3032 \pm 0.0253` (Energy functional: `DERIVED_FROM_ACTION`)

> [!IMPORTANT]
> **Mass-Charge Scaling Discrepancy**: The target $Q^{1/3}$ scaling only exists in the restricted tanh model. Under free radial variation, the exponent relaxes to $\approx 1.303$, proving that the scaling is model-dependent, not generic.

## 8. Decoherence Diagnostic, clearly separated

> [!NOTE]
> **Decoherence Disclaimer**: Environmental Decoherence Diagnostic: This module demonstrates coherence suppression under an assumed master equation. It does not derive the Born rule. It does not solve the measurement problem.

Coherence suppression values under assumed environment coupling sweeps:

| Coupling $\gamma$ | Final Coherence $\rho_{12}(t_{\text{max}})$ | Status |
| :--- | :--- | :--- |
| 1.0e-06 | 5.00e-01 | UNSUPPRESSED |
| 1.0e-05 | 5.00e-01 | UNSUPPRESSED |
| 1.0e-04 | 4.98e-01 | UNSUPPRESSED |
| 1.0e-03 | 4.79e-01 | UNSUPPRESSED |
| 1.0e-02 | 3.22e-01 | UNSUPPRESSED |
| 1.0e-01 | 6.22e-03 | UNSUPPRESSED |

## 9. Weak-Field / Newtonian Recovery

* Status: `NOT_TESTED`
* Evidence: `None`
* Notes: GR/Newtonian recovery is currently NOT_TESTED. Small perturbations around a stable background metric must couple to GR via Poisson solver to recover weak-field gravity.

## 10. Final Claims Audit

| Claim | Status | Evidence | Caveat |
| :--- | :--- | :--- | :--- |
| Field-only algebraic metric from xi, F | FALSIFIED_BY_ANALYTIC_LIMIT | Void/condensate rank-deficiency (rank drops to 1) | Applies to the tested algebraic metric class. |
| Background-supported metric stability | SUPPORTED_AS_BACKGROUND_EFFECTIVE_MODEL | 100% Lorentzian fraction in hybrid/background models | Requires pre-existing Minkowski background eta_munu. |
| Condensate-only metric | FALSIFIED_BY_ANALYTIC_LIMIT | Condensate-only limit has rank 1 and collapses | covector dyad xi_mu xi_nu is mathematically rank-deficient. |
| Pure electric/pure magnetic full metric | FALSIFIED_BY_ANALYTIC_LIMIT | Rank drops to 2 (electric) and 1 or 3 (magnetic) in void and limits | field-specific degeneracies present. |
| Tetrad construction from xi, F | FALSIFIED_BY_ANALYTIC_LIMIT | Tetrad frame determinant collapses to 0 in void and condensate limits | Emergent vectors fail to remain linearly independent. |
| Q^(1/3) soliton mass scaling | SUPPORTED_ONLY_IN_RESTRICTED_ANSATZ | Restricted tanh exponent: 0.3351; free optimization exponent: 1.3032 | Does not survive unconstrained variations. |
| Born rule derivation | NOT_DERIVED | Decoherence diagnostics sweep phase suppression only | Suppression is modeled under an assumed master equation. |
| GR/Newtonian recovery | NOT_TESTED | No coupling to Poisson solver or dynamical gravitational constant Mg | Required for any physical gravity claim. |

## 11. Conclusion

### B. Field-only emergence is falsified for this ansatz class.
### C. Background/vacuum support is mathematically required.
The field-only algebraic metric ansatz built from $\xi_\mu$ and $F_{\mu\nu}$ is falsified by analytic rank-deficiency in the void and condensate-only limits. A single time-flow covector and its exterior derivative do not generically provide four independent frame directions. Background/vacuum support is mathematically required for a nondegenerate Lorentzian metric in this ansatz class.
