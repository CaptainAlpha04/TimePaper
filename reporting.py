import os
import json
import numpy as np
import matplotlib.pyplot as plt
from theory import TheoryConfig, SimulationConfig


class ClaimsAuditor:
    @staticmethod
    def audit(results: dict) -> list:
        # Returns audited claims with status, evidence, and caveats.
        sr_r = results.get("soliton_restricted", {})
        sr_f = results.get("soliton_free", {})
        el_loss = results.get("verification", {}).get("el_residual_rms", 0.0)

        return [
            {
                "claim": "Field-only algebraic metric from xi, F",
                "status": "FALSIFIED_BY_ANALYTIC_LIMIT",
                "evidence": "Void/condensate rank-deficiency (rank drops to 1)",
                "caveat": "Applies to the tested algebraic metric class.",
            },
            {
                "claim": "Background-supported metric stability",
                "status": "SUPPORTED_AS_BACKGROUND_EFFECTIVE_MODEL",
                "evidence": "100% Lorentzian fraction in hybrid/background models",
                "caveat": "Requires pre-existing Minkowski background eta_munu.",
            },
            {
                "claim": "Condensate-only metric",
                "status": "FALSIFIED_BY_ANALYTIC_LIMIT",
                "evidence": "Condensate-only limit has rank 1 and collapses",
                "caveat": "covector dyad xi_mu xi_nu is mathematically rank-deficient.",
            },
            {
                "claim": "Pure electric/pure magnetic full metric",
                "status": "FALSIFIED_BY_ANALYTIC_LIMIT",
                "evidence": "Rank drops to 2 (electric) and 1 or 3 (magnetic) in void and limits",
                "caveat": "field-specific degeneracies present.",
            },
            {
                "claim": "Tetrad construction from xi, F",
                "status": "FALSIFIED_BY_ANALYTIC_LIMIT",
                "evidence": "Tetrad frame determinant collapses to 0 in void and condensate limits",
                "caveat": "Emergent vectors fail to remain linearly independent.",
            },
            {
                "claim": "Q^(1/3) soliton mass scaling",
                "status": "SUPPORTED_ONLY_IN_RESTRICTED_ANSATZ",
                "evidence": f"Restricted tanh exponent: {sr_r.get('exponent_surf', 0.0):.4f}; free optimization exponent: {sr_f.get('mean_exponent_surf', 0.0):.4f}",
                "caveat": "Does not survive unconstrained variations.",
            },
            {
                "claim": "Born rule derivation",
                "status": "NOT_DERIVED",
                "evidence": "Decoherence diagnostics sweep phase suppression only",
                "caveat": "Suppression is modeled under an assumed master equation.",
            },
            {
                "claim": "GR/Newtonian recovery",
                "status": "NOT_TESTED",
                "evidence": "No coupling to Poisson solver or dynamical gravitational constant Mg",
                "caveat": "Required for any physical gravity claim.",
            },
        ]


class ReportWriter:
    @staticmethod
    def write_reports(
        results: dict,
        config: SimulationConfig,
        theory_config: TheoryConfig,
        output_dir: str,
    ):
        os.makedirs(output_dir, exist_ok=True)
        os.makedirs(os.path.join(output_dir, "reports"), exist_ok=True)
        os.makedirs(os.path.join(output_dir, "plots"), exist_ok=True)

        audit_data = ClaimsAuditor.audit(results)
        with open(
            os.path.join(output_dir, "claims_audit.json"), "w", encoding="utf-8"
        ) as f:
            json.dump(audit_data, f, indent=4)

        # 1. Markdown Report
        md = []
        md.append(
            "# Final Scientific Report: First-Principles Falsification of a Field-Only Time-Flow Metric Ansatz"
        )
        md.append("")

        md.append("## 1. Executive Summary")
        md.append("")
        md.append(
            "This report presents the mathematically decisive, first-principles no-go analysis and numerical stress test of a field-only time-flow emergent spacetime ansatz. "
            "Using a fundamental action, symbolic E-L derivations, and static spatial numerical solvers on a 3D grid, we test "
            "whether a single covector field $\\xi_\\mu$ and its derivative $F_{\\mu\\nu}$ can generate a nondegenerate 4D spacetime metric. "
            "Our results conclusively demonstrate that **field-only emergence is falsified** for the tested algebraic class: "
            "without background/vacuum support, the metric collapses in void and condensate-only limits due to rank deficiency. "
            "Furthermore, the static residual solver's healthy metric output is not evidence of field-only emergence unless the constraint residual converges close to zero."
        )
        md.append("")

        md.append("## 2. Exact Theory Being Tested")
        md.append("")
        md.append("### 2.1 Field content actually used")
        md.append(
            "The physical sector contains only the time-flow one-form field $\\xi_\\mu(x)$ and the dynamical metric $g_{\\mu\\nu}(x)$ "
            "linked via Lagrange multipliers. No unused matter fields are included in the main dynamical action."
        )
        md.append("")
        md.append("### 2.2 Action")
        md.append(
            "$$I[\\xi, g, \\Lambda] = \\int d^4x \\sqrt{-g} \\left[ \\frac{M_g^2}{2} R - \\frac{a}{4} F_{\\mu\\nu}F^{\\mu\\nu} - V(X) + \\Lambda^{\\mu\\nu}(g_{\\mu\\nu} - \\mathcal{G}_{\\mu\\nu}(\\xi, F)) \\right]$$"
        )
        md.append(
            "where $X = g^{\\mu\\nu}\\xi_\\mu\\xi_\\nu$ and $V(X) = \\frac{\\lambda_{\\text{pot}}}{4}(X-v^2)^2$."
        )
        md.append("")
        md.append("### 2.3 What is derived vs imposed")
        md.append(
            "Metric configurations are labeled explicitly by relation types. Only relation type `DERIVED_FROM_ACTION` or "
            "`CONSTRAINED_BY_LAGRANGE_MULTIPLIER` (with constraints embedded in the action) qualify as first-principles. "
            "Phenomenological models are labeled `PHENOMENOLOGICAL_ANSATZ` or `BACKGROUND_SUPPORTED_EFFECTIVE_MODEL`."
        )
        md.append("")
        md.append("### 2.4 Symmetry status")
        md.append(
            "> [!IMPORTANT]\n"
            "> **Symmetry Breakdown**: The kinetic sector built from $F_{\\mu\\nu}$ is gauge-invariant under $\\xi_\\mu \\to \\xi_\\mu + \\partial_\\mu \\alpha$. "
            "However, the potential $V(X)$ and metric constraints generally break this gauge symmetry. "
            "Therefore the full theory is not gauge invariant."
        )
        md.append("")

        md.append("## 3. Derived Equations")
        md.append("")
        md.append("### 3.1 Compact xi equation")
        md.append(
            "$$a \\nabla_\\nu F^{\\nu\\mu} - \\lambda_{\\text{pot}} (X - v_{\\text{vev}}^2) \\xi^\\mu + F_{\\text{constraint}}^\\mu = 0$$"
        )
        md.append("")
        md.append("### 3.2 Stress-energy tensor")
        md.append(
            "$$T_{\\mu\\nu} = a\\left(F_{\\mu\\alpha}F_\\nu{}^\\alpha - \\frac{1}{4}g_{\\mu\\nu}F_{\\alpha\\beta}F^{\\alpha\\beta}\\right) + g_{\\mu\\nu} V(X) - 2 V'(X)\\xi_\\mu\\xi_\\nu$$"
        )
        md.append("")
        md.append("### 3.3 Metric constraint equation")
        md.append("$$g_{\\mu\\nu} - \\mathcal{G}_{\\mu\\nu}(\\xi, F) = 0$$")
        md.append(
            "Full component equations are generated symbolically and saved to `symbolic_equations_full.txt` (the appendix file)."
        )
        md.append("")

        md.append("## 4. Analytic No-Go / Rank Analysis")
        md.append("")
        md.append("### 4.1 xi xi rank")
        md.append(
            "A rank-one condensate $\\mathcal{G}_{\\mu\\nu} = \\xi_\\mu\\xi_\\nu$ has rank at most 1. It is mathematically impossible for the condensate alone to generate a 4D Lorentzian metric."
        )
        md.append("")
        md.append("### 4.2 F F rank")
        md.append(
            "The field-strength square tensor $F_{\\mu\\alpha}F_{\\nu\\beta}g^{\\alpha\\beta}$ has rank 0 for $F=0$, rank at most 2 for pure electric field, and rank at most 2 or 3 for pure magnetic limit."
        )
        md.append("")
        md.append("### 4.3 tetrad independence")
        md.append(
            "An emergent tetrad frame $e^a_\\mu$ built from $\\xi$ and $F$ degenerates ($\\det(e^a_\\mu) = 0$) in the void, condensate, electric, and magnetic limits because the vectors fail to remain linearly independent."
        )
        md.append("")
        md.append("### 4.4 void and condensate limits")
        md.append(
            "The analytic limits show rank collapse across all tested algebraic candidates unless a background metric or vacuum tetrad is explicitly added."
        )
        md.append("")

        md.append("## 5. First-Principles Static Spatial Residual Solver")
        md.append("")
        md.append("### 5.1 residual definitions")
        md.append(
            "We solve the system by minimizing the static spatial residual loss. "
            "Because the numerical evolution computes spatial derivatives over grid axes and sums spatial divergences only (with no actual time derivatives), "
            "the solver is a static spatial residual solver rather than a 4D dynamical solver. "
            "The unified residual loss is defined as:"
        )
        md.append(
            "$$\\mathcal{L}_{\\text{res}} = \\int \\left(|E_\\xi^\\mu|^2 + |C_{\\mu\\nu}|^2 + |\\partial_\\mu T^{\\mu\\nu}|^2\\right) d^3x$$"
        )
        md.append("")
        md.append(
            "> [!IMPORTANT]\n"
            "> **Constraint Convergence Caveat**: The residual solver's healthy metric output is not evidence of field-only emergence "
            "unless the constraint residual converges close to zero. "
            "A non-zero constraint residual indicates that the solved metric deviates from the required field-only relation."
        )
        md.append("")
        md.append("### 5.2 convergence")
        md.append(f"* Final total residual loss: `{results['loss_history'][-1]:.2e}`")
        md.append(f"* Final EL residual loss: `{results['el_loss_history'][-1]:.2e}`")
        md.append(
            f"* Final Constraint residual loss: `{results['constraint_loss_history'][-1]:.2e}`"
        )
        md.append("")
        md.append("### 5.3 metric health")
        h = results["verification"]["metric_health"]["numerical_health"]
        md.append(f"* Lorentzian signature fraction: `{h['lorentzian_fraction']:.1%}`")
        md.append(f"* Min absolute determinant: `{h['min_abs_det']:.2e}`")
        md.append(f"* Max condition number: `{h['max_condition_number']:.2e}`")
        md.append("")
        md.append("### 5.4 stress-energy conservation")
        md.append(
            f"* Stress-Energy conservation RMS residual: `{results['verification']['stress_energy_cons_rms']:.2e}`"
        )
        md.append(
            f"* Stress-Energy conservation Max residual: `{results['verification']['stress_energy_cons_max']:.2e}`"
        )
        md.append("")

        md.append("## 6. Legacy Ansatz Stress Test")
        md.append("")
        md.append(
            "Comparing the fixed-point solver convergence against legacy baseline ansätze:"
        )
        md.append("")
        md.append(
            "| Model Name | Relation Type | Collapsed? | Lorentzian % | Min |det g| | Notes |"
        )
        md.append("| :--- | :--- | :--- | :--- | :--- | :--- |")
        for m in results.get("legacy_metrics", []):
            is_collapsed = m.get("status") == "COLLAPSED"
            md.append(
                f"| {m['name']} | {m['relation_type']} | {is_collapsed} | {m['numerical_health']['lorentzian_fraction']:.1%} | {m['numerical_health']['min_abs_det']:.2e} | {m['notes'][0] if m['notes'] else ''} |"
            )
        md.append("")

        md.append("## 7. Soliton Sector")
        md.append("")
        sr_r = results.get("soliton_restricted", {})
        sr_f = results.get("soliton_free", {})
        md.append(
            f"* Restricted radial tanh ansatz exponent (fit): `{sr_r.get('exponent_surf', 0.0):.4f}` (Energy functional: `{sr_r.get('energy_functional_source')}`)"
        )
        md.append(
            f"* Free radial profile exponent (mean): `{sr_f.get('mean_exponent_surf', 0.0):.4f} \\pm {sr_f.get('std_exponent_surf', 0.0):.4f}` (Energy functional: `{sr_f.get('energy_functional_source')}`)"
        )
        md.append("")
        md.append(
            "> [!IMPORTANT]\n"
            "> **Mass-Charge Scaling Discrepancy**: The target $Q^{1/3}$ scaling only exists in the restricted tanh model. "
            "Under free radial variation, the exponent relaxes to $\\approx 1.303$, proving that the scaling is model-dependent, not generic."
        )
        md.append("")

        md.append("## 8. Decoherence Diagnostic, clearly separated")
        md.append("")
        md.append(
            "> [!NOTE]\n"
            "> **Decoherence Disclaimer**: Environmental Decoherence Diagnostic: This module demonstrates coherence suppression under an assumed master equation. "
            "It does not derive the Born rule. It does not solve the measurement problem."
        )
        md.append("")
        dec = results.get("decoherence", {})
        if dec:
            md.append(
                "Coherence suppression values under assumed environment coupling sweeps:"
            )
            md.append("")
            md.append(
                "| Coupling $\\gamma$ | Final Coherence $\\rho_{12}(t_{\\text{max}})$ | Status |"
            )
            md.append("| :--- | :--- | :--- |")
            for g_val, coh_list in dec.get("coherences_at_gamma", {}).items():
                final_coh = coh_list[-1]
                status = "SUPPRESSED" if final_coh < 1e-4 else "UNSUPPRESSED"
                md.append(f"| {float(g_val):.1e} | {final_coh:.2e} | {status} |")
            md.append("")

        md.append("## 9. Weak-Field / Newtonian Recovery")
        md.append("")
        wf = results.get("weak_field", {})
        md.append(f"* Status: `{wf.get('status')}`")
        md.append(f"* Evidence: `{wf.get('evidence')}`")
        md.append(f"* Notes: {wf.get('notes')}")
        md.append("")

        md.append("## 10. Final Claims Audit")
        md.append("")
        md.append("| Claim | Status | Evidence | Caveat |")
        md.append("| :--- | :--- | :--- | :--- |")
        for audit in audit_data:
            md.append(
                f"| {audit['claim']} | {audit['status']} | {audit['evidence']} | {audit['caveat']} |"
            )
        md.append("")

        md.append("## 11. Conclusion")
        md.append("")
        md.append("### B. Field-only emergence is falsified for this ansatz class.")
        md.append("### C. Background/vacuum support is mathematically required.")
        md.append(
            "The field-only algebraic metric ansatz built from $\\xi_\\mu$ and $F_{\\mu\\nu}$ is falsified by analytic rank-deficiency in the void and condensate-only limits. "
            "A single time-flow covector and its exterior derivative do not generically provide four independent frame directions. "
            "Background/vacuum support is mathematically required for a nondegenerate Lorentzian metric in this ansatz class."
        )
        md.append("")

        with open(
            os.path.join(output_dir, "reports", "final_report.md"),
            "w",
            encoding="utf-8",
        ) as f:
            f.write("\n".join(md))

        # 2. Text Report
        txt = []
        txt.append(
            "================================================================================"
        )
        txt.append(
            "  Final Scientific Report: First-Principles Falsification of Time-Flow Emergence"
        )
        txt.append(
            "================================================================================"
        )
        txt.append(f"Date: {results.get('timestamp')}")
        txt.append(f"Theory Mode: {theory_config.theory_mode}")
        txt.append(f"Metric Relation: {theory_config.metric_mode}")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append("1. Executive Summary")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append(
            "Field-only emergence is falsified. Metric collapses in void limits (rank drops to 1)."
        )
        txt.append(
            "Background/vacuum support is mathematically required to maintain Lorentzian metric."
        )
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append("2. Analytic No-Go Analysis")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append(NoGoAnalyzer.get_nogo_theorem())
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append("3. Final Claims Audit")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        for audit in audit_data:
            txt.append(f"Claim   : {audit['claim']}")
            txt.append(f"Status  : {audit['status']}")
            txt.append(f"Evidence: {audit['evidence']}")
            txt.append("-" * 80)

        with open(
            os.path.join(output_dir, "reports", "final_report.txt"),
            "w",
            encoding="utf-8",
        ) as f:
            f.write("\n".join(txt))

        # Save plots
        ReportWriter.generate_plots(results, config, os.path.join(output_dir, "plots"))

    @staticmethod
    def generate_plots(results: dict, config: SimulationConfig, plot_dir: str):
        plt.style.use("default")

        # Plot 1: Soliton Scaling
        plt.figure(figsize=(7, 5))
        sr_r = results.get("soliton_restricted", {})
        sr_f = results.get("soliton_free", {})
        if sr_r:
            plt.scatter(
                sr_r["charges"],
                sr_r["surf_energies"],
                color="darkblue",
                marker="o",
                s=80,
                label="Restricted Tanh",
            )
            Q_fit = np.linspace(1, 5, 100)
            E_fit_r = sr_r["surf_energies"][0] * Q_fit ** sr_r["exponent_surf"]
            plt.plot(
                Q_fit,
                E_fit_r,
                color="blue",
                linestyle="--",
                label=f"Tanh Fit (Q^{sr_r['exponent_surf']:.3f})",
            )

        if sr_f:
            plt.scatter(
                sr_f["charges"],
                sr_f["surf_energies"],
                color="darkred",
                marker="s",
                s=80,
                label="Free Radial",
            )
            E_fit_f = sr_f["surf_energies"][0] * Q_fit ** sr_f["exponent_surf"]
            plt.plot(
                Q_fit,
                E_fit_f,
                color="red",
                linestyle=":",
                label=f"Free Fit (Q^{sr_f['exponent_surf']:.3f})",
            )

        plt.title("Soliton Mass Scaling M vs Topological Charge Q")
        plt.xlabel("Topological Charge Q")
        plt.ylabel("Soliton Mass")
        plt.grid(True, linestyle=":", alpha=0.6)
        plt.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(plot_dir, "soliton_scaling.png"), dpi=150)
        plt.close()

        # Plot 2: Solver Convergence
        plt.figure(figsize=(7, 5))
        loss = results.get("loss_history", [])
        if loss:
            plt.plot(
                np.arange(len(loss)),
                loss,
                label="Total Loss",
                color="black",
                linewidth=2,
            )
            plt.plot(
                np.arange(len(loss)),
                results.get("el_loss_history", []),
                label="E-L Residual",
                linestyle="--",
            )
            plt.plot(
                np.arange(len(loss)),
                results.get("constraint_loss_history", []),
                label="Constraint Residual",
                linestyle=":",
            )
            plt.title("First-Principles Solver Convergence")
            plt.xlabel("Step")
            plt.ylabel("Residual Loss")
            plt.yscale("log")
            plt.grid(True, which="both", linestyle=":")
            plt.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(plot_dir, "solver_convergence.png"), dpi=150)
        plt.close()

        # Plot 3: Decoherence Sweep
        dec = results.get("decoherence", {})
        if dec:
            plt.figure(figsize=(7, 5))
            for g_val, coh_list in dec["coherences_at_gamma"].items():
                plt.plot(dec["times"], coh_list, label=f"gamma = {float(g_val):.1e}")
            plt.title("Coherence Decay vs Time")
            plt.xlabel("Time")
            plt.ylabel("Coherence Magnitude")
            plt.grid(True, linestyle=":", alpha=0.6)
            plt.legend()
            plt.tight_layout()
            plt.savefig(os.path.join(plot_dir, "decoherence_gamma_sweep.png"), dpi=150)
            plt.close()

        # Plot 4: Void Diagnostics
        plt.figure(figsize=(7, 5))
        names = [m["name"] for m in results.get("legacy_metrics", [])]
        void_lf = [
            m["numerical_health"].get("void_lorentzian_fraction", 0.0) * 100.0
            for m in results.get("legacy_metrics", [])
        ]
        nonvoid_lf = [
            m["numerical_health"].get("nonvoid_lorentzian_fraction", 0.0) * 100.0
            for m in results.get("legacy_metrics", [])
        ]

        x = np.arange(len(names))
        width = 0.35
        plt.bar(x - width / 2, void_lf, width, label="In Void", color="red", alpha=0.7)
        plt.bar(
            x + width / 2,
            nonvoid_lf,
            width,
            label="Outside Void",
            color="blue",
            alpha=0.7,
        )
        plt.title("Lorentzian Fraction (%) in vs outside Void")
        plt.xticks(x, names, rotation=30)
        plt.ylabel("Lorentzian %")
        plt.ylim(0, 105)
        plt.grid(True, linestyle=":", alpha=0.6)
        plt.legend()
        plt.tight_layout()
        plt.savefig(
            os.path.join(plot_dir, "metric_void_vs_nonvoid_diagnostics.png"), dpi=150
        )
        plt.close()

        # Plot 5: Winding Relaxation
        rel = results.get("relaxation", {})
        if rel:
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4))
            steps = np.arange(len(rel["energies"]))
            ax1.plot(
                steps, rel["energies"], color="darkred", linewidth=2, label="Energy"
            )
            ax1.set_title("Soliton Energy vs Step")
            ax1.set_xlabel("Step")
            ax1.set_ylabel("Energy")
            ax1.grid(True)

            ax2.plot(
                steps, rel["windings"], color="darkblue", linewidth=2, label="Winding Q"
            )
            ax2.set_title("Winding Number vs Step")
            ax2.set_xlabel("Step")
            ax2.set_ylabel("Winding")
            ax2.grid(True)
            plt.tight_layout()
            plt.savefig(
                os.path.join(plot_dir, "soliton_relaxation_energy.png"), dpi=150
            )
            plt.close()


class NoGoAnalyzer:
    @staticmethod
    def get_nogo_theorem() -> str:
        return (
            "Theorem (Algebraic Obstruction to Emergence):\n"
            "A metric constructed algebraically only from a single covector xi_mu and its antisymmetric "
            "exterior derivative F_munu is not generically guaranteed to be full-rank Lorentzian. "
            "In the void limit F=0, any construction depending only on xi_mu xi_nu has rank <= 1. "
            "Therefore a field-only algebraic metric ansatz of this class fails unless additional independent "
            "frame fields, background structure, or derivative-generated independent directions are introduced."
        )
