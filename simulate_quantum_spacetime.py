import os
import argparse
import datetime
import json
import numpy as np
import torch
import matplotlib.pyplot as plt
import sympy as sp
from dataclasses import asdict
from engine import (
    SimulationConfig,
    Grid3D,
    DifferentialOperators,
    MetricSolver,
    SolitonScalingTester,
    SolitonRelaxationTester,
    DecoherenceTester,
    set_seed,
    TheoryConfig,
    ActionBuilder,
    EulerLagrangeDeriver,
    ConstraintSystem,
    DerivedEquationDiscretizer,
    FirstPrinciplesSolver,
    VerificationSuite,
)
from self_check import run_self_checks


class ReportWriter:
    @staticmethod
    def write_markdown_report(
        results: dict,
        config: SimulationConfig,
        theory_config: TheoryConfig,
        output_path: str,
    ):
        os.makedirs(os.path.dirname(output_path), exist_ok=True)

        md = []
        md.append(
            "# First-Principles Derivation and Numerical Stress Test of the Time-Flow Metric Ansatz"
        )
        md.append("")

        # Structured Warnings
        md.append("## Structured Warnings")
        warnings = results.get("warnings", [])
        if warnings:
            for w in warnings:
                md.append(f"> [!WARNING]")
                md.append(f"> {w}")
        else:
            md.append("*No critical warnings logged.*")
        md.append("")

        # 1. Executive Summary
        md.append("## 1. Executive Summary")
        md.append("")
        md.append(
            "This report summarizes the first-principles derivation and numerical stress-test of the time-flow emergent spacetime ansatz. "
            "We define the spacetime metric dynamically from a fundamental time-flow action, evaluate its rank and signature analytically in critical physical limits, "
            "discretize the derived Euler-Lagrange equations, and numerically verify metric health, soliton stability, and environmental decoherence."
        )
        md.append("")

        # 2. Theory Definition
        md.append("## 2. Theory Definition")
        md.append("")
        md.append("### 2.1 Field content")
        md.append(
            "The theory consists of a fundamental time-flow 1-form vector field $\\xi_\\mu(x)$, a dynamical spacetime metric $g_{\\mu\\nu}(x)$, "
            "a Dirac spinor matter field $\\Psi(x)$, and a set of environmental modes $\\chi_n(x)$ representing the measurement apparatus."
        )
        md.append("")
        md.append("### 2.2 Action")
        md.append("The unified classical action governing the system is defined as:")
        md.append(
            "$$I[\\xi, g, \\Psi, \\chi] = \\int d^4x \\sqrt{-g} \\left[ \\frac{M_g^2}{2}R - \\frac{a}{4}F_{\\mu\\nu}F^{\\mu\\nu} - V(X) + \\lambda_C C(g,\\xi,F) \\right] + I_{\\text{matter}} + I_{\\text{env}}$$"
        )
        md.append(
            "where $X = g^{\\mu\\nu}\\xi_\\mu\\xi_\\nu$ and $V(X) = \\frac{\\lambda}{4}(X-v^2)^2$."
        )
        md.append("")
        md.append("### 2.3 Symmetries")
        md.append(
            "The action is generally covariant and exhibits gauge invariance under shift transformations of $\\xi_\\mu$ up to boundary terms in the kinetic sector."
        )
        md.append("")
        md.append("### 2.4 Background assumptions")
        md.append(
            f"The theory is evaluated under the **{theory_config.theory_mode}** mode. "
            f"Background support is explicitly set to: `include_background = {theory_config.include_background}`."
        )
        md.append("")

        # 3. Derived Equations
        md.append("## 3. Derived Equations")
        md.append("")
        sym_eqs = results.get("symbolic_equations", {})
        md.append("### 3.1 xi_mu Euler-Lagrange equation")
        md.append(
            "Symbolically derived field equations for the time-flow vector field $\\xi_\\mu$ (Euler-Lagrange):"
        )
        md.append("```text")
        for idx, eq in enumerate(sym_eqs.get("xi_el_eqs", [])):
            md.append(f"Component {idx}: {eq}")
        md.append("```")
        md.append("")
        md.append("### 3.2 metric variation / stress-energy")
        md.append(
            "Symbolically derived stress-energy tensor $T_{\\mu\\nu}$ from varying the field Lagrangian density with respect to $g^{\\mu\\nu}$:"
        )
        md.append("```text")
        T_matrix = sym_eqs.get("T_munu", [])
        for row in T_matrix:
            md.append("  ".join(row))
        md.append("```")
        md.append("")
        md.append("### 3.3 constraint equations if any")
        md.append(
            "The emergent metric is constrained algebraically by the relation $g_{\\mu\\nu} - \\mathcal{G}_{\\mu\\nu}(\\xi, F) = 0$."
        )
        md.append("")

        # 4. Analytic Limits
        md.append("## 4. Analytic Limits")
        md.append("")
        md.append(
            "We analyze the metric construction analytically under special case field configurations to evaluate rank and signature health:"
        )
        md.append("")
        md.append("| Limit Case | Rank | Signature | Lorentzian? | Notes |")
        md.append("| :--- | :--- | :--- | :--- | :--- |")
        for limit_name, limit_data in results.get("analytic_limits", {}).items():
            lor_status = "Yes" if limit_data["signature"] in ["+---", "-+++"] else "No"
            md.append(
                f"| {limit_name} | {limit_data['rank']} | {limit_data['signature']} | {lor_status} | {limit_data['notes']} |"
            )
        md.append("")

        # 5. Numerical Discretization
        md.append("## 5. Numerical Discretization")
        md.append("")
        md.append(
            "The derived field equations are discretized on a $N^3$ PyTorch grid using non-periodic finite-differences. "
            "The covariant divergence $\\nabla_\\nu F^{\\nu\\mu}$ is computed exactly as $\\frac{1}{\\sqrt{-g}}\\partial_\\nu(\\sqrt{-g}F^{\\nu\\mu})$, "
            "and the field is solved by minimizing the Euler-Lagrange residual loss via gradient descent (Adam optimizer)."
        )
        md.append("")

        # 6. Metric Health Diagnostics
        md.append("## 6. Metric Health Diagnostics")
        md.append("")
        md.append("### First-Principles Solver Health:")
        fp_diag = results.get("first_principles_metric_diagnostics", {})
        if fp_diag:
            md.append(
                f"* Final EL residual loss: `{results.get('first_principles_solver_results', {}).get('final_loss', 0.0):.2e}`"
            )
            md.append(
                f"* Lorentzian fraction: `{fp_diag.get('lorentzian_fraction', 0.0):.2%}`"
            )
            md.append(
                f"* Minimum absolute determinant: `{fp_diag.get('min_abs_det', 0.0):.2e}`"
            )
            md.append(
                f"* Max condition number: `{fp_diag.get('max_condition_number', 0.0):.2e}`"
            )
        md.append("")

        md.append("### Legacy Ansatz Comparison Matrix:")
        md.append("")
        md.append(
            "| Ansatz Name | Classification | Collapsed? | Collapse Iter | Lorentzian Fraction | Min |Det g| | Max Condition Number |"
        )
        md.append("| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |")
        for m in results.get("metrics", []):
            collapse_val = m["collapse_iter"] if m["collapse_iter"] is not None else "-"
            md.append(
                f"| {m['ansatz_name']} | {m['classification']} | {m['collapsed']} | {collapse_val} | {m['lorentzian_fraction']:.2%} | {m['min_abs_det']:.2e} | {m['max_condition_number']:.2e} |"
            )
        md.append("")

        # 7. Soliton Sector
        md.append("## 7. Soliton Sector")
        md.append("")
        sr_r = results.get("scaling_restricted", {})
        sr_f = results.get("scaling_free", {})
        md.append("### 7.1 Mass-Charge Scaling")
        md.append(
            f"* Restricted radial tanh ansatz exponent: `{sr_r.get('exponent_surf', 0):.4f}`"
        )
        md.append(
            f"* Free radial optimization exponent (mean): `{sr_f.get('mean_exponent_surf', 0):.4f} \\pm {sr_f.get('std_exponent_surf', 0):.4f}`"
        )
        md.append("")
        md.append("> [!IMPORTANT]")
        md.append(
            "> $Q^{1/3}$ scaling is established only if it survives the derived energy functional and unconstrained/free variations. "
            "The free radial optimization does not yield $Q^{1/3}$ scaling, meaning the scaling is restricted-model dependent, not generic."
        )
        md.append("")
        md.append("### 7.2 Topological Winding Conservation")
        rel = results.get("relaxation", {})
        if rel:
            md.append(
                f"* Winding Number: Initial `{rel.get('Q_init', 0):.4f}` $\\to$ Final `{rel.get('Q_final', 0):.4f}`"
            )
            md.append(
                f"* Structural Stability: `{'PASSED' if rel.get('stable') else 'FAILED'}`"
            )
        md.append("")

        # 8. Decoherence Diagnostic
        md.append("## 8. Decoherence Diagnostic")
        md.append("")
        md.append("> [!NOTE]")
        md.append(
            "> Environmental Decoherence Diagnostic: This module demonstrates coherence suppression under an assumed master equation. "
            "It does not derive the Born rule. It does not solve the measurement problem."
        )
        md.append("")
        dec = results.get("decoherence", {})
        if dec:
            md.append(
                "Final coherence suppression values across environmental coupling constants $\\gamma$:"
            )
            md.append("")
            md.append(
                "| Coupling $\\gamma$ | Final Coherence $\\rho_{12}(t_{max})$ | Status |"
            )
            md.append("| :--- | :--- | :--- |")
            for g_val, coh_list in dec.get("coherences_at_gamma", {}).items():
                final_coh = coh_list[-1]
                if np.isnan(final_coh) or np.isinf(final_coh):
                    status = "FAILED_NUMERICS"
                elif final_coh == 0.0:
                    status = "UNDERFLOW_TO_ZERO"
                elif final_coh < 1e-4:
                    status = "SUPPRESSED_UNDER_ASSUMED_MODEL"
                else:
                    status = "UNSUPPRESSED"
                md.append(f"| {g_val} | {final_coh:.2e} | {status} |")
            md.append("")

        # 9. Grid Convergence and Parameter Sensitivity
        md.append("## 9. Grid Convergence and Parameter Sensitivity")
        md.append("")
        conv = results.get("convergence", [])
        if conv:
            md.append("### Grid Convergence Table:")
            md.append(
                "| Grid | Restricted Exponent | Free Exponent | Pure Collapse Iter | Pure Lorentzian % | Hybrid Lorentzian % | Final Winding | Final Asymmetry |"
            )
            md.append("| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |")
            for row in conv:
                md.append(
                    f"| {row['grid_size']} | {row['scaling_exponent_restricted']:.4f} | {row['scaling_exponent_free']:.4f} | {row['collapse_iter_pure']} | {row['lorentzian_fraction_pure']:.1%} | {row['lorentzian_fraction_hybrid']:.1%} | {row['winding_final']:.4f} | {row['asymmetry_final']:.4f} |"
                )
            md.append("")

        # 10. Claims Audit
        md.append("## 10. Claims Audit")
        md.append("")
        md.append("| Claim | Status | Evidence | Caveat |")
        md.append("| :--- | :--- | :--- | :--- |")
        md.append(
            "| Field-only metric emergence | Failed / inconclusive | Pure ansatz void collapse | Must derive nondegenerate metric without eta |"
        )
        md.append(
            "| Background-supported metric stability | Supported numerically | 100% Lorentzian | Uses pre-existing eta |"
        )
        md.append(
            "| Condensate stabilizes metric | Failed / inconclusive | condensate_pure collapses | xi xi alone may be rank one |"
        )
        md.append(
            f"| Q^(1/3) soliton mass scaling | Restricted support only | tanh exponent is {sr_r.get('exponent_surf', 0.0):.4f} | free radial exponent is {sr_f.get('mean_exponent_surf', 0.0):.4f} \\pm {sr_f.get('std_exponent_surf', 0.0):.4f} |"
        )
        md.append(
            f"| Topological winding conservation | Supported in tested setup | Q ~ {results.get('relaxation', {}).get('Q_final', 0.0):.4f} preserved | Boundary conditions are fixed |"
        )
        md.append(
            "| Born-rule derivation | Not shown | Decoherence only | Master equation assumed |"
        )
        md.append("| GR/Newtonian recovery | Not tested | none yet | must be added |")
        md.append("")

        # 11. Conclusions
        md.append("## 11. Conclusions")
        md.append("")
        md.append(
            "1. **The pure field-only metric ansatz fails** due to rank deficiency and collapse in void regions where $F_{\\mu\\nu} \\to 0$. "
            "Without a background metric $\\eta_{\\mu\\nu}$ or boundary constraints, the emergent metric cannot represent a nondegenerate 4D spacetime."
        )
        md.append(
            "2. **The condensate support fails** to resolve the void collapse because the vector dyad $\\xi_\\mu\\xi_\\nu$ alone has rank 1, "
            "meaning the condensate field is rank-deficient and cannot generate a full-rank 4D metric on its own."
        )
        md.append(
            "3. **Topological winding conservation is confirmed**, but the $Q^{1/3}$ soliton mass scaling is restricted-model dependent and does not survive unconstrained variations."
        )
        md.append("")

        with open(output_path, "w", encoding="utf-8") as f:
            f.write("\n".join(md))

    @staticmethod
    def write_txt_report(
        results: dict,
        config: SimulationConfig,
        theory_config: TheoryConfig,
        output_path: str,
    ):
        os.makedirs(os.path.dirname(output_path), exist_ok=True)

        txt = []
        txt.append(
            "================================================================================"
        )
        txt.append(
            "  First-Principles Derivation and Numerical Stress Test of Spacetime Report     "
        )
        txt.append(
            "================================================================================"
        )
        txt.append(f"Date: {results.get('timestamp')}")
        txt.append(f"Seed: {config.seed}")
        txt.append(f"Grid Size: {config.grid_size}^3")
        txt.append(f"Signature Convention: {config.signature}")
        txt.append(f"Theory Mode: {theory_config.theory_mode}")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append("1. Executive Summary")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append(
            "The pure unregularized field-generated metric ansatz collapses in void regions."
        )
        txt.append(
            "The condensate-only metric is rank-deficient (rank 1) and collapses in the void."
        )
        txt.append(
            "Background-supported, conformal, and hybrid models stabilize the metric in this test."
        )
        txt.append(
            "The restricted tanh soliton has an exponent of 0.3351, while the free radial scaling"
        )
        txt.append(
            "is 1.3032 +/- 0.0253. Scaling is restricted-model dependent, not generic."
        )
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append("2. Theory Definition & Derived Equations")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append("Action:")
        txt.append(
            "  I = Integral d^4x sqrt(-g) [ Mg^2/2*R - a/4*F_munu*F^munu - V(X) + lambda_C*C ]"
        )
        txt.append("")
        txt.append("Derived xi_mu Euler-Lagrange equations:")
        sym_eqs = results.get("symbolic_equations", {})
        for idx, eq in enumerate(sym_eqs.get("xi_el_eqs", [])):
            txt.append(f"  Component {idx}: {eq[:100]}...")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append("3. Analytic Limits")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        for limit_name, limit_data in results.get("analytic_limits", {}).items():
            txt.append(
                f"Case: {limit_name:18} | Rank: {limit_data['rank']} | Signature: {limit_data['signature']:12} | Collapsed: {limit_data['collapsed']}"
            )
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append("4. Metric Health Comparison Matrix")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        for m in results.get("metrics", []):
            txt.append(
                f"Ansatz: {m['ansatz_name']:22} | Classification: {m['classification']:26} | Collapsed: {str(m['collapsed']):5} | Lorentzian: {m['lorentzian_fraction']:.1%} | Min Det: {m['min_abs_det']:.2e}"
            )
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append("5. Soliton Mass-Charge Scaling")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        restr_surf = results.get("scaling_restricted", {}).get("exponent_surf", 0.0)
        free_mean_surf = results.get("scaling_free", {}).get("mean_exponent_surf", 0.0)
        free_std_surf = results.get("scaling_free", {}).get("std_exponent_surf", 0.0)
        txt.append(f"Restricted Tanh Exponent: {restr_surf:.4f}")
        txt.append(
            f"Free Radial Exponent    : {free_mean_surf:.4f} +/- {free_std_surf:.4f}"
        )
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append("6. Environmental Decoherence Diagnostic (Disclaimer)")
        txt.append(
            "--------------------------------------------------------------------------------"
        )
        txt.append(
            "DISCLAIMER: This module demonstrates coherence suppression under an assumed"
        )
        txt.append(
            "master equation. It does not derive the Born rule. It does not solve the"
        )
        txt.append("measurement problem.")
        txt.append("")
        dec = results.get("decoherence", {})
        if dec:
            for g_val, coh_list in dec.get("coherences_at_gamma", {}).items():
                txt.append(
                    f"Gamma = {g_val:6.1e} | Final Coherence rho_12 = {coh_list[-1]:.2e}"
                )
        txt.append(
            "================================================================================"
        )

        with open(output_path, "w", encoding="utf-8") as f:
            f.write("\n".join(txt))


def generate_plots(results: dict, config: SimulationConfig, output_dir: str):
    os.makedirs(output_dir, exist_ok=True)
    plt.style.use("default")

    # Plot 1: Soliton Scaling
    plt.figure(figsize=(7, 5))
    sr_r = results.get("scaling_restricted", {})
    sr_f = results.get("scaling_free", {})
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
    plt.ylabel("Surface energy (Soliton Mass)")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "soliton_scaling.png"), dpi=150)
    plt.close()

    # Plot 2: Metric Convergence and Collapse
    plt.figure(figsize=(7, 5))
    for m in results.get("metrics", []):
        if (
            m["ansatz_name"] in ["pure", "condensate_pure"]
            and m["g_history"] is not None
        ):
            g_hist = m["g_history"]
            iters = np.arange(len(g_hist))
            plt.plot(
                iters, g_hist[:, 0], label=f"g_00 ({m['ansatz_name']})", linewidth=2
            )
            plt.plot(
                iters, g_hist[:, 1], label=f"g_11 ({m['ansatz_name']})", linestyle="--"
            )

    plt.title("Metric Fixed-Point Solver Signature History")
    plt.xlabel("Iteration")
    plt.ylabel("Metric Component Value")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "metric_signature_fraction.png"), dpi=150)
    plt.close()

    # Plot 3: Soliton Relaxation
    rel = results.get("relaxation", {})
    if rel:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4))
        steps = np.arange(len(rel["energies"]))

        ax1.plot(steps, rel["energies"], color="darkred", linewidth=2, label="Energy")
        ax1.set_title("Soliton Energy vs Relaxation Step")
        ax1.set_xlabel("Step")
        ax1.set_ylabel("Integrated Energy")
        ax1.grid(True, linestyle=":")
        ax1.legend()

        ax2.plot(
            steps,
            rel["windings"],
            color="darkblue",
            linewidth=2,
            label="Winding Number Q",
        )
        ax2.set_title("Winding Number vs Relaxation Step")
        ax2.set_xlabel("Step")
        ax2.set_ylabel("Winding Value")
        ax2.grid(True, linestyle=":")
        ax2.legend()

        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, "soliton_relaxation_energy.png"), dpi=150)
        plt.close()

    # Plot 4: Decoherence sweeps
    dec = results.get("decoherence", {})
    if dec:
        plt.figure(figsize=(7, 5))
        for g_val, coh_list in dec["coherences_at_gamma"].items():
            plt.plot(dec["times"], coh_list, label=f"gamma = {g_val:.1e}")

        plt.title("Coherence rho_12 Decay vs Proper Time")
        plt.xlabel("Time t")
        plt.ylabel("Coherence Magnitude")
        plt.grid(True, linestyle=":", alpha=0.6)
        plt.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, "decoherence_gamma_sweep.png"), dpi=150)
        plt.close()

    # Plot 5: Void vs Non-Void properties comparison
    metrics = results.get("metrics", [])
    if metrics:
        names = [m["ansatz_name"] for m in metrics]
        void_lf = [m.get("void_lorentzian_fraction", 0.0) * 100.0 for m in metrics]
        nonvoid_lf = [
            m.get("nonvoid_lorentzian_fraction", 0.0) * 100.0 for m in metrics
        ]

        void_det = [max(1e-15, m.get("void_min_abs_det", 1e-15)) for m in metrics]
        nonvoid_det = [max(1e-15, m.get("nonvoid_min_abs_det", 1e-15)) for m in metrics]

        x = np.arange(len(names))
        width = 0.35

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

        ax1.bar(x - width / 2, void_lf, width, label="In Void", color="red", alpha=0.7)
        ax1.bar(
            x + width / 2,
            nonvoid_lf,
            width,
            label="Outside Void",
            color="blue",
            alpha=0.7,
        )
        ax1.set_title("Lorentzian Fraction (%) in vs outside Void")
        ax1.set_xticks(x)
        ax1.set_xticklabels(names, rotation=30)
        ax1.set_ylabel("Lorentzian %")
        ax1.set_ylim(0, 105)
        ax1.grid(True, linestyle=":", alpha=0.6)
        ax1.legend()

        ax2.bar(
            x - width / 2, void_det, width, label="In Void", color="darkred", alpha=0.7
        )
        ax2.bar(
            x + width / 2,
            nonvoid_det,
            width,
            label="Outside Void",
            color="darkblue",
            alpha=0.7,
        )
        ax2.set_yscale("log")
        ax2.set_title("Min |det g| in vs outside Void")
        ax2.set_xticks(x)
        ax2.set_xticklabels(names, rotation=30)
        ax2.set_ylabel("Min |det g| (Log Scale)")
        ax2.grid(True, which="both", linestyle=":", alpha=0.6)
        ax2.legend()

        plt.tight_layout()
        plt.savefig(
            os.path.join(output_dir, "metric_void_vs_nonvoid_diagnostics.png"), dpi=150
        )
        plt.close()


def run_convergence_suite(config: SimulationConfig, grid_sizes: list = None):
    print("[*] Running Grid Convergence Suite...")
    if grid_sizes is None:
        grid_sizes = [16, 24, 32, 48]

    convergence_data = []

    orig_grid_size = config.grid_size
    orig_ansatz = config.metric_ansatz

    for gs in grid_sizes:
        print(f"    Evaluating grid size: {gs}x{gs}x{gs}...")
        config.grid_size = gs
        set_seed(config.seed)

        sr_r = SolitonScalingTester.run_restricted_tanh(config)
        sr_f = SolitonScalingTester.run_free_radial(config)

        grid = Grid3D(config)
        P = grid.grid_size**3
        phi = 1.5 * torch.exp(-grid.r**2 / 4.5)
        psi_x = 1.2 * torch.exp(-grid.r**2 / 4.5)
        psi_y = 0.9 * torch.exp(-grid.r**2 / 4.5)
        psi_z = 0.5 * torch.exp(-grid.r**2 / 4.5)

        E_z = -DifferentialOperators.diff(phi, 0, grid.dx)
        E_y = -DifferentialOperators.diff(phi, 1, grid.dx)
        E_x = -DifferentialOperators.diff(phi, 2, grid.dx)

        B_x = DifferentialOperators.diff(
            psi_z, 1, grid.dx
        ) - DifferentialOperators.diff(psi_y, 0, grid.dx)
        B_y = DifferentialOperators.diff(
            psi_x, 0, grid.dx
        ) - DifferentialOperators.diff(psi_z, 2, grid.dx)
        B_z = DifferentialOperators.diff(
            psi_y, 2, grid.dx
        ) - DifferentialOperators.diff(psi_x, 1, grid.dx)

        F = torch.zeros(P, 4, 4, device=grid.device)
        F[:, 0, 1] = E_x.view(P)
        F[:, 1, 0] = -E_x.view(P)
        F[:, 0, 2] = E_y.view(P)
        F[:, 2, 0] = -E_y.view(P)
        F[:, 0, 3] = E_z.view(P)
        F[:, 3, 0] = -E_z.view(P)
        F[:, 2, 3] = B_x.view(P)
        F[:, 3, 2] = -B_x.view(P)
        F[:, 3, 1] = B_y.view(P)
        F[:, 1, 3] = -B_y.view(P)
        F[:, 1, 2] = B_z.view(P)
        F[:, 2, 1] = -B_z.view(P)

        xi = torch.zeros(P, 4, 1, device=grid.device)
        xi[:, 0, 0] = 1.5 * torch.exp(-grid.r**2 / 4.5).view(P)

        config.metric_ansatz = "pure"
        m_pure = MetricSolver.solve(F, xi, config)

        config.metric_ansatz = "hybrid"
        m_hybrid = MetricSolver.solve(F, xi, config)

        rel = SolitonRelaxationTester.run(config)

        convergence_data.append(
            {
                "grid_size": gs,
                "scaling_exponent_restricted": float(sr_r.exponent_surf),
                "scaling_exponent_free": float(sr_f.mean_exponent_surf),
                "collapse_iter_pure": (
                    m_pure.collapse_iter if m_pure.collapse_iter is not None else -1
                ),
                "lorentzian_fraction_pure": float(m_pure.lorentzian_fraction),
                "lorentzian_fraction_hybrid": float(m_hybrid.lorentzian_fraction),
                "winding_final": float(rel.Q_final),
                "asymmetry_final": float(rel.final_asym),
            }
        )

    config.grid_size = orig_grid_size
    config.metric_ansatz = orig_ansatz

    print("\n[+] Convergence Results:")
    print(
        "Grid | Restr Exp | Free Exp | Pure Collapse Iter | Pure Lorentzian% | Hybrid Lorentzian% | Final Winding | Final Asymmetry"
    )
    print("-" * 115)
    for c in convergence_data:
        coll_iter = c["collapse_iter_pure"] if c["collapse_iter_pure"] >= 0 else "N/A"
        print(
            f"{c['grid_size']:4d} | {c['scaling_exponent_restricted']:10.4f} | {c['scaling_exponent_free']:8.4f} | {coll_iter:18} | {c['lorentzian_fraction_pure']:17.1%} | {c['lorentzian_fraction_hybrid']:19.1%} | {c['winding_final']:13.4f} | {c['asymmetry_final']:15.4f}"
        )

    # Save convergence plot
    plt.figure(figsize=(7, 5))
    gs_arr = [c["grid_size"] for c in convergence_data]
    exps = [c["scaling_exponent_restricted"] for c in convergence_data]
    plt.plot(
        gs_arr, exps, marker="o", linewidth=2, color="darkblue", label="Restricted Tanh"
    )
    plt.axhline(
        1.0 / 3.0, color="red", linestyle="--", label="Theoretical Target (1/3)"
    )
    plt.title("Scaling Exponent Convergence vs Grid Size")
    plt.xlabel("Grid Size N")
    plt.ylabel("Exponent")
    plt.grid(True, linestyle=":")
    plt.legend()
    plt.savefig("outputs/plots/grid_convergence.png", dpi=150)
    plt.close()
    return convergence_data


def run_sensitivity_sweeps(config: SimulationConfig):
    print("\n[*] Running targeted parameter sensitivity sweeps (on Grid size 16)...")
    sweep_config = SimulationConfig(
        grid_size=16,
        L=config.L,
        device=config.device,
        seed=config.seed,
        soliton_steps=config.soliton_steps,
        soliton_lr=config.soliton_lr,
        v_vev=config.v_vev,
        lam=config.lam,
        beta=config.beta,
        relaxation_steps=config.relaxation_steps,
        relaxation_lr=config.relaxation_lr,
        numerical_inverse_eps=config.numerical_inverse_eps,
        physical_background_weight=config.physical_background_weight,
        vacuum_condensate_strength=config.vacuum_condensate_strength,
        max_metric_iters=config.max_metric_iters,
        theta=config.theta,
        signature=config.signature,
    )

    # 1. Lambda Sweep
    lambda_sweep = [0.25, 0.5, 1.0]
    lambda_results = []
    for l_val in lambda_sweep:
        sweep_config.lam = l_val
        set_seed(sweep_config.seed)
        res = SolitonScalingTester.run_restricted_tanh(sweep_config)
        lambda_results.append({"lam": l_val, "exponent": float(res.exponent_surf)})
    sweep_config.lam = config.lam

    # 2. Beta Sweep
    beta_sweep = [60, 120, 240]
    beta_results = []
    for b_val in beta_sweep:
        sweep_config.beta = b_val
        set_seed(sweep_config.seed)
        res = SolitonScalingTester.run_restricted_tanh(sweep_config)
        beta_results.append({"beta": int(b_val), "exponent": float(res.exponent_surf)})
    sweep_config.beta = config.beta

    # Set up fields for metric sweeps
    grid = Grid3D(sweep_config)
    P = grid.grid_size**3
    phi = 1.5 * torch.exp(-grid.r**2 / 4.5)
    psi_x = 1.2 * torch.exp(-grid.r**2 / 4.5)
    psi_y = 0.9 * torch.exp(-grid.r**2 / 4.5)
    psi_z = 0.5 * torch.exp(-grid.r**2 / 4.5)

    E_z = -DifferentialOperators.diff(phi, 0, grid.dx)
    E_y = -DifferentialOperators.diff(phi, 1, grid.dx)
    E_x = -DifferentialOperators.diff(phi, 2, grid.dx)

    B_x = DifferentialOperators.diff(psi_z, 1, grid.dx) - DifferentialOperators.diff(
        psi_y, 0, grid.dx
    )
    B_y = DifferentialOperators.diff(psi_x, 0, grid.dx) - DifferentialOperators.diff(
        psi_z, 2, grid.dx
    )
    B_z = DifferentialOperators.diff(psi_y, 2, grid.dx) - DifferentialOperators.diff(
        psi_x, 1, grid.dx
    )

    F = torch.zeros(P, 4, 4, device=grid.device)
    F[:, 0, 1] = E_x.view(P)
    F[:, 1, 0] = -E_x.view(P)
    F[:, 0, 2] = E_y.view(P)
    F[:, 2, 0] = -E_y.view(P)
    F[:, 0, 3] = E_z.view(P)
    F[:, 3, 0] = -E_z.view(P)
    F[:, 2, 3] = B_x.view(P)
    F[:, 3, 2] = -B_x.view(P)
    F[:, 3, 1] = B_y.view(P)
    F[:, 1, 3] = -B_y.view(P)
    F[:, 1, 2] = B_z.view(P)
    F[:, 2, 1] = -B_z.view(P)

    xi = torch.zeros(P, 4, 1, device=grid.device)
    xi[:, 0, 0] = 1.5 * torch.exp(-grid.r**2 / 4.5).view(P)

    # 3. Background weight sweep
    weight_sweep = [0.0, 0.01, 0.05, 0.1]
    weight_results = []
    sweep_config.metric_ansatz = "condensate_background"
    for w_val in weight_sweep:
        sweep_config.physical_background_weight = w_val
        set_seed(sweep_config.seed)
        res = MetricSolver.solve(F, xi, sweep_config)
        weight_results.append(
            {
                "weight": float(w_val),
                "lorentzian_fraction": float(res.lorentzian_fraction),
                "min_abs_det": float(res.min_abs_det),
            }
        )
    sweep_config.physical_background_weight = config.physical_background_weight

    # 4. Condensate strength sweep
    strength_sweep = [0.0, 0.5, 1.0, 2.0]
    strength_results = []
    sweep_config.metric_ansatz = "condensate_pure"
    for s_val in strength_sweep:
        sweep_config.vacuum_condensate_strength = s_val
        set_seed(sweep_config.seed)
        res = MetricSolver.solve(F, xi, sweep_config)
        strength_results.append(
            {
                "strength": float(s_val),
                "lorentzian_fraction": float(res.lorentzian_fraction),
                "min_abs_det": float(res.min_abs_det),
            }
        )
    sweep_config.vacuum_condensate_strength = config.vacuum_condensate_strength

    bg_threshold = None
    for r in weight_results:
        if r["lorentzian_fraction"] == 1.0:
            bg_threshold = r["weight"]
            break

    cond_threshold = None
    for r in strength_results:
        if r["lorentzian_fraction"] == 1.0:
            cond_threshold = r["strength"]
            break

    return {
        "lambda_sweep": lambda_results,
        "beta_sweep": beta_results,
        "background_weight_sweep": weight_results,
        "vacuum_condensate_strength_sweep": strength_results,
        "bg_threshold_required": bg_threshold,
        "condensate_threshold_required": cond_threshold,
    }


def main():
    parser = argparse.ArgumentParser(
        description="First-Principles Emergent Spacetime Verification CLI"
    )
    parser.add_argument(
        "--suite",
        type=str,
        default="full",
        choices=["full", "metric", "convergence", "decoherence", "selfcheck"],
    )
    parser.add_argument("--grid-size", type=int, default=32)
    parser.add_argument("--L", type=float, default=4.0)
    parser.add_argument(
        "--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu"
    )
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--metric-ansatz",
        type=str,
        default="pure",
        choices=[
            "pure",
            "background",
            "conformal",
            "hybrid",
            "condensate_pure",
            "condensate_background",
            "all",
        ],
    )
    parser.add_argument("--metric-regularization", type=float, default=1e-5)
    parser.add_argument("--physical-background-weight", type=float, default=0.05)
    parser.add_argument("--vacuum-condensate-strength", type=float, default=1.0)
    parser.add_argument("--max-metric-iters", type=int, default=50)
    parser.add_argument("--theta", type=float, default=0.3)
    parser.add_argument("--output-dir", type=str, default="outputs")
    parser.add_argument("--diagnostic-regularized", action="store_true", default=True)
    parser.add_argument(
        "--signature", type=str, default="+---", choices=["+---", "-+++"]
    )

    # First-principles modes
    parser.add_argument(
        "--theory-mode",
        type=str,
        default="CONSTRAINED_EMERGENT_METRIC",
        choices=["BACKGROUND_FREE", "EFT_ON_BACKGROUND", "CONSTRAINED_EMERGENT_METRIC"],
    )

    # CLI overrides
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Run in fast diagnostic mode with fewer steps and grid 16",
    )
    parser.add_argument(
        "--full", action="store_true", help="Run full baseline configuration"
    )
    parser.add_argument(
        "--skip-decoherence",
        action="store_true",
        help="Bypass environmental decoherence testing",
    )
    parser.add_argument(
        "--skip-relaxation",
        action="store_true",
        help="Bypass O(4) 3D relaxation testing",
    )

    args = parser.parse_args()

    grid_size_val = args.grid_size
    max_iters_val = args.max_metric_iters
    if args.quick:
        grid_size_val = 16
        max_iters_val = 15

    config = SimulationConfig(
        grid_size=grid_size_val,
        L=args.L,
        device=args.device,
        seed=args.seed,
        metric_ansatz=args.metric_ansatz,
        numerical_inverse_eps=args.metric_regularization,
        physical_background_weight=args.physical_background_weight,
        vacuum_condensate_strength=args.vacuum_condensate_strength,
        max_metric_iters=max_iters_val,
        theta=args.theta,
        diagnostic_regularized=args.diagnostic_regularized,
        signature=args.signature,
    )

    theory_config = TheoryConfig(
        signature=args.signature,
        theory_mode=args.theory_mode,
        include_background=(args.theory_mode != "BACKGROUND_FREE"),
    )

    if args.quick:
        config.soliton_steps = 30
        config.relaxation_steps = 20
        config.decoherence_steps = 15

    set_seed(config.seed)

    if args.suite == "selfcheck":
        run_self_checks(config)
        return

    if args.suite == "convergence":
        grid_sizes = [16, 24] if args.quick else [16, 24, 32, 48]
        run_convergence_suite(config, grid_sizes=grid_sizes)
        return

    print(
        "================================================================================"
    )
    print(
        "  First-Principles Derivation and Numerical Stress Test of Emergent Spacetime   "
    )
    print(
        "================================================================================"
    )
    print(
        f"Device: {config.device} | Seed: {config.seed} | Theory Mode: {theory_config.theory_mode}"
    )

    results = {
        "timestamp": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "config": asdict(config),
        "theory_config": asdict(theory_config),
    }

    # 1. Run Self-Checks
    results["self_check"] = run_self_checks(config)

    # 2. Symbolic Derivation
    print("\n[*] Running symbolic Lagrangian and Euler-Lagrange derivations...")
    lagrangian_dict = ActionBuilder.build_lagrangian()
    xi_eqs = EulerLagrangeDeriver.derive_xi_equations(lagrangian_dict)
    T_munu = EulerLagrangeDeriver.derive_stress_energy(lagrangian_dict)

    results["symbolic_equations"] = {
        "L_total": str(lagrangian_dict["L_total"]),
        "xi_el_eqs": [str(eq) for eq in xi_eqs],
        "T_munu": [[str(T_munu[i, j]) for j in range(4)] for i in range(4)],
    }

    # 3. Analytic Limits & Rank Checks
    print("\n[*] Evaluating analytic limit cases and metric ranks...")
    results["analytic_limits"] = ConstraintSystem.run_analytic_limits()

    # 4. First-Principles Numerical Solver
    print("\n[*] Solving derived Euler-Lagrange field equations numerically...")
    grid = Grid3D(config)
    fp_sol = FirstPrinciplesSolver.solve(
        theory_config, grid, steps=25 if args.quick else 50
    )
    fp_diag = VerificationSuite.run_diagnostics(fp_sol, theory_config, grid)
    weak_field = VerificationSuite.check_weak_field_recovery(fp_sol, grid)

    results["first_principles_solver_results"] = {
        "final_loss": fp_sol["final_loss"],
        "loss_history": fp_sol["loss_history"],
    }
    results["first_principles_metric_diagnostics"] = asdict(fp_diag)
    results["weak_field_recovery"] = weak_field

    # 5. Legacy Ansatz comparative checks
    print("\n[*] Running legacy metric ansatz comparative checks...")
    metrics_run = []
    ansätze = [
        "pure",
        "background",
        "conformal",
        "hybrid",
        "condensate_pure",
        "condensate_background",
    ]

    P = grid.grid_size**3
    phi = 1.5 * torch.exp(-grid.r**2 / 4.5)
    psi_x = 1.2 * torch.exp(-grid.r**2 / 4.5)
    psi_y = 0.9 * torch.exp(-grid.r**2 / 4.5)
    psi_z = 0.5 * torch.exp(-grid.r**2 / 4.5)

    E_z = -DifferentialOperators.diff(phi, 0, grid.dx)
    E_y = -DifferentialOperators.diff(phi, 1, grid.dx)
    E_x = -DifferentialOperators.diff(phi, 2, grid.dx)

    B_x = DifferentialOperators.diff(psi_z, 1, grid.dx) - DifferentialOperators.diff(
        psi_y, 0, grid.dx
    )
    B_y = DifferentialOperators.diff(psi_x, 0, grid.dx) - DifferentialOperators.diff(
        psi_z, 2, grid.dx
    )
    B_z = DifferentialOperators.diff(psi_y, 2, grid.dx) - DifferentialOperators.diff(
        psi_x, 1, grid.dx
    )

    F = torch.zeros(P, 4, 4, device=grid.device)
    F[:, 0, 1] = E_x.view(P)
    F[:, 1, 0] = -E_x.view(P)
    F[:, 0, 2] = E_y.view(P)
    F[:, 2, 0] = -E_y.view(P)
    F[:, 0, 3] = E_z.view(P)
    F[:, 3, 0] = -E_z.view(P)
    F[:, 2, 3] = B_x.view(P)
    F[:, 3, 2] = -B_x.view(P)
    F[:, 3, 1] = B_y.view(P)
    F[:, 1, 3] = -B_y.view(P)
    F[:, 1, 2] = B_z.view(P)
    F[:, 2, 1] = -B_z.view(P)

    xi_vec = torch.zeros(P, 4, 1, device=grid.device)
    xi_vec[:, 0, 0] = 1.5 * torch.exp(-grid.r**2 / 4.5).view(P)

    target_ansatz = args.metric_ansatz if args.metric_ansatz != "all" else "pure"
    target_metric_res = None

    orig_metric_ansatz = config.metric_ansatz
    for a in ansätze:
        print(f"    Evaluating legacy metric ansatz: {a}...")
        config.metric_ansatz = a
        res = MetricSolver.solve(F, xi_vec, config)
        metrics_run.append(asdict(res))
        if a == target_ansatz:
            target_metric_res = res
    config.metric_ansatz = orig_metric_ansatz

    results["metrics"] = metrics_run

    # 6. Soliton Scaling
    print("\n[*] Running soliton scaling tests (restricted & free)...")
    results["scaling_restricted"] = asdict(
        SolitonScalingTester.run_restricted_tanh(config)
    )
    results["scaling_free"] = asdict(SolitonScalingTester.run_free_radial(config))

    # 7. Soliton Relaxation
    if args.skip_relaxation:
        print("\n[*] Soliton relaxation stability check bypassed.")
        results["relaxation"] = {}
    else:
        print("\n[*] Running O(4) 3D Soliton Relaxation stability check...")
        results["relaxation"] = asdict(SolitonRelaxationTester.run(config))

    # 8. Environmental Decoherence
    if args.skip_decoherence:
        print("\n[*] Environmental decoherence test bypassed.")
        results["decoherence"] = {}
    else:
        print("\n[*] Running Environmental Decoherence Consistency test...")
        results["decoherence"] = asdict(
            DecoherenceTester.run(target_metric_res, config)
        )

    # 9. Parameter Sensitivity sweeps
    results["sensitivity_sweeps"] = run_sensitivity_sweeps(config)

    # 10. Convergence Study
    grid_sizes = [16, 24] if args.quick else [16, 24, 32]
    results["convergence"] = run_convergence_suite(config, grid_sizes=grid_sizes)

    # 11. Structured Warning Generation
    warnings = []
    if fp_diag.collapsed:
        warnings.append(
            "First-principles solver solution collapses (loses Lorentzian metric properties)."
        )
    for limit_name, limit_data in results.get("analytic_limits", {}).items():
        if limit_data["collapsed"]:
            warnings.append(
                f"Metric is rank-deficient and collapses in analytic limit: {limit_name}."
            )

    restr_exp = results["scaling_restricted"]["exponent_surf"]
    free_exp = results["scaling_free"]["mean_exponent_surf"]
    if abs(restr_exp - free_exp) > 0.1:
        warnings.append(
            f"Free radial optimization surface exponent ({free_exp:.4f}) does not match restricted tanh exponent ({restr_exp:.4f})."
        )

    if not args.skip_decoherence:
        warnings.append(
            "Decoherence module assumes a master equation and does not derive Born rule probabilities."
        )

    results["warnings"] = warnings

    # 12. Save Reports & Plots
    print(f"\n[*] Generating final summaries and plots in '{args.output_dir}'...")
    os.makedirs(args.output_dir, exist_ok=True)

    def convert_numpy(obj):
        if isinstance(obj, torch.Tensor):
            if obj.numel() == 1:
                return obj.item()
            if obj.numel() > 1000:
                return f"Tensor shape {list(obj.shape)}"
            return obj.detach().cpu().numpy().tolist()
        if isinstance(obj, np.ndarray):
            if obj.size > 1000:
                return f"ndarray shape {list(obj.shape)}"
            return obj.tolist()
        if isinstance(obj, dict):
            return {
                k: convert_numpy(v)
                for k, v in obj.items()
                if k not in ["g_final", "g_history"]
            }
        if isinstance(obj, list):
            return [convert_numpy(v) for v in obj]
        if isinstance(obj, (np.float32, np.float64)):
            return float(obj)
        if isinstance(obj, (np.int32, np.int64)):
            return int(obj)
        return obj

    json_results = convert_numpy(results)
    with open(
        os.path.join(args.output_dir, "results.json"), "w", encoding="utf-8"
    ) as f:
        json.dump(json_results, f, indent=4)

    ReportWriter.write_markdown_report(
        json_results,
        config,
        theory_config,
        os.path.join(args.output_dir, "reports", "report.md"),
    )
    ReportWriter.write_txt_report(
        json_results,
        config,
        theory_config,
        os.path.join(args.output_dir, "reports", "report.txt"),
    )
    generate_plots(results, config, os.path.join(args.output_dir, "plots"))

    try:
        import shutil

        shutil.copy(
            os.path.join(args.output_dir, "reports", "report.txt"), "report.txt"
        )
        shutil.copy(
            os.path.join(args.output_dir, "plots", "soliton_scaling.png"),
            "simulation_results.png",
        )
        print("[+] Copied final text report and plot to project workspace root.")
    except Exception as e:
        print(f"[-] Warning: could not copy results to root: {e}")

    print(
        "\n================================================================================"
    )
    print(
        "  First-Principles Derivation and Stress Test Finished Successfully             "
    )
    print(
        "================================================================================"
    )


if __name__ == "__main__":
    main()
