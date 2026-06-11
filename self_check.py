import os
from typing import Dict, Any
import numpy as np
import torch
from engine import (
    SimulationConfig,
    Grid3D,
    DifferentialOperators,
    MetricDiagnostics,
    MetricAnsatzFactory,
    DecoherenceTester,
    MetricTestResult,
)


def run_self_checks(config: SimulationConfig) -> Dict[str, Any]:
    print("[*] Running Emergent Spacetime Simulation Self-Check Suite...")
    device = torch.device(config.device)
    grid = Grid3D(config)
    dx = grid.dx

    results = {}

    # ---------------------------------------------------------
    # 1. Finite-Difference Validation
    # ---------------------------------------------------------
    print("    [1/4] Validating non-periodic finite-difference derivatives...")
    # Analytical test function: f(x,y,z) = sin(k*x) * cos(k*y) * exp(-z^2)
    k = 2.0 * np.pi / (2.0 * config.L)
    f_val = torch.sin(k * grid.x) * torch.cos(k * grid.y) * torch.exp(-grid.z**2)

    # Analytical derivatives
    df_dx_analytical = (
        k * torch.cos(k * grid.x) * torch.cos(k * grid.y) * torch.exp(-grid.z**2)
    )
    df_dy_analytical = (
        -k * torch.sin(k * grid.x) * torch.sin(k * grid.y) * torch.exp(-grid.z**2)
    )
    df_dz_analytical = (
        -2.0
        * grid.z
        * torch.sin(k * grid.x)
        * torch.cos(k * grid.y)
        * torch.exp(-grid.z**2)
    )

    # Numerical derivatives
    df_dx_numerical = DifferentialOperators.diff(f_val, 2, dx)  # x is axis 2
    df_dy_numerical = DifferentialOperators.diff(f_val, 1, dx)  # y is axis 1
    df_dz_numerical = DifferentialOperators.diff(f_val, 0, dx)  # z is axis 0

    # Error metrics
    def compute_errors(num, ana):
        err = torch.abs(num - ana)
        max_err = torch.max(err).item()
        rms_err = torch.sqrt(torch.mean(err**2)).item()

        # Split into interior and boundary
        interior_mask = torch.ones_like(num, dtype=torch.bool)
        interior_mask[0, :, :] = False
        interior_mask[-1, :, :] = False
        interior_mask[:, 0, :] = False
        interior_mask[:, -1, :] = False
        interior_mask[:, :, 0] = False
        interior_mask[:, :, -1] = False

        err_int = err[interior_mask]
        err_bnd = err[~interior_mask]

        rms_int = torch.sqrt(torch.mean(err_int**2)).item()
        rms_bnd = torch.sqrt(torch.mean(err_bnd**2)).item()

        return {
            "max_err": max_err,
            "rms_err": rms_err,
            "rms_int": rms_int,
            "rms_bnd": rms_bnd,
        }

    err_x = compute_errors(df_dx_numerical, df_dx_analytical)
    err_y = compute_errors(df_dy_numerical, df_dy_analytical)
    err_z = compute_errors(df_dz_numerical, df_dz_analytical)

    results["finite_difference"] = {
        "x": err_x,
        "y": err_y,
        "z": err_z,
        "passed": err_x["rms_err"] < 0.05
        and err_y["rms_err"] < 0.05
        and err_z["rms_err"] < 0.05,
    }

    print(
        f"        X-deriv RMS: {err_x['rms_err']:.4f} (interior: {err_x['rms_int']:.4f}, boundary: {err_x['rms_bnd']:.4f})"
    )
    print(
        f"        Y-deriv RMS: {err_y['rms_err']:.4f} (interior: {err_y['rms_int']:.4f}, boundary: {err_y['rms_bnd']:.4f})"
    )
    print(
        f"        Z-deriv RMS: {err_z['rms_err']:.4f} (interior: {err_z['rms_int']:.4f}, boundary: {err_z['rms_bnd']:.4f})"
    )

    # ---------------------------------------------------------
    # 2. Metric Diagnostics on Exact Minkowski Metric
    # ---------------------------------------------------------
    print("    [2/4] Validating metric diagnostics on exact Minkowski metric...")
    P = config.grid_size**3
    F_dummy = torch.zeros(P, 4, 4, device=device)

    # Save original signature
    orig_sig = config.signature

    # Check "+---"
    config.signature = "+---"
    eta_diag_1 = MetricAnsatzFactory.get_eta(config)
    eta_batch_1 = torch.diag(eta_diag_1).unsqueeze(0).repeat(P, 1, 1)
    diag_mink_1 = MetricDiagnostics.evaluate(
        eta_batch_1, F_dummy, "minkowski_check", None, [], config
    )

    # Check "-+++"
    config.signature = "-+++"
    eta_diag_2 = MetricAnsatzFactory.get_eta(config)
    eta_batch_2 = torch.diag(eta_diag_2).unsqueeze(0).repeat(P, 1, 1)
    diag_mink_2 = MetricDiagnostics.evaluate(
        eta_batch_2, F_dummy, "minkowski_check", None, [], config
    )

    # Restore original signature
    config.signature = orig_sig

    passed_mink = (
        abs(diag_mink_1.min_abs_det - 1.0) < 1e-4
        and diag_mink_1.lorentzian_fraction == 1.0
        and abs(diag_mink_1.max_condition_number - 1.0) < 1e-4
        and abs(diag_mink_2.min_abs_det - 1.0) < 1e-4
        and diag_mink_2.lorentzian_fraction == 1.0
        and abs(diag_mink_2.max_condition_number - 1.0) < 1e-4
    )

    results["minkowski_check"] = {
        "lorentzian_fraction": diag_mink_1.lorentzian_fraction,
        "min_abs_det": diag_mink_1.min_abs_det,
        "max_condition_number": diag_mink_1.max_condition_number,
        "passed": passed_mink,
    }
    print(
        f"        Signature '+---' Lorentzian fraction: {diag_mink_1.lorentzian_fraction:.1%}, Min det: {diag_mink_1.min_abs_det:.4f}"
    )
    print(
        f"        Signature '-+++' Lorentzian fraction: {diag_mink_2.lorentzian_fraction:.1%}, Min det: {diag_mink_2.min_abs_det:.4f}"
    )

    # ---------------------------------------------------------
    # 3. Density-Matrix Trace and Positivity
    # ---------------------------------------------------------
    print(
        "    [3/4] Validating density-matrix propagation positivity and trace preservation..."
    )
    # Test unequal initial amplitude weights c1=sqrt(0.7), c2=sqrt(0.3)
    c1, c2 = np.sqrt(0.7), np.sqrt(0.3)

    # Re-evaluate flat batch for flat_dummy
    config.signature = orig_sig
    eta_diag = MetricAnsatzFactory.get_eta(config)
    eta_batch = torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)

    # Dummy Metric status representing flat space
    diag_status = MetricTestResult(
        ansatz_name="flat_dummy",
        classification="BACKGROUND_SUPPORTED",
        collapsed=False,
        collapse_iter=None,
        lorentzian_fraction=1.0,
        min_abs_det=1.0,
        max_condition_number=1.0,
        mean_condition_number=1.0,
        signature_counts={config.signature: P},
        notes=[],
        g_final=eta_batch,
    )

    # Run a decoherence simulation over configured sweeps
    dec_res = DecoherenceTester.run(diag_status, config)

    results["decoherence_check"] = {
        "trace_preserved": dec_res.trace_preserved,
        "positivity_preserved": dec_res.positivity_preserved,
        "passed": dec_res.trace_preserved and dec_res.positivity_preserved,
    }
    print(f"        Trace preserved (Tr=1): {dec_res.trace_preserved}")
    print(
        f"        Positivity preserved (eigenvalues >= 0): {dec_res.positivity_preserved}"
    )

    # ---------------------------------------------------------
    # 4. Winding Number Routine Check
    # ---------------------------------------------------------
    print(
        "    [4/4] Validating winding-number calculation on perfect hedgehog configuration..."
    )
    # Define perfect hedgehog: \vec{\xi} = v_vev * tanh(r) * (x,y,z)/r
    f_hedgehog = config.v_vev * torch.tanh(grid.r)
    xi1_h = f_hedgehog * grid.x / (grid.r + 1e-8)
    xi2_h = f_hedgehog * grid.y / (grid.r + 1e-8)
    xi3_h = f_hedgehog * grid.z / (grid.r + 1e-8)

    # Calculate winding on a sphere of radius 2.0
    def compute_winding_hedgehog(x1, x2, x3):
        theta_s = torch.linspace(1e-5, np.pi - 1e-5, 50, device=device)
        varphi_s = torch.linspace(-np.pi, np.pi, 100, device=device)
        th, ph = torch.meshgrid(theta_s, varphi_s, indexing="ij")

        xs = 2.0 * torch.sin(th) * torch.cos(ph)
        ys = 2.0 * torch.sin(th) * torch.sin(ph)
        zs = 2.0 * torch.cos(th)

        grid_coords = torch.stack([xs, ys, zs], dim=-1)
        grid_coords_scaled = grid_coords / config.L

        inp = torch.stack([x1, x2, x3], dim=0).unsqueeze(0)
        grid_inp = grid_coords_scaled.unsqueeze(0).unsqueeze(0)

        sampled = torch.nn.functional.grid_sample(
            inp, grid_inp, mode="bilinear", padding_mode="border", align_corners=True
        )
        sampled_vec = sampled[0, :, 0]

        norm = torch.sqrt(torch.sum(sampled_vec**2, dim=0, keepdim=True) + 1e-8)
        u = sampled_vec / norm

        dth = theta_s[1] - theta_s[0]
        dph = varphi_s[1] - varphi_s[0]

        du_dth = torch.zeros_like(u)
        du_dth[:, 1:-1, :] = (u[:, 2:, :] - u[:, :-2, :]) / (2.0 * dth)
        du_dth[:, 0, :] = (u[:, 1, :] - u[:, 0, :]) / dth
        du_dth[:, -1, :] = (u[:, -1, :] - u[:, -2, :]) / dth

        du_dph = (
            torch.roll(u, shifts=-1, dims=2) - torch.roll(u, shifts=1, dims=2)
        ) / (2.0 * dph)

        u_cross_x = du_dth[1] * du_dph[2] - du_dth[2] * du_dph[1]
        u_cross_y = du_dth[2] * du_dph[0] - du_dth[0] * du_dph[2]
        u_cross_z = du_dth[0] * du_dph[1] - du_dth[1] * du_dph[0]

        integrand = u[0] * u_cross_x + u[1] * u_cross_y + u[2] * u_cross_z
        Q = torch.sum(integrand) * dth * dph / (4.0 * np.pi)
        return Q.item()

    Q_calc = compute_winding_hedgehog(xi1_h, xi2_h, xi3_h)
    results["winding_check"] = {
        "calculated_winding": Q_calc,
        "passed": abs(Q_calc - 1.0) < 0.05,
    }
    print(f"        Calculated winding number: {Q_calc:.4f} (expected: 1.0)")

    # ---------------------------------------------------------
    # 5. First-Principles Symbolic & Solver Validation
    # ---------------------------------------------------------
    print("    [5/5] Validating symbolic action and first-principles solver...")
    try:
        from engine import (
            ActionBuilder,
            EulerLagrangeDeriver,
            ConstraintSystem,
            FirstPrinciplesSolver,
            TheoryConfig,
            SimulationConfig,
        )

        lagrangian_dict = ActionBuilder.build_lagrangian()
        xi_eqs = EulerLagrangeDeriver.derive_xi_equations(lagrangian_dict)
        passed_symbolic = len(xi_eqs) == 4 and "L_total" in lagrangian_dict
    except Exception as e:
        print(f"        Symbolic validation error: {e}")
        passed_symbolic = False

    try:
        limits = ConstraintSystem.run_analytic_limits()
        passed_limits = limits["void_limit"]["collapsed"] and not (
            limits["void_limit"]["rank"] == 4
        )
    except Exception as e:
        print(f"        Analytic limits validation error: {e}")
        passed_limits = False

    try:
        tiny_config = TheoryConfig(
            signature=config.signature, theory_mode="CONSTRAINED_EMERGENT_METRIC"
        )
        sim_config_tiny = SimulationConfig(
            grid_size=8, L=1.0, signature=config.signature, device=config.device
        )
        grid_tiny = Grid3D(sim_config_tiny)
        sol = FirstPrinciplesSolver.solve(tiny_config, grid_tiny, steps=5, lr=0.01)
        passed_solver = sol["final_loss"] is not None and not np.isnan(
            sol["final_loss"]
        )
    except Exception as e:
        print(f"        First-principles solver validation error: {e}")
        passed_solver = False

    results["first_principles_check"] = {
        "passed_symbolic": passed_symbolic,
        "passed_limits": passed_limits,
        "passed_solver": passed_solver,
        "passed": passed_symbolic and passed_limits and passed_solver,
    }
    print(f"        Symbolic build status: {'PASSED' if passed_symbolic else 'FAILED'}")
    print(
        f"        Analytic limit checks status: {'PASSED' if passed_limits else 'FAILED'}"
    )
    print(f"        FP solver sanity status: {'PASSED' if passed_solver else 'FAILED'}")

    all_passed = (
        results["finite_difference"]["passed"]
        and results["minkowski_check"]["passed"]
        and results["decoherence_check"]["passed"]
        and results["winding_check"]["passed"]
        and results["first_principles_check"]["passed"]
    )

    print(
        f"[*] Self-Check complete. Overall status: {'PASSED' if all_passed else 'FAILED'}"
    )
    results["all_passed"] = all_passed
    return results
