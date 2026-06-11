import os
import numpy as np
import torch
from theory import SimulationConfig, TheoryConfig
from discretization import Grid3D, DifferentialOperators
from diagnostics import RankSignatureAnalyzer
from metric_construction import MetricConstructionRegistry
from solvers import DerivedEquationSolver
from decoherence import DecoherenceTester
from symbolic_derivation import SymbolicDeriver
from analytic_limits import AnalyticLimitAnalyzer


def run_self_checks() -> bool:
    print("[*] Running Emergent Spacetime Simulation Self-Check Suite...")
    config = SimulationConfig(grid_size=16)
    device = torch.device(config.device)
    grid = Grid3D(config)
    dx = grid.dx

    # 1. Finite-Difference Validation
    print("    [1/5] Validating non-periodic finite-difference derivatives...")
    k = 2.0 * np.pi / (2.0 * config.L)
    f_val = torch.sin(k * grid.x) * torch.cos(k * grid.y) * torch.exp(-grid.z**2)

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

    df_dx_numerical = DifferentialOperators.diff(f_val, 2, dx)
    df_dy_numerical = DifferentialOperators.diff(f_val, 1, dx)
    df_dz_numerical = DifferentialOperators.diff(f_val, 0, dx)

    err_x = torch.sqrt(torch.mean((df_dx_numerical - df_dx_analytical) ** 2)).item()
    err_y = torch.sqrt(torch.mean((df_dy_numerical - df_dy_analytical) ** 2)).item()
    err_z = torch.sqrt(torch.mean((df_dz_numerical - df_dz_analytical) ** 2)).item()

    passed_fd = err_x < 0.05 and err_y < 0.05 and err_z < 0.05
    print(
        f"        X-deriv RMS error: {err_x:.4f}, Y-deriv RMS: {err_y:.4f}, Z-deriv RMS: {err_z:.4f}"
    )
    print(f"        Finite-difference status: {'PASSED' if passed_fd else 'FAILED'}")

    # 2. Minkowski Check
    print("    [2/5] Validating metric diagnostics on exact Minkowski metric...")
    P = config.grid_size**3
    F_dummy = torch.zeros(P, 4, 4, device=device)

    eta_diag = torch.tensor([1.0, -1.0, -1.0, -1.0], device=device)
    eta_batch = torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)

    res = RankSignatureAnalyzer.evaluate(
        eta_batch, F_dummy, "Minkowski Check", "BACKGROUND_SUPPORTED", "", config
    )
    passed_mink = (
        res.numerical_health["lorentzian_fraction"] == 1.0
        and abs(res.numerical_health["min_abs_det"] - 1.0) < 1e-4
    )
    print(
        f"        Minkowski status: {'PASSED' if passed_mink else 'FAILED'} (Lorentzian fraction: {res.numerical_health['lorentzian_fraction']})"
    )

    # 3. Density-Matrix Propagation
    print(
        "    [3/5] Validating density-matrix propagation positivity and trace preservation..."
    )
    dec_res = DecoherenceTester.run(eta_batch.reshape(P * 16), config, False)
    passed_dec = dec_res["trace_preserved"] and dec_res["positivity_preserved"]
    print(
        f"        Decoherence status: {'PASSED' if passed_dec else 'FAILED'} (Trace preserved: {dec_res['trace_preserved']}, Positivity: {dec_res['positivity_preserved']})"
    )

    # 4. Winding Number Routine
    print(
        "    [4/5] Validating winding-number calculation on perfect hedgehog configuration..."
    )
    f_hedgehog = config.v_vev * torch.tanh(grid.r)
    xi1_h = f_hedgehog * grid.x / (grid.r + 1e-8)
    xi2_h = f_hedgehog * grid.y / (grid.r + 1e-8)
    xi3_h = f_hedgehog * grid.z / (grid.r + 1e-8)

    # Sample on a 2-sphere
    theta_s = torch.linspace(1e-5, np.pi - 1e-5, 50, device=device)
    varphi_s = torch.linspace(-np.pi, np.pi, 100, device=device)
    th, ph = torch.meshgrid(theta_s, varphi_s, indexing="ij")

    xs = 2.0 * torch.sin(th) * torch.cos(ph)
    ys = 2.0 * torch.sin(th) * torch.sin(ph)
    zs = 2.0 * torch.cos(th)

    grid_coords = torch.stack([xs, ys, zs], dim=-1)
    grid_coords_scaled = grid_coords / config.L

    inp = torch.stack([xi1_h, xi2_h, xi3_h], dim=0).unsqueeze(0)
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

    du_dph = (torch.roll(u, shifts=-1, dims=2) - torch.roll(u, shifts=1, dims=2)) / (
        2.0 * dph
    )

    u_cross_x = du_dth[1] * du_dph[2] - du_dth[2] * du_dph[1]
    u_cross_y = du_dth[2] * du_dph[0] - du_dth[0] * du_dph[2]
    u_cross_z = du_dth[0] * du_dph[1] - du_dth[1] * du_dph[0]

    integrand = u[0] * u_cross_x + u[1] * u_cross_y + u[2] * u_cross_z
    Q = torch.sum(integrand) * dth * dph / (4.0 * np.pi)
    Q_calc = Q.item()
    passed_winding = abs(Q_calc - 1.0) < 0.05
    print(
        f"        Winding status: {'PASSED' if passed_winding else 'FAILED'} (Calculated: {Q_calc:.4f}, expected: 1.0)"
    )

    # 5. Symbolic Action & Solver convergence
    print("    [5/5] Validating symbolic action and first-principles solver...")
    try:
        derivs = SymbolicDeriver.derive_all()
        passed_symbolic = len(derivs["xi_el_eqs"]) == 4 and derivs["T_munu"] is not None
    except Exception as e:
        print(f"        Symbolic validation error: {e}")
        passed_symbolic = False

    try:
        limits = AnalyticLimitAnalyzer.run_all_limits()
        passed_limits = limits["void_limit"]["C"]["collapsed"]
    except Exception as e:
        print(f"        Analytic limits validation error: {e}")
        passed_limits = False

    try:
        theory_config = TheoryConfig(
            theory_mode="FIELD_ONLY_CONSTRAINED",
            metric_mode="CONSTRAINED_BY_LAGRANGE_MULTIPLIER",
            signature=config.signature,
            include_background=False,
            include_einstein_hilbert=False,
            include_constraint=True,
            include_xi_potential=True,
            include_decoherence=False,
        )
        tiny_sim_config = SimulationConfig(grid_size=8, device=config.device)
        tiny_grid = Grid3D(tiny_sim_config)
        sol = DerivedEquationSolver.solve(theory_config, tiny_grid, steps=5, lr=0.01)
        passed_solver = sol["final_loss"] is not None and not np.isnan(
            sol["final_loss"]
        )
    except Exception as e:
        print(f"        First-principles solver validation error: {e}")
        passed_solver = False

    passed_fp = passed_symbolic and passed_limits and passed_solver
    print(
        f"        First-principles build & solve status: {'PASSED' if passed_fp else 'FAILED'}"
    )

    all_passed = (
        passed_fd and passed_mink and passed_dec and passed_winding and passed_fp
    )
    print(
        f"[*] Self-Check complete. Overall status: {'PASSED' if all_passed else 'FAILED'}"
    )
    return all_passed


if __name__ == "__main__":
    run_self_checks()
