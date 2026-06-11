import os
import argparse
import datetime
import random
import json
import torch
import numpy as np
from theory import TheoryConfig, SimulationConfig
from discretization import Grid3D, DifferentialOperators
from symbolic_derivation import SymbolicDeriver
from analytic_limits import AnalyticLimitAnalyzer
from solvers import DerivedEquationSolver
from diagnostics import RankSignatureAnalyzer, VerificationRunner
from soliton import SolitonScalingTester, SolitonRelaxationTester
from decoherence import DecoherenceTester
from reporting import ReportWriter
from tests import run_self_checks


def set_seed(seed: int):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def main():
    parser = argparse.ArgumentParser(
        description="First-Principles Emergent Spacetime Decisive Verification CLI"
    )
    parser.add_argument(
        "--suite", type=str, default="full", choices=["full", "selfcheck"]
    )
    parser.add_argument("--grid-size", type=int, default=32)
    parser.add_argument("--L", type=float, default=4.0)
    parser.add_argument(
        "--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu"
    )
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--signature", type=str, default="+---", choices=["+---", "-+++"]
    )
    parser.add_argument(
        "--theory-mode",
        type=str,
        default="FIELD_ONLY_CONSTRAINED",
        choices=["FIELD_ONLY_CONSTRAINED", "BACKGROUND_EFFECTIVE", "VACUUM_SUPPORTED"],
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Run in fast diagnostic mode with smaller grid size",
    )
    parser.add_argument("--output-dir", type=str, default="outputs")

    args = parser.parse_args()
    set_seed(args.seed)

    grid_size_val = args.grid_size
    if args.quick:
        grid_size_val = 16

    config = SimulationConfig(
        grid_size=grid_size_val,
        L=args.L,
        device=args.device,
        seed=args.seed,
        signature=args.signature,
    )

    if args.quick:
        config.soliton_steps = 30
        config.relaxation_steps = 20
        config.decoherence_steps = 15
        config.solver_steps = 15

    # Suite: Self-Check Only
    if args.suite == "selfcheck":
        passed = run_self_checks()
        if not passed:
            exit(1)
        return

    print(
        "================================================================================"
    )
    print(
        "  First-Principles No-Go Analysis & Stress Test of Field-Only Metric Emergence "
    )
    print(
        "================================================================================"
    )
    print(
        f"Device: {config.device} | Seed: {config.seed} | Theory Mode: {args.theory_mode}"
    )

    # 1. Run Self Checks
    run_self_checks()

    # 2. Symbolic Lagrangian & EL derivations
    print("\n[*] Running symbolic Lagrangian and Euler-Lagrange derivations...")
    derivs = SymbolicDeriver.derive_all()

    # 3. Analytic limits and rank no-go analyzer
    print("\n[*] Evaluating analytic limit cases and metric ranks...")
    analytic_results = AnalyticLimitAnalyzer.run_all_limits()

    # 4. First-principles numerical solver
    print("\n[*] Solving derived Euler-Lagrange field equations numerically...")
    grid = Grid3D(config)
    theory_mode_str = args.theory_mode
    metric_mode_str = "CONSTRAINED_BY_LAGRANGE_MULTIPLIER"
    if theory_mode_str == "BACKGROUND_EFFECTIVE":
        metric_mode_str = "BACKGROUND_SUPPORTED_EFFECTIVE_MODEL"
    elif theory_mode_str == "VACUUM_SUPPORTED":
        metric_mode_str = "BACKGROUND_SUPPORTED_EFFECTIVE_MODEL"

    theory_config = TheoryConfig(
        theory_mode=theory_mode_str,
        metric_mode=metric_mode_str,
        signature=args.signature,
        include_background=(theory_mode_str != "FIELD_ONLY_CONSTRAINED"),
        include_einstein_hilbert=False,
        include_constraint=True,
        include_xi_potential=True,
        include_decoherence=True,
    )

    sol = DerivedEquationSolver.solve(
        theory_config, grid, steps=config.solver_steps, lr=config.solver_lr
    )
    verification = VerificationRunner.verify_solution(sol, theory_config, grid)

    # 5. Legacy Ansatz comparative checks
    print("\n[*] Running legacy metric ansatz comparative checks...")
    legacy_metrics_run = []

    # Prepare mock input fields for comparison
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

    # Solve legacy metrics using registry
    # Define eta diag
    if config.signature == "+---":
        eta_diag = torch.tensor([1.0, -1.0, -1.0, -1.0], device=grid.device)
    else:
        eta_diag = torch.tensor([-1.0, 1.0, 1.0, 1.0], device=grid.device)
    eta_batch = torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)

    from metric_construction import MetricConstructionRegistry

    for cand in ["A", "B", "C", "D", "E"]:
        print(f"    Evaluating metric candidate: {cand}...")
        try:
            g_cand = MetricConstructionRegistry.compute_candidate_metric(
                cand, F, xi_vec, torch.linalg.inv(eta_batch), config
            )
            m_res = RankSignatureAnalyzer.evaluate(
                g_cand,
                F,
                f"Candidate {cand}",
                MetricConstructionRegistry.get_relation_type(cand),
                MetricConstructionRegistry.get_formula_latex(cand),
                config,
            )
            # Add analytical rank result under limit checks
            m_res.analytic_rank_results = {
                "void_limit": float(analytic_results["void_limit"][cand]["rank"]),
                "condensate_only": float(
                    analytic_results["condensate_only"][cand]["rank"]
                ),
                "pure_electric": float(analytic_results["pure_electric"][cand]["rank"]),
                "pure_magnetic": float(analytic_results["pure_magnetic"][cand]["rank"]),
            }
            legacy_metrics_run.append(m_res.__dict__)
        except Exception as e:
            print(f"    [-] Error evaluating candidate {cand}: {e}")

    # 6. Soliton Scaling
    print("\n[*] Running soliton scaling tests (restricted & free)...")
    soliton_r = SolitonScalingTester.run_restricted_tanh(config)
    soliton_f = SolitonScalingTester.run_free_radial(config)

    # 7. Soliton Relaxation
    print("\n[*] Running O(4) 3D Soliton Relaxation stability check...")
    relaxation = SolitonRelaxationTester.run(config)

    # 8. Environmental Decoherence Sweep
    print("\n[*] Running Environmental Decoherence Consistency test...")
    decoherence = DecoherenceTester.run(
        sol["g"], config, collapsed=verification["metric_health"].status == "COLLAPSED"
    )

    # 9. Weak field recovery
    weak_field = VerificationRunner.check_weak_field_recovery()

    # Assemble all results
    results = {
        "timestamp": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "seed": args.seed,
        "loss_history": sol["loss_history"],
        "el_loss_history": sol["el_loss_history"],
        "constraint_loss_history": sol["constraint_loss_history"],
        "conservation_loss_history": sol["conservation_loss_history"],
        "verification": verification,
        "legacy_metrics": legacy_metrics_run,
        "soliton_restricted": soliton_r,
        "soliton_free": soliton_f,
        "relaxation": relaxation,
        "decoherence": decoherence,
        "weak_field": weak_field,
    }

    # Convert PyTorch tensors to lists/JSON-serializable
    def convert_numpy(obj):
        if isinstance(obj, torch.Tensor):
            if obj.numel() == 1:
                return obj.item()
            return obj.detach().cpu().numpy().tolist()
        if isinstance(obj, np.ndarray):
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
        if hasattr(obj, "__dict__"):
            return convert_numpy(obj.__dict__)
        return obj

    json_results = convert_numpy(results)

    with open(
        os.path.join(args.output_dir, "results.json"), "w", encoding="utf-8"
    ) as f:
        json.dump(json_results, f, indent=4)

    # Write reports and generate plots
    print(f"\n[*] Generating final summaries and plots in '{args.output_dir}'...")
    ReportWriter.write_reports(json_results, config, theory_config, args.output_dir)

    # Copy reports and plots to workspace root for convenience
    try:
        import shutil

        shutil.copy(
            os.path.join(args.output_dir, "reports", "final_report.txt"),
            "final_report.txt",
        )
        shutil.copy(
            os.path.join(args.output_dir, "plots", "soliton_scaling.png"),
            "final_soliton_scaling.png",
        )
        print("[+] Copied final_report.txt and plots to project workspace root.")
    except Exception as e:
        print(f"[-] Warning: could not copy results to root: {e}")

    print(
        "\n================================================================================"
    )
    print(
        "  First-Principles Derivation and Verification Completed Successfully           "
    )
    print(
        "================================================================================"
    )


if __name__ == "__main__":
    main()
