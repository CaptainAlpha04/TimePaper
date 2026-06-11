import torch
import numpy as np
from theory import TheoryConfig, SimulationConfig
from discretization import Grid3D
from metric_construction import MetricConstructionResult, MetricConstructionRegistry


class RankSignatureAnalyzer:
    @staticmethod
    def evaluate(
        g: torch.Tensor,
        F: torch.Tensor,
        name: str,
        relation_type: str,
        formula_latex: str,
        config: SimulationConfig,
        collapsed: bool = False,
    ) -> MetricConstructionResult:
        P = g.shape[0]
        device = g.device

        # 1. Determinants on CPU for safety
        g_cpu = g.detach().cpu()
        det_g = torch.linalg.det(g_cpu).to(device)
        min_abs_det = torch.min(torch.abs(det_g)).item()

        # 2. Eigenvalues
        eigvals = torch.linalg.eigvalsh(g_cpu).to(device)
        eig_np = eigvals.detach().cpu().numpy()
        det_np = det_g.detach().cpu().numpy()

        # 3. Signature Counts
        sig_counts = {"+---": 0, "-+++": 0, "Euclidean": 0, "Degenerate": 0, "Mixed": 0}
        target = config.signature

        for i in range(P):
            evs = eig_np[i]
            d = det_np[i]

            if abs(d) < config.numerical_inverse_eps:
                sig_counts["Degenerate"] += 1
            elif evs[0] < 0 and evs[1] < 0 and evs[2] < 0 and evs[3] > 0:
                sig_counts["+---"] += 1
            elif evs[0] < 0 and evs[1] > 0 and evs[2] > 0 and evs[3] > 0:
                sig_counts["-+++"] += 1
            elif (evs > 0).all() or (evs < 0).all():
                sig_counts["Euclidean"] += 1
            else:
                sig_counts["Mixed"] += 1

        lorentzian_fraction = sig_counts[target] / P

        # 4. Condition Numbers
        ev_abs = torch.abs(eigvals)
        max_ev = torch.max(ev_abs, dim=-1).values
        min_ev = torch.min(ev_abs, dim=-1).values
        conds = max_ev / (min_ev + 1e-12)
        max_cond = torch.max(conds).item()
        mean_cond = torch.mean(conds).item()

        # 5. Void vs Non-Void splits
        F_norm = torch.sqrt(torch.sum(F**2, dim=(1, 2)))
        void_mask = F_norm < config.void_threshold
        nonvoid_mask = ~void_mask

        num_void = int(torch.sum(void_mask).item())
        num_nonvoid = int(torch.sum(nonvoid_mask).item())

        void_lorentzian_frac = 0.0
        non_void_lorentzian_frac = 0.0
        void_min_abs_det = 0.0
        non_void_min_abs_det = 0.0
        void_mean_cond = 0.0
        non_void_mean_cond = 0.0

        void_target_counts = 0
        nonvoid_target_counts = 0

        for i in range(P):
            evs = eig_np[i]
            d = det_np[i]
            is_void = void_mask[i].item()

            is_target = False
            if abs(d) >= config.numerical_inverse_eps:
                if (
                    target == "+---"
                    and evs[0] < 0
                    and evs[1] < 0
                    and evs[2] < 0
                    and evs[3] > 0
                ):
                    is_target = True
                elif (
                    target == "-+++"
                    and evs[0] < 0
                    and evs[1] > 0
                    and evs[2] > 0
                    and evs[3] > 0
                ):
                    is_target = True

            if is_void:
                if is_target:
                    void_target_counts += 1
            else:
                if is_target:
                    nonvoid_target_counts += 1

        if num_void > 0:
            void_lorentzian_frac = void_target_counts / num_void
            void_min_abs_det = torch.min(torch.abs(det_g[void_mask])).item()
            void_mean_cond = torch.mean(conds[void_mask]).item()

        if num_nonvoid > 0:
            non_void_lorentzian_frac = nonvoid_target_counts / num_nonvoid
            non_void_min_abs_det = torch.min(torch.abs(det_g[nonvoid_mask])).item()
            non_void_mean_cond = torch.mean(conds[nonvoid_mask]).item()

        notes = []
        status = "HEALTHY"
        if (
            collapsed
            or min_abs_det < config.numerical_inverse_eps
            or lorentzian_fraction < 1.0
        ):
            status = "COLLAPSED"
            notes.append("Rank deficiency or signature decay observed.")

        numerical_health = {
            "lorentzian_fraction": lorentzian_fraction,
            "min_abs_det": min_abs_det,
            "max_condition_number": max_cond,
            "mean_condition_number": mean_cond,
            "num_void": num_void,
            "num_nonvoid": num_nonvoid,
            "void_lorentzian_fraction": void_lorentzian_frac,
            "nonvoid_lorentzian_fraction": non_void_lorentzian_frac,
            "void_min_abs_det": void_min_abs_det,
            "nonvoid_min_abs_det": non_void_min_abs_det,
            "void_mean_cond": void_mean_cond,
            "nonvoid_mean_cond": non_void_mean_cond,
            "signature_counts": sig_counts,
        }

        return MetricConstructionResult(
            name=name,
            status=status,
            relation_type=relation_type,
            formula_latex=formula_latex,
            analytic_rank_results={},
            numerical_health=numerical_health,
            notes=notes,
        )


class VerificationRunner:
    @staticmethod
    def verify_solution(sol_dict: dict, config: TheoryConfig, grid: Grid3D) -> dict:
        from solvers import DerivedEquationSolver

        # Recompute residuals to get exact components
        E_xi, C_munu, T_cons, F, T = DerivedEquationSolver.compute_residuals(
            sol_dict["xi"], sol_dict["g"], config, grid
        )

        rms_cons = torch.sqrt(torch.mean(T_cons**2)).item()
        max_cons = torch.max(torch.abs(T_cons)).item()

        # Check metric health
        sim_config = SimulationConfig(
            grid_size=grid.grid_size, signature=config.signature
        )
        metric_res = RankSignatureAnalyzer.evaluate(
            sol_dict["g"],
            F,
            "Emergent Metric Solver",
            config.metric_mode,
            MetricConstructionRegistry.get_formula_latex("C"),
            sim_config,
        )

        return {
            "el_residual_rms": torch.sqrt(torch.mean(E_xi**2)).item(),
            "constraint_residual_rms": torch.sqrt(torch.mean(C_munu**2)).item(),
            "stress_energy_cons_rms": rms_cons,
            "stress_energy_cons_max": max_cons,
            "metric_health": metric_res,
        }

    @staticmethod
    def check_weak_field_recovery() -> dict:
        # Newtonian recovery is currently not tested, return NOT_TESTED honestly
        return {
            "status": "NOT_TESTED",
            "evidence": "None",
            "notes": (
                "GR/Newtonian recovery is currently NOT_TESTED. "
                "Small perturbations around a stable background metric must couple to GR "
                "via Poisson solver to recover weak-field gravity."
            ),
        }
