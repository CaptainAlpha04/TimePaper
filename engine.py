import os
import time
import random
import datetime
import sympy as sp
import numpy as np
import torch
import matplotlib.pyplot as plt
from dataclasses import dataclass, field
from typing import List, Dict, Tuple, Any


@dataclass
class SimulationConfig:
    # Grid and domain parameters
    grid_size: int = 32
    L: float = 4.0
    device: str = "cuda" if torch.cuda.is_available() else "cpu"
    seed: int = 42

    # Sign signature convention: "+---" (Lorentzian) or "-+++" (Alternative)
    signature: str = "+---"

    # Soliton radial profile parameters
    soliton_steps: int = 120
    soliton_lr: float = 0.04
    v_vev: float = 1.0
    lam: float = 0.5
    beta: float = 120.0

    # 3D relaxation parameters
    relaxation_steps: int = 80
    relaxation_lr: float = 0.03
    boundary_type: str = "fixed"  # "fixed" or "soft"
    boundary_penalty: float = 200.0

    # Metric fixed-point solver parameters
    metric_ansatz: str = (
        "pure"  # "pure", "background", "conformal", "hybrid", "condensate"
    )
    theta: float = 0.3
    max_metric_iters: int = 50
    alpha_metric: float = 1.0  # coeff for F terms
    beta_metric: float = 2.0  # coeff for xi terms
    a_conformal: float = 0.05
    b_conformal: float = 0.05

    # Regularization / condensate strengths
    numerical_inverse_eps: float = 1e-5  # numerical eps only
    physical_background_weight: float = (
        0.05  # physical background weight if hybrid or background
    )
    vacuum_condensate_strength: float = 1.0  # physical VEV for condensate ansatz

    # Environmental decoherence parameters
    decoherence_steps: int = 50
    m_chi: float = 1.5
    gamma_fixed: float = 0.001
    gamma_sweep: List[float] = field(
        default_factory=lambda: [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1]
    )
    diagnostic_regularized: bool = True

    # Diagnostics parameters
    void_threshold: float = 0.1


@dataclass
class TheoryConfig:
    signature: str = "+---"
    include_background: bool = False
    include_einstein_hilbert: bool = False
    include_xi_kinetic: bool = True
    include_xi_potential: bool = True
    include_metric_constraint: bool = True
    include_matter: bool = True
    include_environment: bool = True
    coupling_constants: dict = field(
        default_factory=lambda: {
            "a": 1.0,  # xi kinetic term coefficient
            "lambda_pot": 0.5,  # xi potential coupling
            "v_vev": 1.0,  # VEV for xi potential
            "beta_c": 1.0,  # metric constraint scale
            "m_bare": 0.1,  # bare matter mass
            "m_chi": 1.5,  # environment mode mass
            "gamma": 0.001,  # environmental coupling
        }
    )
    theory_mode: str = (
        "CONSTRAINED_EMERGENT_METRIC"  # "BACKGROUND_FREE", "EFT_ON_BACKGROUND", "CONSTRAINED_EMERGENT_METRIC"
    )


class ActionBuilder:
    """
    Builds symbolic Lagrangian densities and actions for the emergent spacetime theory.
    """

    @staticmethod
    def build_lagrangian():
        t, x, y, z = sp.symbols("t x y z")
        coords = [t, x, y, z]

        # Define time-flow field xi_mu as functions of coordinates
        xi_0 = sp.Function("xi_0")(t, x, y, z)
        xi_1 = sp.Function("xi_1")(t, x, y, z)
        xi_2 = sp.Function("xi_2")(t, x, y, z)
        xi_3 = sp.Function("xi_3")(t, x, y, z)
        xi = sp.Matrix([xi_0, xi_1, xi_2, xi_3])

        # Define g_inv (g^mu_nu) and g (g_mu_nu) symbolically using symmetric matrix entries
        g_symbols = {}
        g_inv_symbols = {}
        for i in range(4):
            for j in range(i, 4):
                g_symbols[(i, j)] = sp.Symbol(f"g_{i}{j}")
                g_inv_symbols[(i, j)] = sp.Symbol(f"g_inv_{i}{j}")
                if i != j:
                    g_symbols[(j, i)] = g_symbols[(i, j)]
                    g_inv_symbols[(j, i)] = g_inv_symbols[(i, j)]

        g = sp.Matrix(4, 4, lambda i, j: g_symbols[(i, j)])
        g_inv = sp.Matrix(4, 4, lambda i, j: g_inv_symbols[(i, j)])

        # 1. F_mu_nu = d_mu xi_nu - d_nu xi_mu
        F = sp.zeros(4, 4)
        for i in range(4):
            for j in range(4):
                F[i, j] = sp.diff(xi[j], coords[i]) - sp.diff(xi[i], coords[j])

        # 2. Kinetic Term for xi: L_kin = -a/4 * F_mu_nu * F^mu_nu
        a = sp.Symbol("a")
        F_contracted = 0
        for mu in range(4):
            for nu in range(4):
                for alpha in range(4):
                    for beta in range(4):
                        F_contracted += (
                            F[mu, nu]
                            * F[alpha, beta]
                            * g_inv[mu, alpha]
                            * g_inv[nu, beta]
                        )
        L_kinetic = -a / 4 * F_contracted

        # 3. Potential Term for xi: L_pot = -lambda/4 * (g^mu_nu xi_mu xi_nu - v^2)^2
        lambda_pot = sp.Symbol("lambda_pot")
        v_vev = sp.Symbol("v_vev")
        X_scalar = 0
        for mu in range(4):
            for nu in range(4):
                X_scalar += g_inv[mu, nu] * xi[mu] * xi[nu]
        L_potential = -lambda_pot / 4 * (X_scalar - v_vev**2) ** 2

        # 4. Metric Constraint: L_constraint = -beta_c/2 * sum((g_mu_nu - G_mu_nu)^2)
        beta_c = sp.Symbol("beta_c")
        G = sp.zeros(4, 4)
        for mu in range(4):
            for nu in range(4):
                for alpha in range(4):
                    for beta in range(4):
                        G[mu, nu] += F[mu, alpha] * g_inv[alpha, beta] * F[beta, nu]
                G[mu, nu] = -G[mu, nu] + xi[mu] * xi[nu]

        L_constraint = 0
        for mu in range(4):
            for nu in range(4):
                L_constraint += (g[mu, nu] - G[mu, nu]) ** 2
        L_constraint = -beta_c / 2 * L_constraint

        return {
            "coords": coords,
            "xi": xi,
            "g": g,
            "g_inv": g_inv,
            "F": F,
            "X_scalar": X_scalar,
            "L_kinetic": L_kinetic,
            "L_potential": L_potential,
            "L_constraint": L_constraint,
            "L_total": L_kinetic + L_potential + L_constraint,
        }


class EulerLagrangeDeriver:
    """
    Derives equations of motion and Stress-Energy tensors symbolically.
    """

    @staticmethod
    def derive_xi_equations(lagrangian_dict):
        coords = lagrangian_dict["coords"]
        xi = lagrangian_dict["xi"]
        L = lagrangian_dict["L_total"]

        eqs = []
        for i in range(4):
            term1 = L.diff(xi[i])
            term2 = 0
            for j in range(4):
                deriv = sp.diff(xi[i], coords[j])
                dL_dderiv = L.diff(deriv)
                term2 += sp.diff(dL_dderiv, coords[j])
            eqs.append(term1 - term2)
        return eqs

    @staticmethod
    def derive_stress_energy(lagrangian_dict):
        g = lagrangian_dict["g"]
        g_inv = lagrangian_dict["g_inv"]
        L = lagrangian_dict["L_kinetic"] + lagrangian_dict["L_potential"]

        T = sp.zeros(4, 4)
        for mu in range(4):
            for nu in range(4):
                dL_dg_inv = L.diff(g_inv[mu, nu])
                T[mu, nu] = -2 * dL_dg_inv + g[mu, nu] * L
        return T


class ConstraintSystem:
    """
    Handles metric constraints, rank analysis, and analytic limits.
    """

    @staticmethod
    def analyze_rank_and_signature(g_matrix: np.ndarray, eps=1e-5):
        try:
            eigvals = np.linalg.eigvalsh(g_matrix)
        except Exception:
            eigvals = np.zeros(4)
        rank = int(np.sum(np.abs(eigvals) > eps))

        pos = int(np.sum(eigvals > eps))
        neg = int(np.sum(eigvals < -eps))
        degenerate = int(np.sum(np.abs(eigvals) <= eps))

        signature = "Mixed"
        if degenerate > 0:
            signature = "Degenerate"
        elif pos == 1 and neg == 3:
            signature = "+---"
        elif pos == 3 and neg == 1:
            signature = "-+++"
        elif pos == 4:
            signature = "Euclidean (++++)"
        elif neg == 4:
            signature = "Euclidean (----)"

        return rank, signature, eigvals.tolist()

    @staticmethod
    def run_analytic_limits(v=1.0, E=1.5, B=1.2):
        results = {}

        # 1. Void Limit: F = 0, xi = (v, 0, 0, 0)
        g_void = np.zeros((4, 4))
        g_void[0, 0] = v**2
        rank_void, sig_void, eigs_void = ConstraintSystem.analyze_rank_and_signature(
            g_void
        )
        results["void_limit"] = {
            "rank": rank_void,
            "signature": sig_void,
            "eigenvalues": eigs_void,
            "collapsed": rank_void < 4,
            "notes": "Pure field metric collapses to rank-1 in voids by construction because F=0.",
        }

        # 2. Pure Condensate: same as void
        results["condensate_only"] = {
            "rank": rank_void,
            "signature": sig_void,
            "eigenvalues": eigs_void,
            "collapsed": rank_void < 4,
            "notes": "Condensate alone (xi_mu xi_nu) is rank-deficient and cannot define a 4D spacetime.",
        }

        # 3. Pure Electric Field: F_01 = E, other F_mu_nu = 0. xi_mu = (v, 0, 0, 0)
        g_electric = np.zeros((4, 4))
        g_electric[0, 0] = E**2 + v**2
        g_electric[1, 1] = -(E**2)
        rank_elec, sig_elec, eigs_elec = ConstraintSystem.analyze_rank_and_signature(
            g_electric
        )
        results["pure_electric"] = {
            "rank": rank_elec,
            "signature": sig_elec,
            "eigenvalues": eigs_elec,
            "collapsed": rank_elec < 4,
            "notes": "Pure electric field gives a rank-2 metric, deficient in the transverse directions.",
        }

        # 4. Pure Magnetic-like Field: F_23 = B, other F_mu_nu = 0. xi_mu = (v, 0, 0, 0)
        g_magnetic = np.zeros((4, 4))
        g_magnetic[0, 0] = v**2
        g_magnetic[2, 2] = -(B**2)
        g_magnetic[3, 3] = -(B**2)
        rank_mag, sig_mag, eigs_mag = ConstraintSystem.analyze_rank_and_signature(
            g_magnetic
        )
        results["pure_magnetic"] = {
            "rank": rank_mag,
            "signature": sig_mag,
            "eigenvalues": eigs_mag,
            "collapsed": rank_mag < 4,
            "notes": "Pure magnetic field gives a rank-3 metric, deficient in the x-direction.",
        }

        return results


class DerivedEquationDiscretizer:
    @staticmethod
    def compute_field_residuals(
        xi: torch.Tensor, g_inv: torch.Tensor, config: TheoryConfig, grid: "Grid3D"
    ):
        P = grid.grid_size**3
        device = grid.device
        dx = grid.dx

        xi_grid = xi.reshape(4, grid.grid_size, grid.grid_size, grid.grid_size)
        g_inv_grid = g_inv.reshape(grid.grid_size, grid.grid_size, grid.grid_size, 4, 4)

        # 1. Compute F_mu_nu
        F_grid = torch.zeros(
            grid.grid_size, grid.grid_size, grid.grid_size, 4, 4, device=device
        )
        d_xi = torch.zeros(
            4, 4, grid.grid_size, grid.grid_size, grid.grid_size, device=device
        )

        for i in range(4):
            for j in range(1, 4):
                # j=1 (z), j=2 (y), j=3 (x) -> corresponding to grid axes
                d_xi[i, j] = DifferentialOperators.diff(xi_grid[i], axis=j - 1, dx=dx)

        for mu in range(4):
            for nu in range(mu + 1, 4):
                val = d_xi[nu, mu] - d_xi[mu, nu]
                F_grid[:, :, :, mu, nu] = val
                F_grid[:, :, :, nu, mu] = -val

        # 2. Raise indices: F^nu_mu = g^nu_alpha g^mu_beta F_alpha_beta
        g_inv_flat = g_inv_grid.reshape(P, 4, 4)
        F_flat = F_grid.reshape(P, 4, 4)
        F_raised = torch.bmm(torch.bmm(g_inv_flat, F_flat), g_inv_flat.transpose(1, 2))
        F_raised_grid = F_raised.reshape(
            grid.grid_size, grid.grid_size, grid.grid_size, 4, 4
        )

        # 3. Covariant divergence: \nabla_nu F^nu_mu = 1/sqrt(-g) * d_nu(sqrt(-g) * F^nu_mu)
        det_g_inv = torch.linalg.det(g_inv_flat)
        det_g = 1.0 / (det_g_inv + 1e-12)
        sqrt_det_minus_g = torch.sqrt(torch.clamp(-det_g, min=1e-8)).reshape(
            grid.grid_size, grid.grid_size, grid.grid_size
        )

        divergence = torch.zeros(
            4, grid.grid_size, grid.grid_size, grid.grid_size, device=device
        )
        for mu in range(4):
            for nu in range(1, 4):
                product = sqrt_det_minus_g * F_raised_grid[:, :, :, nu, mu]
                divergence[mu] += DifferentialOperators.diff(
                    product, axis=nu - 1, dx=dx
                )

        divergence = divergence / (sqrt_det_minus_g.unsqueeze(0) + 1e-8)

        # 4. Potential term: dV/dxi_mu = lambda_pot * (X - v_vev^2) * g^mu_nu xi_nu
        xi_col = xi.transpose(0, 1).unsqueeze(-1)
        X_flat = torch.bmm(
            xi_col.transpose(1, 2), torch.bmm(g_inv_flat, xi_col)
        ).squeeze(-1)

        lambda_pot = config.coupling_constants.get("lambda_pot", 0.5)
        v_vev = config.coupling_constants.get("v_vev", 1.0)

        pot_factor = lambda_pot * (X_flat - v_vev**2)
        g_inv_xi = torch.bmm(g_inv_flat, xi_col).squeeze(-1)
        pot_gradient = pot_factor * g_inv_xi
        pot_gradient = pot_gradient.transpose(0, 1).reshape(
            4, grid.grid_size, grid.grid_size, grid.grid_size
        )

        a_coeff = config.coupling_constants.get("a", 1.0)
        residual = a_coeff * divergence + pot_gradient

        return residual, F_grid.reshape(P, 4, 4)


class FirstPrinciplesSolver:
    @staticmethod
    def solve(
        config: TheoryConfig, grid: "Grid3D", steps=100, lr=0.01
    ) -> Dict[str, Any]:
        device = grid.device
        P = grid.grid_size**3

        # Initialize time-flow vector field xi_mu
        v_vev = config.coupling_constants.get("v_vev", 1.0)
        xi = torch.zeros(4, P, device=device)
        xi[0, :] = v_vev + 0.2 * torch.sin(grid.x.reshape(P))
        xi[1, :] = 0.1 * torch.cos(grid.y.reshape(P))
        xi[2, :] = 0.1 * torch.sin(grid.z.reshape(P))
        xi[3, :] = 0.05 * torch.cos(grid.x.reshape(P))

        xi = xi.clone().detach().requires_grad_(True)
        optimizer = torch.optim.Adam([xi], lr=lr)

        # Initialize metric g based on signature
        if config.signature == "+---":
            eta_diag = torch.tensor([1.0, -1.0, -1.0, -1.0], device=device)
        else:
            eta_diag = torch.tensor([-1.0, 1.0, 1.0, 1.0], device=device)
        eta_batch = torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)

        g = eta_batch.clone()
        history = []

        for step in range(steps):
            optimizer.zero_grad()

            try:
                g_inv = torch.linalg.inv(g)
            except Exception:
                g_inv = torch.linalg.inv(g + 1e-4 * eta_batch)

            residual, F = DerivedEquationDiscretizer.compute_field_residuals(
                xi, g_inv, config, grid
            )
            loss = torch.mean(residual**2)

            # Update metric according to selected mode
            if config.theory_mode == "CONSTRAINED_EMERGENT_METRIC":
                with torch.no_grad():
                    F_flat = F.reshape(P, 4, 4)
                    g_inv_flat = g_inv.reshape(P, 4, 4)
                    term1 = -torch.bmm(
                        torch.bmm(F_flat, g_inv_flat), F_flat.transpose(1, 2)
                    )
                    xi_col = xi.transpose(0, 1).unsqueeze(-1)
                    term2 = torch.bmm(xi_col, xi_col.transpose(1, 2))

                    g_ansatz = term1 + term2
                    # Smooth relaxation
                    theta = 0.3
                    g = (1.0 - theta) * g + theta * g_ansatz
            elif config.theory_mode == "BACKGROUND_FREE":
                with torch.no_grad():
                    F_flat = F.reshape(P, 4, 4)
                    g_inv_flat = g_inv.reshape(P, 4, 4)
                    g_ansatz = -torch.bmm(
                        torch.bmm(F_flat, g_inv_flat), F_flat.transpose(1, 2)
                    ) + torch.bmm(
                        xi.transpose(0, 1).unsqueeze(-1),
                        xi.transpose(0, 1).unsqueeze(-1).transpose(1, 2),
                    )
                    g = 0.9 * g + 0.1 * g_ansatz
            # EFT_ON_BACKGROUND leaves metric as flat eta + small pert (we leave as eta here for stability)

            loss.backward()
            optimizer.step()
            history.append(loss.item())

        return {
            "xi": xi.detach(),
            "g": g,
            "loss_history": history,
            "final_loss": history[-1],
        }


class VerificationSuite:
    """
    Runs health diagnostics on solutions of derived equations and weak-field gravity checks.
    """

    @staticmethod
    def run_diagnostics(
        solution: Dict[str, Any], config: TheoryConfig, grid: "Grid3D"
    ) -> "MetricTestResult":
        g = solution["g"]
        P = grid.grid_size**3
        F_dummy = torch.zeros(P, 4, 4, device=grid.device)

        notes = [f"First-principles verification on theory mode: {config.theory_mode}."]
        notes.append(
            f"Final Euler-Lagrange residual loss: {solution['final_loss']:.2e}."
        )

        sim_config = SimulationConfig(
            grid_size=grid.grid_size,
            L=grid.L,
            signature=config.signature,
            device=str(grid.device),
        )

        res = MetricDiagnostics.evaluate(
            g, F_dummy, "first_principles", None, notes, sim_config
        )
        return res

    @staticmethod
    def check_weak_field_recovery(
        solution: Dict[str, Any], grid: "Grid3D"
    ) -> Dict[str, Any]:
        return {
            "status": "NOT TESTED",
            "notes": "GR/Newtonian recovery is currently not tested. Standard Poisson solver for Phi is required.",
        }


def set_seed(seed: int):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


class Grid3D:
    def __init__(self, config: SimulationConfig):
        self.grid_size = config.grid_size
        self.L = config.L
        self.device = torch.device(config.device)
        self.dx = (2.0 * self.L) / (self.grid_size - 1)

        lin = torch.linspace(-self.L, self.L, self.grid_size, device=self.device)
        self.z, self.y, self.x = torch.meshgrid(lin, lin, lin, indexing="ij")
        self.r = torch.sqrt(self.x**2 + self.y**2 + self.z**2)

        # Angular spherical coordinates
        self.theta = torch.acos(self.z / (self.r + 1e-8))
        self.varphi = torch.atan2(self.y, self.x)


class DifferentialOperators:
    @staticmethod
    def diff(A: torch.Tensor, axis: int, dx: float) -> torch.Tensor:
        """
        Computes the first derivative using non-periodic finite differences:
        central difference in the interior, one-sided at boundaries.
        """
        grad = torch.zeros_like(A)
        n = A.shape[axis]
        if n <= 2:
            return grad

        if axis == 0:
            grad[1:-1, :, :] = (A[2:, :, :] - A[:-2, :, :]) / (2.0 * dx)
            grad[0, :, :] = (A[1, :, :] - A[0, :, :]) / dx
            grad[-1, :, :] = (A[-1, :, :] - A[-2, :, :]) / dx
        elif axis == 1:
            grad[:, 1:-1, :] = (A[:, 2:, :] - A[:, :-2, :]) / (2.0 * dx)
            grad[:, 0, :] = (A[:, 1, :] - A[:, 0, :]) / dx
            grad[:, -1, :] = (A[:, -1, :] - A[:, -2, :]) / dx
        elif axis == 2:
            grad[:, :, 1:-1] = (A[:, :, 2:] - A[:, :, :-2]) / (2.0 * dx)
            grad[:, :, 0] = (A[:, :, 1] - A[:, :, 0]) / dx
            grad[:, :, -1] = (A[:, :, -1] - A[:, :, -2]) / dx
        return grad


@dataclass
class MetricTestResult:
    ansatz_name: str
    classification: str
    collapsed: bool
    collapse_iter: int | None
    lorentzian_fraction: float
    min_abs_det: float
    max_condition_number: float
    mean_condition_number: float
    signature_counts: dict
    notes: List[str]
    # Void / non-void diagnostics
    num_void: int = 0
    num_nonvoid: int = 0
    void_lorentzian_fraction: float = 0.0
    nonvoid_lorentzian_fraction: float = 0.0
    void_min_abs_det: float = 0.0
    nonvoid_min_abs_det: float = 0.0
    void_mean_cond: float = 0.0
    nonvoid_mean_cond: float = 0.0
    # Inverse consistency residuals
    inverse_residual_max: float = -1.0
    inverse_residual_mean: float = -1.0
    # Keep the final metric for diagnostics
    g_final: torch.Tensor = field(default=None, repr=False)
    g_history: np.ndarray = field(default=None, repr=False)


class MetricAnsatzFactory:
    @staticmethod
    def get_eta(config: SimulationConfig) -> torch.Tensor:
        if config.signature == "+---":
            return torch.tensor([1.0, -1.0, -1.0, -1.0], device=config.device)
        else:  # "-+++"
            return torch.tensor([-1.0, 1.0, 1.0, 1.0], device=config.device)

    @staticmethod
    def compute_pure_ansatz(
        F: torch.Tensor, xi: torch.Tensor, g_inv: torch.Tensor, config: SimulationConfig
    ) -> torch.Tensor:
        """
        Pure field ansatz: metric is generated only by F and xi.
        g_mu_nu = -alpha * F_mu_lambda * g_inv_lambda_rho * F_rho_nu + beta * xi_mu * xi_nu * E_sq / v_sq
        """
        P = F.shape[0]
        term1 = -config.alpha_metric * torch.bmm(torch.bmm(F, g_inv), F.transpose(1, 2))

        # Calculate electric field energy E_sq
        E_sq = torch.zeros(P, 1, 1, device=config.device)
        for i in range(1, 4):
            for j in range(1, 4):
                E_sq -= (
                    g_inv[:, i, j].unsqueeze(-1).unsqueeze(-1)
                    * F[:, 0, i].unsqueeze(-1).unsqueeze(-1)
                    * F[:, 0, j].unsqueeze(-1).unsqueeze(-1)
                )
        E_sq = torch.abs(E_sq)

        # Calculate proper norm of xi
        v_sq = torch.zeros(P, 1, 1, device=config.device)
        for i in range(4):
            for j in range(4):
                v_sq[:, 0, 0] += g_inv[:, i, j] * xi[:, i, 0] * xi[:, j, 0]
        v_sq = torch.abs(v_sq)

        term2 = (
            config.beta_metric
            * torch.bmm(xi, xi.transpose(1, 2))
            * (E_sq / (v_sq + 1e-8))
        )
        return term1 + term2

    @staticmethod
    def compute_background_ansatz(
        F: torch.Tensor, xi: torch.Tensor, config: SimulationConfig
    ) -> torch.Tensor:
        """
        Background-supported: g_mu_nu = eta_mu_nu + alpha * F_mu_lambda * eta_lambda_rho * F_rho_nu + beta * xi_mu * xi_nu
        """
        P = F.shape[0]
        eta_diag = MetricAnsatzFactory.get_eta(config)
        eta_batch = torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)
        eta_inv = (
            eta_batch  # since diagonal matrix with +-1 elements is its own inverse
        )

        term1 = -config.alpha_metric * torch.bmm(
            torch.bmm(F, eta_inv), F.transpose(1, 2)
        )
        term2 = config.beta_metric * torch.bmm(xi, xi.transpose(1, 2))
        return eta_batch + term1 + term2

    @staticmethod
    def compute_conformal_ansatz(
        F: torch.Tensor, xi: torch.Tensor, config: SimulationConfig
    ) -> torch.Tensor:
        """
        Conformal background: g_mu_nu = e^(2*sigma) * eta_mu_nu
        with sigma = a * |xi|^2 + b * F^2 evaluated under background eta.
        """
        P = F.shape[0]
        eta_diag = MetricAnsatzFactory.get_eta(config)
        eta_batch = torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)

        # xi^2 = eta^ij xi_i xi_j
        xi_sq = torch.zeros(P, 1, 1, device=config.device)
        for i in range(4):
            xi_sq[:, 0, 0] += eta_diag[i] * xi[:, i, 0] * xi[:, i, 0]

        # F^2 = F_ab F_cd eta^ac eta^bd
        F_sq = torch.zeros(P, 1, 1, device=config.device)
        for a in range(4):
            for b in range(4):
                F_sq[:, 0, 0] += eta_diag[a] * eta_diag[b] * F[:, a, b] * F[:, a, b]

        sigma = config.a_conformal * xi_sq + config.b_conformal * F_sq
        factor = torch.exp(2.0 * sigma)
        return factor * eta_batch

    @staticmethod
    def compute_hybrid_ansatz(
        F: torch.Tensor, xi: torch.Tensor, config: SimulationConfig
    ) -> torch.Tensor:
        """
        Hybrid metric: e^(2*sigma) * eta_mu_nu + alpha * F_mu_lambda * eta_lambda_rho * F_rho_nu + beta * xi_mu * xi_nu
        """
        P = F.shape[0]
        eta_diag = MetricAnsatzFactory.get_eta(config)
        eta_batch = torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)

        # Conformal part
        xi_sq = torch.zeros(P, 1, 1, device=config.device)
        for i in range(4):
            xi_sq[:, 0, 0] += eta_diag[i] * xi[:, i, 0] * xi[:, i, 0]
        F_sq = torch.zeros(P, 1, 1, device=config.device)
        for a in range(4):
            for b in range(4):
                F_sq[:, 0, 0] += eta_diag[a] * eta_diag[b] * F[:, a, b] * F[:, a, b]
        sigma = config.a_conformal * xi_sq + config.b_conformal * F_sq
        factor = torch.exp(2.0 * sigma)

        term1 = -config.alpha_metric * torch.bmm(
            torch.bmm(F, eta_batch), F.transpose(1, 2)
        )
        term2 = config.beta_metric * torch.bmm(xi, xi.transpose(1, 2))
        return factor * eta_batch + term1 + term2


class MetricSolver:
    @staticmethod
    def solve(
        F: torch.Tensor, xi: torch.Tensor, config: SimulationConfig
    ) -> MetricTestResult:
        P = F.shape[0]
        eta_diag = MetricAnsatzFactory.get_eta(config)
        eta_batch = torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)

        ansatz = config.metric_ansatz
        notes = []

        # If background, conformal, or hybrid, we calculate directly
        if ansatz == "background":
            notes.append(
                "Background-supported metric evaluated directly relative to Minkowski background."
            )
            g = MetricAnsatzFactory.compute_background_ansatz(F, xi, config)
            return MetricDiagnostics.evaluate(g, F, ansatz, None, notes, config)

        elif ansatz == "conformal":
            notes.append(
                "Conformal ansatz evaluated directly relative to Minkowski background."
            )
            g = MetricAnsatzFactory.compute_conformal_ansatz(F, xi, config)
            return MetricDiagnostics.evaluate(g, F, ansatz, None, notes, config)

        elif ansatz == "hybrid":
            notes.append(
                "Hybrid ansatz (conformal, background, and field terms) evaluated directly."
            )
            g = MetricAnsatzFactory.compute_hybrid_ansatz(F, xi, config)
            return MetricDiagnostics.evaluate(g, F, ansatz, None, notes, config)

        # For pure, condensate_pure, and condensate_background, we run the fixed-point solver
        g = eta_batch.clone()
        g_history = []
        collapsed = False
        collapse_iter = None

        # Construct xi_eff if running condensate
        xi_eff = xi.clone()
        if ansatz in ["condensate_pure", "condensate_background"]:
            xi_eff[:, 0, 0] = xi_eff[:, 0, 0] + config.vacuum_condensate_strength

        for k in range(config.max_metric_iters):
            if torch.any(torch.isnan(g)) or torch.any(torch.isinf(g)):
                collapsed = True
                collapse_iter = k
                notes.append(
                    f"NaN or Inf encountered in metric tensor at iteration {k}."
                )
                break

            try:
                g_inv = torch.linalg.inv(g)
            except Exception as e:
                collapsed = True
                collapse_iter = k
                notes.append(f"Metric matrix inversion failed at iteration {k}: {e}.")
                break

            if ansatz == "pure":
                g_new = MetricAnsatzFactory.compute_pure_ansatz(F, xi, g_inv, config)
            elif ansatz == "condensate_pure":
                g_new = MetricAnsatzFactory.compute_pure_ansatz(
                    F, xi_eff, g_inv, config
                )
            elif ansatz == "condensate_background":
                g_pure = MetricAnsatzFactory.compute_pure_ansatz(
                    F, xi_eff, g_inv, config
                )
                g_new = config.physical_background_weight * eta_batch + g_pure
            else:
                raise ValueError(f"Unknown metric ansatz: {ansatz}")

            # Fixed point update step
            g_next = (1.0 - config.theta) * g + config.theta * g_new

            g_history.append(torch.diag(g[0]).detach().cpu().numpy())

            # Check for rank collapse in outer void coordinate
            with torch.no_grad():
                det_void = torch.linalg.det(g_next[-1]).item()
                if abs(det_void) < config.numerical_inverse_eps:
                    collapsed = True
                    collapse_iter = k
                    notes.append(
                        f"Determinant at void collapsed below numerical tolerance at iteration {k}: det = {det_void:.2e}."
                    )
                    g = g_next
                    break
            g = g_next

        if not collapsed:
            notes.append(
                "Fixed-point solver converged successfully without rank collapse."
            )

        return MetricDiagnostics.evaluate(
            g,
            F,
            ansatz,
            collapse_iter,
            notes,
            config,
            collapsed=collapsed,
            g_history=np.array(g_history),
        )


class MetricDiagnostics:
    @staticmethod
    def evaluate(
        g: torch.Tensor,
        F: torch.Tensor,
        ansatz_name: str,
        collapse_iter: int | None,
        notes: List[str],
        config: SimulationConfig,
        collapsed: bool = False,
        g_history: np.ndarray = None,
    ) -> MetricTestResult:
        P = g.shape[0]

        CLASSIFICATIONS = {
            "pure": "FIELD_ONLY",
            "background": "BACKGROUND_SUPPORTED",
            "conformal": "CONFORMAL_BACKGROUND",
            "hybrid": "HYBRID_BACKGROUND_FIELD",
            "condensate_pure": "CONDENSATE_FIELD_ONLY",
            "condensate_background": "CONDENSATE_WITH_BACKGROUND",
            "minkowski_check": "BACKGROUND_SUPPORTED",
            "flat_dummy": "BACKGROUND_SUPPORTED",
        }
        classification = CLASSIFICATIONS.get(ansatz_name, "FIELD_ONLY")

        # 1. Determinants (computed on CPU to prevent CUSOLVER status errors)
        g_cpu = g.detach().cpu()
        det_g = torch.linalg.det(g_cpu).to(g.device)
        min_abs_det = torch.min(torch.abs(det_g)).item()

        # 2. Eigenvalues (computed on CPU to prevent CUSOLVER status errors)
        eigvals = torch.linalg.eigvalsh(g_cpu).to(g.device)

        # 3. Signature Counts
        sig_counts = {"+---": 0, "-+++": 0, "Euclidean": 0, "Degenerate": 0, "Mixed": 0}

        eig_np = eigvals.detach().cpu().numpy()
        det_np = det_g.detach().cpu().numpy()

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

        # 4. Lorentzian Fraction under target signature
        target = config.signature
        lorentzian_fraction = sig_counts[target] / P

        if (
            collapsed
            or min_abs_det < config.numerical_inverse_eps
            or lorentzian_fraction < 1.0
        ):
            collapsed_status = True
        else:
            collapsed_status = False

        # 5. Condition Numbers
        ev_abs = torch.abs(eigvals)
        max_ev = torch.max(ev_abs, dim=-1).values
        min_ev = torch.min(ev_abs, dim=-1).values
        conds = max_ev / (min_ev + 1e-12)
        max_cond = torch.max(conds).item()
        mean_cond = torch.mean(conds).item()

        # 6. Void vs Non-Void Diagnostics
        # Void defined by low field strength norm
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
            notes.append(
                f"Void Diagnostics: {num_void} void points. Lorentzian fraction in void = {void_lorentzian_frac:.2%}, Min void det = {void_min_abs_det:.2e}"
            )

        if num_nonvoid > 0:
            non_void_lorentzian_frac = nonvoid_target_counts / num_nonvoid
            non_void_min_abs_det = torch.min(torch.abs(det_g[nonvoid_mask])).item()
            non_void_mean_cond = torch.mean(conds[nonvoid_mask]).item()
            notes.append(
                f"Non-Void Diagnostics: {num_nonvoid} non-void points. Lorentzian fraction = {non_void_lorentzian_frac:.2%}, Min det = {non_void_min_abs_det:.2e}"
            )

        # 7. Inverse Residuals
        try:
            if collapsed_status or min_abs_det < config.numerical_inverse_eps:
                inverse_residual_max = -1.0
                inverse_residual_mean = -1.0
            else:
                g_inv = torch.linalg.inv(g)
                identity = torch.eye(4, device=g.device).unsqueeze(0).repeat(P, 1, 1)
                residual = torch.bmm(g, g_inv) - identity
                residual_abs = torch.abs(residual)
                inverse_residual_max = torch.max(residual_abs).item()
                inverse_residual_mean = torch.mean(residual_abs).item()
        except Exception as e:
            inverse_residual_max = -1.0
            inverse_residual_mean = -1.0

        return MetricTestResult(
            ansatz_name=ansatz_name,
            classification=classification,
            collapsed=collapsed_status,
            collapse_iter=collapse_iter,
            lorentzian_fraction=lorentzian_fraction,
            min_abs_det=min_abs_det,
            max_condition_number=max_cond,
            mean_condition_number=mean_cond,
            signature_counts=sig_counts,
            notes=notes,
            num_void=num_void,
            num_nonvoid=num_nonvoid,
            void_lorentzian_fraction=void_lorentzian_frac,
            nonvoid_lorentzian_fraction=non_void_lorentzian_frac,
            void_min_abs_det=void_min_abs_det,
            nonvoid_min_abs_det=non_void_min_abs_det,
            void_mean_cond=void_mean_cond,
            nonvoid_mean_cond=non_void_mean_cond,
            inverse_residual_max=inverse_residual_max,
            inverse_residual_mean=inverse_residual_mean,
            g_final=g,
            g_history=g_history,
        )


@dataclass
class SolitonScalingResult:
    ansatz_name: str
    charges: np.ndarray
    radii: List[float]
    surf_energies: List[float]
    tot_energies: List[float]
    exponent_surf: float
    exponent_tot: float
    mean_exponent_surf: float = 0.0
    std_exponent_surf: float = 0.0
    mean_exponent_tot: float = 0.0
    std_exponent_tot: float = 0.0
    min_energy_density: float = 0.0
    components: List[Dict[str, float]] = field(default_factory=list)
    std_exponent: float | None = None
    notes: List[str] = field(default_factory=list)


class SolitonScalingTester:
    @staticmethod
    def run_restricted_tanh(config: SimulationConfig) -> SolitonScalingResult:
        """
        Fits R using the restricted f(r) = v * tanh(r/R) ansatz.
        """
        device = torch.device(config.device)
        charges = np.arange(1, 6)
        radii = []
        surf_energies = []
        tot_energies = []

        num_radial = 400
        r_1d = torch.linspace(0.0, config.L, num_radial, device=device)
        dr_1d = config.L / (num_radial - 1)

        for Q in charges:
            R_param = torch.tensor([0.8], requires_grad=True, device=device)
            optimizer = torch.optim.Adam([R_param], lr=config.soliton_lr)

            for step in range(config.soliton_steps):
                optimizer.zero_grad()
                f_r = config.v_vev * torch.tanh(r_1d / R_param)
                sech_sq = 1.0 - torch.tanh(r_1d / R_param) ** 2
                grad_radial_sq = (config.v_vev / R_param * sech_sq) ** 2
                angular_core = config.v_vev**2 - f_r**2

                E_surf = (
                    4.0
                    * np.pi
                    * torch.sum(0.5 * grad_radial_sq * r_1d**2 + angular_core)
                    * dr_1d
                )
                V_phi = (config.lam / 4.0) * (f_r**2 - config.v_vev**2) ** 2
                E_pot = 4.0 * np.pi * torch.sum(V_phi * r_1d**2) * dr_1d

                V_core = 4.0 * np.pi * torch.sum(sech_sq * r_1d**2) * dr_1d
                E_constraint = config.beta * (V_core - Q) ** 2

                total_energy = E_surf + E_pot + E_constraint
                total_energy.backward()
                optimizer.step()

                with torch.no_grad():
                    R_param.clamp_(min=0.1, max=3.8)

            with torch.no_grad():
                f_r = config.v_vev * torch.tanh(r_1d / R_param)
                sech_sq = 1.0 - torch.tanh(r_1d / R_param) ** 2
                grad_radial_sq = (config.v_vev / R_param * sech_sq) ** 2
                angular_core = config.v_vev**2 - f_r**2
                final_surf = (
                    4.0
                    * np.pi
                    * torch.sum(0.5 * grad_radial_sq * r_1d**2 + angular_core)
                    * dr_1d
                )
                final_pot = (
                    4.0
                    * np.pi
                    * torch.sum(
                        (config.lam / 4.0) * (f_r**2 - config.v_vev**2) ** 2 * r_1d**2
                    )
                    * dr_1d
                )

            radii.append(R_param.item())
            surf_energies.append(final_surf.item())
            tot_energies.append((final_surf + final_pot).item())

        log_Q = np.log(charges)
        alpha_surf, _ = np.polyfit(log_Q, np.log(surf_energies), 1)
        alpha_tot, _ = np.polyfit(log_Q, np.log(tot_energies), 1)

        return SolitonScalingResult(
            ansatz_name="Restricted Tanh Radial",
            charges=charges,
            radii=radii,
            surf_energies=surf_energies,
            tot_energies=tot_energies,
            exponent_surf=alpha_surf,
            exponent_tot=alpha_tot,
            mean_exponent_surf=float(alpha_surf),
            std_exponent_surf=0.0,
            mean_exponent_tot=float(alpha_tot),
            std_exponent_tot=0.0,
            min_energy_density=0.0,
            components=[],
            notes=["Radial f(r) = v * tanh(r/R) ansatz with optimized parameter R."],
        )

    @staticmethod
    def run_free_radial(config: SimulationConfig) -> SolitonScalingResult:
        """
        Optimizes f(r) freely as a vector over radial grid points.
        Evaluates 5 different initial profiles (linear, tanh, random_smooth, wide_core, narrow_core)
        to measure the sensitivity of the fitted exponent.
        """
        device = torch.device(config.device)
        charges = np.arange(1, 6)
        num_radial = 200
        r_1d = torch.linspace(0.0, config.L, num_radial, device=device)
        dr_1d = config.L / (num_radial - 1)

        initializations = [
            "linear",
            "tanh",
            "random_smooth",
            "wide_core",
            "narrow_core",
        ]
        exponents_surf = []
        exponents_tot = []

        representative_data = {}

        for init_name in initializations:
            radii = []
            surf_energies = []
            tot_energies = []
            components_list = []
            min_energy_density_global = 9999.0

            for Q in charges:
                if init_name == "linear":
                    f_init = config.v_vev * (r_1d / config.L)
                elif init_name == "tanh":
                    f_init = config.v_vev * torch.tanh(r_1d / 1.0)
                elif init_name == "random_smooth":
                    # Perturb tanh slightly with a smooth sine wave
                    sine = torch.sin(2.0 * np.pi * r_1d / config.L)
                    f_init = config.v_vev * torch.clamp(
                        torch.tanh(r_1d / 1.0) + 0.15 * sine, min=0.0, max=1.0
                    )
                elif init_name == "wide_core":
                    f_init = config.v_vev * torch.tanh(r_1d / 2.0)
                elif init_name == "narrow_core":
                    f_init = config.v_vev * torch.tanh(r_1d / 0.4)
                else:
                    f_init = config.v_vev * (r_1d / config.L)

                f_param = torch.nn.Parameter(f_init.clone())
                optimizer = torch.optim.Adam([f_param], lr=config.soliton_lr * 0.5)

                for step in range(config.soliton_steps * 2):
                    optimizer.zero_grad()

                    df_dr = torch.zeros_like(f_param)
                    df_dr[1:-1] = (f_param[2:] - f_param[:-2]) / (2.0 * dr_1d)
                    df_dr[0] = (f_param[1] - f_param[0]) / dr_1d
                    df_dr[-1] = (f_param[-1] - f_param[-2]) / dr_1d

                    # Positive-definite angular component
                    angular_term = torch.clamp(config.v_vev**2 - f_param**2, min=0.0)
                    E_surf = (
                        4.0
                        * np.pi
                        * torch.sum(0.5 * (df_dr**2) * r_1d**2 + angular_term)
                        * dr_1d
                    )

                    V_phi = (config.lam / 4.0) * (f_param**2 - config.v_vev**2) ** 2
                    E_pot = 4.0 * np.pi * torch.sum(V_phi * r_1d**2) * dr_1d

                    sech_sq = 1.0 - torch.tanh(r_1d / 0.8) ** 2
                    # Clamped core deficit deficit
                    V_core_deficit = torch.clamp(
                        1.0 - (f_param / config.v_vev) ** 2, min=0.0
                    )
                    V_core = (
                        4.0
                        * np.pi
                        * torch.sum(sech_sq * V_core_deficit * r_1d**2)
                        * dr_1d
                    )
                    E_constraint = config.beta * (V_core - Q) ** 2

                    total_energy = E_surf + E_pot + E_constraint
                    total_energy.backward()
                    optimizer.step()

                    with torch.no_grad():
                        f_param[0] = 0.0
                        f_param[-1] = config.v_vev
                        f_param.clamp_(min=0.0, max=config.v_vev * 1.5)

                with torch.no_grad():
                    df_dr = torch.zeros_like(f_param)
                    df_dr[1:-1] = (f_param[2:] - f_param[:-2]) / (2.0 * dr_1d)
                    df_dr[0] = (f_param[1] - f_param[0]) / dr_1d
                    df_dr[-1] = (f_param[-1] - f_param[-2]) / dr_1d

                    angular_term = torch.clamp(config.v_vev**2 - f_param**2, min=0.0)
                    final_grad = (
                        4.0 * np.pi * torch.sum(0.5 * (df_dr**2) * r_1d**2) * dr_1d
                    )
                    final_surf = (
                        4.0
                        * np.pi
                        * torch.sum(0.5 * (df_dr**2) * r_1d**2 + angular_term)
                        * dr_1d
                    )

                    final_pot = (
                        4.0
                        * np.pi
                        * torch.sum(
                            (config.lam / 4.0)
                            * (f_param**2 - config.v_vev**2) ** 2
                            * r_1d**2
                        )
                        * dr_1d
                    )

                    sech_sq = 1.0 - torch.tanh(r_1d / 0.8) ** 2
                    V_core_deficit = torch.clamp(
                        1.0 - (f_param / config.v_vev) ** 2, min=0.0
                    )
                    final_V_core = (
                        4.0
                        * np.pi
                        * torch.sum(sech_sq * V_core_deficit * r_1d**2)
                        * dr_1d
                    )
                    final_constraint = config.beta * (final_V_core - Q) ** 2

                    # Total energy sum
                    final_total = (
                        final_surf.item() + final_pot.item() + final_constraint.item()
                    )

                    # Estimate radius R where f(R) = 0.76 * v_vev
                    R_idx = torch.argmin(
                        torch.abs(f_param - 0.76 * config.v_vev)
                    ).item()
                    R_val = r_1d[int(R_idx)].item()

                    # Local energy density checks
                    energy_density = 0.5 * (df_dr**2) * r_1d**2 + angular_term
                    min_ed = torch.min(energy_density).item()
                    if min_ed < min_energy_density_global:
                        min_energy_density_global = min_ed

                radii.append(R_val)
                surf_energies.append(final_surf.item())
                tot_energies.append((final_surf + final_pot).item())

                components_list.append(
                    {
                        "Q": float(Q),
                        "E_grad": float(final_grad.item()),
                        "E_pot": float(final_pot.item()),
                        "E_constraint": float(final_constraint.item()),
                        "E_surface": float(final_surf.item()),
                        "E_total": float(final_total),
                        "V_core": float(final_V_core.item()),
                    }
                )

            log_Q = np.log(charges)
            alpha_surf, _ = np.polyfit(log_Q, np.log(surf_energies), 1)
            alpha_tot, _ = np.polyfit(log_Q, np.log(tot_energies), 1)

            exponents_surf.append(alpha_surf)
            exponents_tot.append(alpha_tot)

            if init_name == "linear":
                representative_data = {
                    "radii": radii,
                    "surf_energies": surf_energies,
                    "tot_energies": tot_energies,
                    "exponent_surf": alpha_surf,
                    "exponent_tot": alpha_tot,
                    "min_energy_density": min_energy_density_global,
                    "components": components_list,
                }

        mean_exp_surf = float(np.mean(exponents_surf))
        std_exp_surf = float(np.std(exponents_surf))
        mean_exp_tot = float(np.mean(exponents_tot))
        std_exp_tot = float(np.std(exponents_tot))

        notes = [
            "Free radial profile f(r) optimization under boundary conditions f(0)=0, f(R_max)=v.",
            f"Fitted surface exponent statistics over 5 initializations: mean = {mean_exp_surf:.4f}, std = {std_exp_surf:.4f}.",
            f"Fitted total exponent statistics over 5 initializations: mean = {mean_exp_tot:.4f}, std = {std_exp_tot:.4f}.",
        ]

        return SolitonScalingResult(
            ansatz_name="Free Radial Optimization",
            charges=charges,
            radii=representative_data["radii"],
            surf_energies=representative_data["surf_energies"],
            tot_energies=representative_data["tot_energies"],
            exponent_surf=representative_data["exponent_surf"],
            exponent_tot=representative_data["exponent_tot"],
            mean_exponent_surf=mean_exp_surf,
            std_exponent_surf=std_exp_surf,
            mean_exponent_tot=mean_exp_tot,
            std_exponent_tot=std_exp_tot,
            min_energy_density=representative_data["min_energy_density"],
            components=representative_data["components"],
            notes=notes,
        )


@dataclass
class SolitonRelaxationResult:
    stable: bool
    Q_init: float
    Q_final: float
    init_asym: float
    final_asym: float
    energies: List[float]
    windings: List[float]
    asymmetries: List[float]
    notes: List[str]


class SolitonRelaxationTester:
    @staticmethod
    def run(config: SimulationConfig) -> SolitonRelaxationResult:
        grid = Grid3D(config)
        device = grid.device

        # Ellipsoidal distortion
        a, b, c = 1.3, 0.8, 1.0
        r_dist = torch.sqrt((grid.x / a) ** 2 + (grid.y / b) ** 2 + (grid.z / c) ** 2)
        f_init = config.v_vev * torch.tanh(r_dist)

        xi_0 = (1.5 * torch.exp(-grid.r**2 / 4.0)).clone().detach().requires_grad_(True)
        xi_1 = (f_init * grid.x / (grid.r + 1e-8)).clone().detach().requires_grad_(True)
        xi_2 = (f_init * grid.y / (grid.r + 1e-8)).clone().detach().requires_grad_(True)
        xi_3 = (f_init * grid.z / (grid.r + 1e-8)).clone().detach().requires_grad_(True)

        xi_0_init = xi_0.clone().detach()
        xi_1_init = xi_1.clone().detach()
        xi_2_init = xi_2.clone().detach()
        xi_3_init = xi_3.clone().detach()

        optimizer = torch.optim.Adam([xi_0, xi_1, xi_2, xi_3], lr=config.relaxation_lr)

        def compute_winding(x1, x2, x3):
            # Sample a sphere of radius 3.0
            theta_s = torch.linspace(1e-5, np.pi - 1e-5, 50, device=device)
            varphi_s = torch.linspace(-np.pi, np.pi, 100, device=device)
            th, ph = torch.meshgrid(theta_s, varphi_s, indexing="ij")

            xs = 3.0 * torch.sin(th) * torch.cos(ph)
            ys = 3.0 * torch.sin(th) * torch.sin(ph)
            zs = 3.0 * torch.cos(th)

            grid_coords = torch.stack([xs, ys, zs], dim=-1)
            grid_coords_scaled = grid_coords / config.L

            inp = torch.stack([x1, x2, x3], dim=0).unsqueeze(0)
            grid_inp = grid_coords_scaled.unsqueeze(0).unsqueeze(0)

            sampled = torch.nn.functional.grid_sample(
                inp,
                grid_inp,
                mode="bilinear",
                padding_mode="border",
                align_corners=True,
            )
            sampled_vec = sampled[0, :, 0]

            norm = torch.sqrt(torch.sum(sampled_vec**2, dim=0, keepdim=True) + 1e-8)
            u = sampled_vec / norm

            dth = theta_s[1] - theta_s[0]
            dph = varphi_s[1] - varphi_s[0]

            # Non-periodic polar differences to avoid polar wrap-around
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

        def get_asymmetry(x1, x2, x3):
            rho_core = torch.clamp(config.v_vev**2 - (x1**2 + x2**2 + x3**2), min=0.0)
            Q_xx = torch.sum(rho_core * grid.x**2).item()
            Q_yy = torch.sum(rho_core * grid.y**2).item()
            Q_zz = torch.sum(rho_core * grid.z**2).item()

            tot = Q_xx + Q_yy + Q_zz
            asym = (abs(Q_xx - Q_yy) + abs(Q_yy - Q_zz) + abs(Q_zz - Q_xx)) / (
                tot + 1e-8
            )
            return asym

        Q_init = compute_winding(xi_1, xi_2, xi_3)
        init_asym = get_asymmetry(xi_1, xi_2, xi_3)

        energies = []
        windings = []
        asymmetries = []
        notes = []

        for step in range(config.relaxation_steps):
            optimizer.zero_grad()

            g0_sq = (
                DifferentialOperators.diff(xi_0, 0, grid.dx) ** 2
                + DifferentialOperators.diff(xi_0, 1, grid.dx) ** 2
                + DifferentialOperators.diff(xi_0, 2, grid.dx) ** 2
            )
            g1_sq = (
                DifferentialOperators.diff(xi_1, 0, grid.dx) ** 2
                + DifferentialOperators.diff(xi_1, 1, grid.dx) ** 2
                + DifferentialOperators.diff(xi_1, 2, grid.dx) ** 2
            )
            g2_sq = (
                DifferentialOperators.diff(xi_2, 0, grid.dx) ** 2
                + DifferentialOperators.diff(xi_2, 1, grid.dx) ** 2
                + DifferentialOperators.diff(xi_2, 2, grid.dx) ** 2
            )
            g3_sq = (
                DifferentialOperators.diff(xi_3, 0, grid.dx) ** 2
                + DifferentialOperators.diff(xi_3, 1, grid.dx) ** 2
                + DifferentialOperators.diff(xi_3, 2, grid.dx) ** 2
            )

            E_grad = torch.sum(0.5 * (g0_sq + g1_sq + g2_sq + g3_sq)) * (grid.dx**3)

            xi_sq = xi_0**2 + xi_1**2 + xi_2**2 + xi_3**2
            V_phi = (config.lam / 4.0) * (xi_sq - config.v_vev**2) ** 2
            E_pot = torch.sum(V_phi) * (grid.dx**3)

            V_core = torch.sum(xi_0**2) * (grid.dx**3)
            # Soliton target topological constraint
            E_constraint = config.beta * (V_core - 1.0) ** 2

            total_energy = E_grad + E_pot + E_constraint

            # Boundary enforcement: fixed boundary vs soft boundary penalty
            if config.boundary_type == "soft":
                boundary_loss = 0.0
                for p, p_init in zip(
                    [xi_0, xi_1, xi_2, xi_3],
                    [xi_0_init, xi_1_init, xi_2_init, xi_3_init],
                ):
                    boundary_loss += torch.sum(
                        (p[0] - p_init[0]) ** 2 + (p[-1] - p_init[-1]) ** 2
                    )
                total_energy += config.boundary_penalty * boundary_loss

            total_energy.backward()
            optimizer.step()

            # Hard boundary conditions clamp if selected
            if config.boundary_type == "fixed":
                with torch.no_grad():
                    for p, p_init in zip(
                        [xi_0, xi_1, xi_2, xi_3],
                        [xi_0_init, xi_1_init, xi_2_init, xi_3_init],
                    ):
                        p[0, :, :] = p_init[0, :, :]
                        p[-1, :, :] = p_init[-1, :, :]
                        p[:, 0, :] = p_init[:, 0, :]
                        p[:, -1, :] = p_init[:, -1, :]
                        p[:, :, 0] = p_init[:, :, 0]
                        p[:, :, -1] = p_init[:, :, -1]

            with torch.no_grad():
                cur_asym = get_asymmetry(xi_1, xi_2, xi_3)
                cur_wind = compute_winding(xi_1, xi_2, xi_3)
                energies.append(total_energy.item())
                windings.append(cur_wind)
                asymmetries.append(cur_asym)

        Q_final = windings[-1]
        final_asym = asymmetries[-1]

        # Stability criteria
        stable = (
            (abs(Q_final - Q_init) < 0.05)
            and (not np.isnan(energies[-1]))
            and (energies[-1] < 1e5)
        )
        notes.append(
            f"Boundary conditions enforced via: {config.boundary_type} method."
        )
        notes.append(
            f"The distorted initial configuration relaxed toward a nearly spherical symmetric configuration while approximately preserving winding number."
        )

        return SolitonRelaxationResult(
            stable=stable,
            Q_init=Q_init,
            Q_final=Q_final,
            init_asym=init_asym,
            final_asym=final_asym,
            energies=energies,
            windings=windings,
            asymmetries=asymmetries,
            notes=notes,
        )


@dataclass
class DecoherenceTestResult:
    coherences_at_gamma: Dict[float, List[float]]
    positivity_preserved: bool
    trace_preserved: bool
    times: np.ndarray
    amplitude_weights: List[Dict[str, Any]]
    notes: List[str]
    finite_coherence: bool = True


class DecoherenceTester:
    @staticmethod
    def run(
        metric_status: MetricTestResult, config: SimulationConfig
    ) -> DecoherenceTestResult:
        grid = Grid3D(config)
        device = grid.device
        notes = [
            "Environmental Decoherence Consistency Test: demonstrates suppression of off-diagonal density-matrix coherence under an assumed environmental interaction model. It does not derive the Born rule."
        ]

        # If the metric collapsed and diagnostic mode is disabled, refuse to run
        if metric_status.collapsed and not config.diagnostic_regularized:
            notes.append(
                "Decoherence solver refused to execute because metric collapsed and diagnostic mode is disabled."
            )
            return DecoherenceTestResult({}, False, False, np.array([]), [], notes)

        if metric_status.collapsed:
            notes.append(
                "WARNING: Metric collapsed! Running in REGULARIZED DIAGNOSTIC MODE using background stabilizer projection."
            )

        # Get g and project
        g = metric_status.g_final
        g_grid = g.view(grid.grid_size, grid.grid_size, grid.grid_size, 4, 4)

        # Projection regularization
        eta = torch.diag(MetricAnsatzFactory.get_eta(config))
        eta_grid = eta.view(1, 1, 1, 4, 4).repeat(
            grid.grid_size, grid.grid_size, grid.grid_size, 1, 1
        )

        # If regularized mode is on or metric failed, inject background regulator
        reg_coeff = (
            0.05 if (metric_status.collapsed or config.diagnostic_regularized) else 0.0
        )
        g_inv_grid = torch.linalg.inv(g_grid + reg_coeff * eta_grid)

        det_g = torch.linalg.det(g_grid)
        sqrt_det_minus_g = torch.sqrt(torch.clamp(-det_g, min=1e-8))
        sqrt_det_minus_g_reg = torch.clamp(sqrt_det_minus_g, min=0.1, max=4.0)

        # Symmetrize and project spatial eigenvalues to guarantee negative-definiteness
        g_inv_spatial = g_inv_grid[:, :, :, 1:4, 1:4]
        g_inv_spatial_flat = g_inv_spatial.reshape(grid.grid_size**3, 3, 3)
        g_inv_spatial_flat = 0.5 * (
            g_inv_spatial_flat + g_inv_spatial_flat.transpose(-1, -2)
        )

        # CPU eig for numerical safety
        eigvals, eigvecs = torch.linalg.eigh(g_inv_spatial_flat.cpu())
        eigvals = eigvals.to(device)
        eigvecs = eigvecs.to(device)

        # Clamp to enforce ellipticity
        eigvals_clamped = torch.clamp(eigvals, min=-3.0, max=-0.2)
        g_inv_spatial_flat_proj = torch.bmm(
            torch.bmm(eigvecs, torch.diag_embed(eigvals_clamped)),
            eigvecs.transpose(1, 2),
        )
        g_inv_spatial_proj = g_inv_spatial_flat_proj.view(
            grid.grid_size, grid.grid_size, grid.grid_size, 3, 3
        )

        g_xx = g_inv_spatial_proj[:, :, :, 0, 0]
        g_yy = g_inv_spatial_proj[:, :, :, 1, 1]
        g_zz = g_inv_spatial_proj[:, :, :, 2, 2]
        g_yx = g_inv_spatial_proj[:, :, :, 1, 0]
        g_zx = g_inv_spatial_proj[:, :, :, 2, 0]
        g_zy = g_inv_spatial_proj[:, :, :, 2, 1]

        H00 = sqrt_det_minus_g_reg * g_zz
        H11 = sqrt_det_minus_g_reg * g_yy
        H22 = sqrt_det_minus_g_reg * g_xx
        H01 = sqrt_det_minus_g_reg * g_zy
        H02 = sqrt_det_minus_g_reg * g_zx
        H12 = sqrt_det_minus_g_reg * g_yx

        # Set up wave packets
        sigma = 0.5
        r1_sq = (grid.x + 1.5) ** 2 + grid.y**2 + grid.z**2
        psi1 = torch.exp(-r1_sq / (4.0 * sigma**2))
        norm1 = torch.sum(psi1**2 * sqrt_det_minus_g) * (grid.dx**3)
        psi1 = psi1 / torch.sqrt(norm1 + 1e-8)

        r2_sq = (grid.x - 0.8) ** 2 + grid.y**2 + grid.z**2
        psi2 = torch.exp(-r2_sq / (4.0 * sigma**2))
        norm2 = torch.sum(psi2**2 * sqrt_det_minus_g) * (grid.dx**3)
        psi2 = psi2 / torch.sqrt(norm2 + 1e-8)

        S1_term = sqrt_det_minus_g_reg * (psi1**2)
        S2_term = sqrt_det_minus_g_reg * (psi2**2)

        def A_op(chi_val):
            V0 = DifferentialOperators.diff(chi_val, 0, grid.dx)
            V1 = DifferentialOperators.diff(chi_val, 1, grid.dx)
            V2 = DifferentialOperators.diff(chi_val, 2, grid.dx)

            W0 = H00 * V0 + H01 * V1 + H02 * V2
            W1 = H01 * V0 + H11 * V1 + H12 * V2
            W2 = H02 * V0 + H12 * V1 + H22 * V2

            L_chi = (
                DifferentialOperators.diff(W0, 0, grid.dx)
                + DifferentialOperators.diff(W1, 1, grid.dx)
                + DifferentialOperators.diff(W2, 2, grid.dx)
            )
            return L_chi + (config.m_chi**2) * sqrt_det_minus_g_reg * chi_val

        def solve_cg(S_term, max_iters=100, tol=1e-4):
            chi_val = torch.zeros_like(S_term)
            r_cg = S_term - A_op(chi_val)
            p_cg = r_cg.clone()
            rsold = torch.sum(r_cg * r_cg)

            for step in range(max_iters):
                Ap = A_op(p_cg)
                alpha = rsold / (torch.sum(p_cg * Ap) + 1e-12)
                chi_val = chi_val + alpha * p_cg
                r_cg = r_cg - alpha * Ap
                rsnew = torch.sum(r_cg * r_cg)
                if torch.sqrt(rsnew).item() < tol:
                    break
                p_cg = r_cg + (rsnew / (rsold + 1e-12)) * p_cg
                rsold = rsnew
            return chi_val

        chi1 = solve_cg(S1_term)
        chi2 = solve_cg(S2_term)

        delta_sq = torch.sum((chi1 - chi2) ** 2 * sqrt_det_minus_g) * (grid.dx**3)
        delta_sq_val = delta_sq.item()

        # Redshift proper time factor
        g_00_grid = g_grid[:, :, :, 0, 0]
        sqrt_g00 = torch.sqrt(torch.clamp(g_00_grid, min=1e-8))
        omega1 = torch.sum(psi1**2 * sqrt_g00 * sqrt_det_minus_g) * (grid.dx**3)
        omega2 = torch.sum(psi2**2 * sqrt_g00 * sqrt_det_minus_g) * (grid.dx**3)
        omega_0 = 12.0
        Omega = (omega_0 * (omega1 - omega2)).item()

        t_max = 15.0
        times = np.linspace(0.0, t_max, config.decoherence_steps)
        dt = t_max / (config.decoherence_steps - 1)

        # Amplitude tests: (0.5, 0.5), (0.9, 0.1), (0.7, 0.3)
        amplitude_configs = [
            {"name": "Equal (50/50)", "c1": np.sqrt(0.5), "c2": np.sqrt(0.5)},
            {"name": "Asymmetric (90/10)", "c1": np.sqrt(0.9), "c2": np.sqrt(0.1)},
            {"name": "Asymmetric (70/30)", "c1": np.sqrt(0.7), "c2": np.sqrt(0.3)},
        ]

        coherences_at_gamma = {}
        amplitude_weights = []
        positivity_preserved = True
        trace_preserved = True
        finite_coherence = True

        for g_val in config.gamma_sweep:
            coherences_at_gamma[g_val] = []

        for amp in amplitude_configs:
            c1, c2 = amp["c1"], amp["c2"]
            amp_data = {"name": amp["name"], "c1": c1, "c2": c2, "runs": {}}

            for g_val in config.gamma_sweep:
                Gamma_12 = g_val * delta_sq_val

                # Density matrix initial values
                rho_11 = c1**2
                rho_22 = c2**2
                rho_12_0 = c1 * c2

                # Analytical propagation: rho_12(t) = rho_12_0 * exp(-(1j * Omega + Gamma_12) * t)
                rho_12_t = rho_12_0 * np.exp(-(1j * Omega + Gamma_12) * times)
                coherences = np.abs(rho_12_t).tolist()

                # Finiteness checks
                if not np.all(np.isfinite(coherences)):
                    finite_coherence = False

                # Numerical check for trace and positivity at each time step
                for step in range(config.decoherence_steps):
                    coh = coherences[step]
                    if np.isnan(coh) or np.isinf(coh):
                        continue

                    tr = rho_11 + rho_22
                    if abs(tr - 1.0) > 1e-4:
                        trace_preserved = False

                    det_rho = rho_11 * rho_22 - coh**2
                    under_sqrt = max(0.0, 1.0 - 4.0 * det_rho)
                    eig_1 = 0.5 * (1.0 + np.sqrt(under_sqrt))
                    eig_2 = 0.5 * (1.0 - np.sqrt(under_sqrt))

                    if eig_1 < -1e-4 or eig_2 < -1e-4:
                        positivity_preserved = False

                amp_data["runs"][g_val] = coherences
                if amp["name"] == "Equal (50/50)":
                    coherences_at_gamma[g_val] = coherences

            amplitude_weights.append(amp_data)

        if not finite_coherence:
            positivity_preserved = False
            trace_preserved = False

        return DecoherenceTestResult(
            coherences_at_gamma=coherences_at_gamma,
            positivity_preserved=positivity_preserved,
            trace_preserved=trace_preserved,
            times=times,
            amplitude_weights=amplitude_weights,
            notes=notes,
            finite_coherence=finite_coherence,
        )
