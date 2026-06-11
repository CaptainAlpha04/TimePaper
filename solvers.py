import torch
import numpy as np
from theory import TheoryConfig, SimulationConfig
from discretization import Grid3D, DifferentialOperators
from metric_construction import MetricConstructionRegistry


class DerivedEquationSolver:
    @staticmethod
    def compute_residuals(
        xi: torch.Tensor, g: torch.Tensor, config: TheoryConfig, grid: Grid3D
    ):
        P = grid.grid_size**3
        device = grid.device
        dx = grid.dx

        # Reshape xi and g
        xi_grid = xi.reshape(4, grid.grid_size, grid.grid_size, grid.grid_size)
        g_grid = g.reshape(grid.grid_size, grid.grid_size, grid.grid_size, 4, 4)

        # Minkowski background for projection/regularization
        if config.signature == "+---":
            eta_diag = torch.tensor([1.0, -1.0, -1.0, -1.0], device=device)
        else:
            eta_diag = torch.tensor([-1.0, 1.0, 1.0, 1.0], device=device)
        eta_grid = (
            torch.diag(eta_diag)
            .view(1, 1, 1, 4, 4)
            .repeat(grid.grid_size, grid.grid_size, grid.grid_size, 1, 1)
        )

        # Compute inverse metric
        g_flat = g.reshape(P, 4, 4)
        try:
            g_inv_flat = torch.linalg.inv(g_flat)
        except Exception:
            g_inv_flat = torch.linalg.inv(
                g_flat + 1e-4 * torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)
            )
        g_inv_grid = g_inv_flat.reshape(
            grid.grid_size, grid.grid_size, grid.grid_size, 4, 4
        )

        # 1. Compute F_mu_nu
        F_grid = torch.zeros(
            grid.grid_size, grid.grid_size, grid.grid_size, 4, 4, device=device
        )
        d_xi = torch.zeros(
            4, 4, grid.grid_size, grid.grid_size, grid.grid_size, device=device
        )

        for i in range(4):
            for j in range(
                1, 4
            ):  # spatial derivatives (z, y, x) corresponding to grid axes 0, 1, 2
                d_xi[i, j] = DifferentialOperators.diff(xi_grid[i], axis=j - 1, dx=dx)

        for mu in range(4):
            for nu in range(mu + 1, 4):
                val = d_xi[nu, mu] - d_xi[mu, nu]
                F_grid[:, :, :, mu, nu] = val
                F_grid[:, :, :, nu, mu] = -val

        F_flat = F_grid.reshape(P, 4, 4)

        # 2. Raise indices for F: F^nu_mu = g^nu_alpha g^mu_beta F_alpha_beta
        # F_raised = g_inv * F * g_inv^T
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

        # 4. xi potential gradient term: dV/dxi_mu = lambda_pot * (X - v_vev^2) * g^mu_nu xi_nu
        xi_col = xi.transpose(0, 1).unsqueeze(-1)  # P x 4 x 1
        X_flat = torch.bmm(
            xi_col.transpose(1, 2), torch.bmm(g_inv_flat, xi_col)
        ).squeeze(
            -1
        )  # P x 1

        lambda_pot = config.constants.get("lambda_pot", 0.5)
        v_vev = config.constants.get("v_vev", 1.0)

        pot_factor = lambda_pot * (X_flat - v_vev**2)
        g_inv_xi = torch.bmm(g_inv_flat, xi_col).squeeze(-1)
        pot_gradient = pot_factor * g_inv_xi
        pot_gradient = pot_gradient.transpose(0, 1).reshape(
            4, grid.grid_size, grid.grid_size, grid.grid_size
        )

        a_coeff = config.constants.get("a", 1.0)

        # Derived Euler-Lagrange equations for xi_mu
        E_xi = a_coeff * divergence + pot_gradient

        # 5. Constraint residual: C_munu = g_munu - G_munu
        # Select ansatz based on theory mode
        if config.theory_mode == "FIELD_ONLY_CONSTRAINED":
            # Candidate C (pure mixed field and condensate)
            G_flat = MetricConstructionRegistry.compute_candidate_metric(
                "C",
                F_flat,
                xi_col,
                g_inv_flat,
                SimulationConfig(grid_size=grid.grid_size, signature=config.signature),
            )
        elif config.theory_mode == "BACKGROUND_EFFECTIVE":
            # Minkowski + Candidate C
            G_flat = MetricConstructionRegistry.compute_candidate_metric(
                "E",
                F_flat,
                xi_col,
                g_inv_flat,
                SimulationConfig(grid_size=grid.grid_size, signature=config.signature),
            )
        elif config.theory_mode == "VACUUM_SUPPORTED":
            # Vacuum supported tetrad
            G_flat = MetricConstructionRegistry.compute_candidate_metric(
                "E",
                F_flat,
                xi_col,
                g_inv_flat,
                SimulationConfig(grid_size=grid.grid_size, signature=config.signature),
            )
        else:
            # Baseline is flat Minkowski
            G_flat = eta_grid.reshape(P, 4, 4)

        C_munu = g_flat - G_flat

        # 6. Stress-Energy Tensor and Conservation Residual: \partial_mu T^mu_nu
        # T_munu = a * (F_mu_alpha F_nu^alpha - 1/4 g_munu F^2) + g_munu V(X) - 2 V'(X) xi_mu xi_nu
        F_sq = torch.bmm(F_raised, F_flat.transpose(1, 2))
        F_sq_scalar = (
            torch.diagonal(F_sq, dim1=-2, dim2=-1).sum(-1, keepdim=True).unsqueeze(-1)
        )  # P x 1 x 1

        # F_mu_alpha F_nu^alpha = F_mu_alpha g_inv_alpha_beta F_beta_nu (since F_nu^alpha = g^alpha_beta F_beta_nu)
        F_F = torch.bmm(torch.bmm(F_flat, g_inv_flat), F_flat.transpose(1, 2))

        V_val = 0.25 * lambda_pot * (X_flat - v_vev**2) ** 2
        V_prime = 0.5 * lambda_pot * (X_flat - v_vev**2)

        T_flat = (
            a_coeff * (F_F - 0.25 * g_flat * F_sq_scalar)
            + g_flat * V_val.unsqueeze(-1)
            - 2.0 * V_prime.unsqueeze(-1) * torch.bmm(xi_col, xi_col.transpose(1, 2))
        )

        # Raise indices: T^mu_nu = g^mu_alpha g^nu_beta T_alpha_beta
        T_raised = torch.bmm(torch.bmm(g_inv_flat, T_flat), g_inv_flat.transpose(1, 2))
        T_raised_grid = T_raised.reshape(
            grid.grid_size, grid.grid_size, grid.grid_size, 4, 4
        )

        # Flat conservation residual: \partial_mu T^mu_nu = \sum_{j=1}^3 \partial_j T^j_nu
        T_conservation = torch.zeros(
            4, grid.grid_size, grid.grid_size, grid.grid_size, device=device
        )
        for nu in range(4):
            for mu in range(1, 4):  # spatial indices
                T_conservation[nu] += DifferentialOperators.diff(
                    T_raised_grid[:, :, :, mu, nu], axis=mu - 1, dx=dx
                )

        return E_xi, C_munu, T_conservation, F_flat, T_flat

    @classmethod
    def solve(cls, config: TheoryConfig, grid: Grid3D, steps=100, lr=0.01) -> dict:
        device = grid.device
        P = grid.grid_size**3

        # Initialize xi_mu
        v_vev = config.constants.get("v_vev", 1.0)
        xi = torch.zeros(4, P, device=device)
        xi[0, :] = v_vev + 0.2 * torch.sin(grid.x.reshape(P))
        xi[1, :] = 0.1 * torch.cos(grid.y.reshape(P))
        xi[2, :] = 0.1 * torch.sin(grid.z.reshape(P))
        xi[3, :] = 0.05 * torch.cos(grid.x.reshape(P))

        # Initialize metric g
        if config.signature == "+---":
            eta_diag = torch.tensor([1.0, -1.0, -1.0, -1.0], device=device)
        else:
            eta_diag = torch.tensor([-1.0, 1.0, 1.0, 1.0], device=device)
        eta_batch = torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)

        g = eta_batch.clone()

        # Make parameters
        xi = xi.clone().detach().requires_grad_(True)
        g = g.clone().detach().requires_grad_(True)

        optimizer = torch.optim.Adam([xi, g], lr=lr)

        history_loss = []
        history_el = []
        history_const = []
        history_cons = []

        for step in range(steps):
            optimizer.zero_grad()

            E_xi, C_munu, T_cons, F, T = cls.compute_residuals(xi, g, config, grid)

            loss_el = torch.mean(E_xi**2)
            loss_const = torch.mean(C_munu**2)
            loss_cons = torch.mean(T_cons**2)

            total_loss = loss_el + 5.0 * loss_const + loss_cons

            total_loss.backward()
            optimizer.step()

            with torch.no_grad():
                g.copy_(0.5 * (g + g.transpose(-1, -2)))

            history_loss.append(total_loss.item())
            history_el.append(loss_el.item())
            history_const.append(loss_const.item())
            history_cons.append(loss_cons.item())

        return {
            "xi": xi.detach(),
            "g": g.detach(),
            "loss_history": history_loss,
            "el_loss_history": history_el,
            "constraint_loss_history": history_const,
            "conservation_loss_history": history_cons,
            "final_loss": history_loss[-1],
            "final_el_loss": history_el[-1],
            "final_constraint_loss": history_const[-1],
            "final_conservation_loss": history_cons[-1],
        }
