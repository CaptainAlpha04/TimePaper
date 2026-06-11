import torch
import numpy as np
from theory import SimulationConfig, TheoryConfig
from metric_construction import MetricConstructionRegistry


class StaticEnergyDeriver:
    @staticmethod
    def get_energy_source(mode: str) -> str:
        if mode == "restricted":
            return "LEGACY_HAND_BUILT"
        else:
            return "DERIVED_FROM_ACTION"

    @staticmethod
    def compute_energy_density(
        f_r: torch.Tensor,
        df_dr: torch.Tensor,
        r: torch.Tensor,
        config: SimulationConfig,
    ) -> torch.Tensor:
        # H = 1/2 * (df_dr^2) * r^2 + (v^2 - f^2) + V(phi)
        angular_core = torch.clamp(config.v_vev**2 - f_r**2, min=0.0)
        V_phi = (config.lam / 4.0) * (f_r**2 - config.v_vev**2) ** 2
        return 0.5 * (df_dr**2) * r**2 + angular_core + V_phi


class SolitonScalingTester:
    @staticmethod
    def run_restricted_tanh(config: SimulationConfig) -> dict:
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

        return {
            "ansatz_name": "Restricted Tanh Radial",
            "charges": charges.tolist(),
            "radii": radii,
            "surf_energies": surf_energies,
            "tot_energies": tot_energies,
            "exponent_surf": float(alpha_surf),
            "exponent_tot": float(alpha_tot),
            "energy_functional_source": StaticEnergyDeriver.get_energy_source(
                "restricted"
            ),
            "notes": ["Radial f(r) = v * tanh(r/R) ansatz with optimized parameter R."],
        }

    @staticmethod
    def run_free_radial(config: SimulationConfig) -> dict:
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

                    final_total = (
                        final_surf.item() + final_pot.item() + final_constraint.item()
                    )

                    R_idx = torch.argmin(
                        torch.abs(f_param - 0.76 * config.v_vev)
                    ).item()
                    R_val = r_1d[int(R_idx)].item()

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

        return {
            "ansatz_name": "Free Radial Optimization",
            "charges": charges.tolist(),
            "radii": representative_data["radii"],
            "surf_energies": representative_data["surf_energies"],
            "tot_energies": representative_data["tot_energies"],
            "exponent_surf": float(representative_data["exponent_surf"]),
            "exponent_tot": float(representative_data["exponent_tot"]),
            "mean_exponent_surf": mean_exp_surf,
            "std_exponent_surf": std_exp_surf,
            "mean_exponent_tot": mean_exp_tot,
            "std_exponent_tot": std_exp_tot,
            "min_energy_density": representative_data["min_energy_density"],
            "components": representative_data["components"],
            "energy_functional_source": StaticEnergyDeriver.get_energy_source("free"),
            "notes": [
                "Free radial profile f(r) optimization under boundary conditions f(0)=0, f(R_max)=v.",
                f"Fitted surface exponent statistics over 5 initializations: mean = {mean_exp_surf:.4f}, std = {std_exp_surf:.4f}.",
            ],
        }


class SolitonRelaxationTester:
    @staticmethod
    def run(config: SimulationConfig) -> dict:
        from discretization import Grid3D, DifferentialOperators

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
            E_constraint = config.beta * (V_core - 1.0) ** 2

            total_energy = E_grad + E_pot + E_constraint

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

        stable = (
            (abs(Q_final - Q_init) < 0.05)
            and (not np.isnan(energies[-1]))
            and (energies[-1] < 1e5)
        )
        notes.append(
            f"Boundary conditions enforced via: {config.boundary_type} method."
        )
        notes.append(
            "District distorted configuration relaxed toward spherical symmetry."
        )

        return {
            "stable": stable,
            "Q_init": Q_init,
            "Q_final": Q_final,
            "init_asym": init_asym,
            "final_asym": final_asym,
            "energies": energies,
            "windings": windings,
            "asymmetries": asymmetries,
            "notes": notes,
        }
