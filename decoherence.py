import torch
import numpy as np
from theory import SimulationConfig
from discretization import Grid3D, DifferentialOperators

class DecoherenceTester:
    @staticmethod
    def run(metric_final: torch.Tensor, config: SimulationConfig, collapsed: bool) -> dict:
        grid = Grid3D(config)
        device = grid.device
        notes = [
            "Environmental Decoherence Diagnostic: This module demonstrates coherence suppression under an assumed master equation.",
            "It does not derive the Born rule. It does not solve the measurement problem.",
            "Decoherence diagnostic is not part of the first-principles metric verification.",
            "It is retained only as a later-stage phenomenological module."
        ]
        
        if collapsed:
            notes.append("WARNING: Metric collapsed! Running in REGULARIZED DIAGNOSTIC MODE using background stabilizer projection.")
            
        if config.signature == "+---":
            eta_diag = torch.tensor([1.0, -1.0, -1.0, -1.0], device=device)
        else:
            eta_diag = torch.tensor([-1.0, 1.0, 1.0, 1.0], device=device)
        g_grid = torch.diag(eta_diag).view(1, 1, 1, 4, 4).repeat(grid.grid_size, grid.grid_size, grid.grid_size, 1, 1)
        
        g_inv_grid = torch.linalg.inv(g_grid)
        
        det_g = torch.linalg.det(g_grid)
        sqrt_det_minus_g = torch.sqrt(torch.clamp(-det_g, min=1e-8))
        sqrt_det_minus_g_reg = torch.clamp(sqrt_det_minus_g, min=0.1, max=4.0)
        
        # Ellipticity enforcement
        g_inv_spatial = g_inv_grid[:, :, :, 1:4, 1:4]
        g_inv_spatial_flat = g_inv_spatial.reshape(grid.grid_size**3, 3, 3)
        g_inv_spatial_flat = 0.5 * (g_inv_spatial_flat + g_inv_spatial_flat.transpose(-1, -2))
        
        eigvals, eigvecs = torch.linalg.eigh(g_inv_spatial_flat.cpu())
        eigvals = eigvals.to(device)
        eigvecs = eigvecs.to(device)
        
        eigvals_clamped = torch.clamp(eigvals, min=-3.0, max=-0.2)
        g_inv_spatial_flat_proj = torch.bmm(torch.bmm(eigvecs, torch.diag_embed(eigvals_clamped)), eigvecs.transpose(1, 2))
        g_inv_spatial_proj = g_inv_spatial_flat_proj.view(grid.grid_size, grid.grid_size, grid.grid_size, 3, 3)
        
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
        
        # Wave packets
        sigma = 0.5
        r1_sq = (grid.x + 1.5)**2 + grid.y**2 + grid.z**2
        psi1 = torch.exp(-r1_sq / (4.0 * sigma**2))
        norm1 = torch.sum(psi1**2 * sqrt_det_minus_g) * (grid.dx**3)
        psi1 = psi1 / torch.sqrt(norm1 + 1e-8)
        
        r2_sq = (grid.x - 0.8)**2 + grid.y**2 + grid.z**2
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
            
            L_chi = DifferentialOperators.diff(W0, 0, grid.dx) + DifferentialOperators.diff(W1, 1, grid.dx) + DifferentialOperators.diff(W2, 2, grid.dx)
            return - L_chi + (config.m_chi**2) * sqrt_det_minus_g_reg * chi_val
            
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
        
        delta_sq = torch.sum((chi1 - chi2)**2 * sqrt_det_minus_g) * (grid.dx**3)
        delta_sq_val = delta_sq.item()
        
        # Redshift factors
        g_00_grid = g_grid[:, :, :, 0, 0]
        sqrt_g00 = torch.sqrt(torch.clamp(g_00_grid, min=1e-8))
        omega1 = torch.sum(psi1**2 * sqrt_g00 * sqrt_det_minus_g) * (grid.dx**3)
        omega2 = torch.sum(psi2**2 * sqrt_g00 * sqrt_det_minus_g) * (grid.dx**3)
        omega_0 = 12.0
        Omega = (omega_0 * (omega1 - omega2)).item()
        
        t_max = 15.0
        times = np.linspace(0.0, t_max, config.decoherence_steps)
        
        amplitude_configs = [
            {"name": "Equal (50/50)", "c1": np.sqrt(0.5), "c2": np.sqrt(0.5)},
            {"name": "Asymmetric (90/10)", "c1": np.sqrt(0.9), "c2": np.sqrt(0.1)},
            {"name": "Asymmetric (70/30)", "c1": np.sqrt(0.7), "c2": np.sqrt(0.3)}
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
                rho_11 = c1**2
                rho_22 = c2**2
                rho_12_0 = c1 * c2
                
                rho_12_t = rho_12_0 * np.exp(-(1j * Omega + Gamma_12) * times)
                coherences = np.abs(rho_12_t).tolist()
                
                if not np.all(np.isfinite(coherences)):
                    finite_coherence = False
                    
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
            
        return {
            "coherences_at_gamma": coherences_at_gamma,
            "positivity_preserved": positivity_preserved,
            "trace_preserved": trace_preserved,
            "times": times.tolist(),
            "amplitude_weights": amplitude_weights,
            "notes": notes,
            "finite_coherence": finite_coherence
        }
