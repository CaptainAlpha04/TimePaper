import torch
from dataclasses import dataclass, field
from theory import TheoryConfig, SimulationConfig

@dataclass
class MetricConstructionResult:
    name: str
    status: str
    relation_type: str  # "DERIVED_FROM_ACTION", "CONSTRAINED_BY_LAGRANGE_MULTIPLIER", "PHENOMENOLOGICAL_ANSATZ", "BACKGROUND_SUPPORTED_EFFECTIVE_MODEL"
    formula_latex: str
    analytic_rank_results: dict
    numerical_health: dict
    notes: list[str] = field(default_factory=list)

class MetricConstructionRegistry:
    @staticmethod
    def get_relation_type(name: str) -> str:
        registry = {
            "A": "PHENOMENOLOGICAL_ANSATZ",
            "B": "PHENOMENOLOGICAL_ANSATZ",
            "C": "CONSTRAINED_BY_LAGRANGE_MULTIPLIER",
            "D": "DERIVED_FROM_ACTION",
            "E": "BACKGROUND_SUPPORTED_EFFECTIVE_MODEL",
            "legacy_pure": "PHENOMENOLOGICAL_ANSATZ",
            "legacy_background": "BACKGROUND_SUPPORTED_EFFECTIVE_MODEL",
            "legacy_conformal": "BACKGROUND_SUPPORTED_EFFECTIVE_MODEL",
            "legacy_hybrid": "BACKGROUND_SUPPORTED_EFFECTIVE_MODEL"
        }
        return registry.get(name, "PHENOMENOLOGICAL_ANSATZ")

    @staticmethod
    def get_formula_latex(name: str) -> str:
        registry = {
            "A": "g_{\\mu\\nu} = \\xi_\\mu \\xi_\\nu",
            "B": "g_{\\mu\\nu} = F_{\\mu\\alpha}F_{\\nu\\beta}g^{\\alpha\\beta}",
            "C": "g_{\\mu\\nu} = \\xi_\\mu \\xi_\\nu - F_{\\mu\\alpha}F_{\\nu\\beta}g^{\\alpha\\beta}",
            "D": "g_{\\mu\\nu} = \\eta_{ab} e^a_\\mu e^b_\\nu \\quad (e^a_\\mu \\text{ emergent from } \\xi, F)",
            "E": "g_{\\mu\\nu} = \\eta_{ab} (\\bar{e}^a_\\mu + \\Delta e^a_\\mu) (\\bar{e}^b_\\nu + \\Delta e^b_\\nu)"
        }
        return registry.get(name, "")

    @staticmethod
    def compute_candidate_metric(name: str, F: torch.Tensor, xi: torch.Tensor, g_inv: torch.Tensor, config: SimulationConfig) -> torch.Tensor:
        P = F.shape[0]
        device = F.device
        
        # Identity / Minkowski background
        if config.signature == "+---":
            eta_diag = torch.tensor([1.0, -1.0, -1.0, -1.0], device=device)
        else:
            eta_diag = torch.tensor([-1.0, 1.0, 1.0, 1.0], device=device)
        eta_batch = torch.diag(eta_diag).unsqueeze(0).repeat(P, 1, 1)
        
        xi_col = xi.reshape(P, 4, 1) if xi.shape[-1] != 1 else xi
        
        if name == "A":
            # Candidate A: rank-one condensate: g = xi xi^T
            return torch.bmm(xi_col, xi_col.transpose(1, 2))
            
        elif name == "B":
            # Candidate B: field-square: g = - F g_inv F^T
            return -torch.bmm(torch.bmm(F, g_inv), F.transpose(1, 2))
            
        elif name == "C":
            # Candidate C: mixed: g = xi xi^T - F g_inv F^T
            term1 = torch.bmm(xi_col, xi_col.transpose(1, 2))
            term2 = -torch.bmm(torch.bmm(F, g_inv), F.transpose(1, 2))
            return term1 + term2
            
        elif name == "D":
            # Candidate D: tetrad emergent frame
            # e^0_mu = xi_mu
            # e^1_mu = F_mu_nu xi^nu = F_mu_nu g_inv^nu_alpha xi_alpha
            # e^2_mu = *F_mu_nu xi^nu = 1/2 epsilon_mu_nu_alpha_beta F^alpha_beta xi^nu
            # e^3_mu = F_mu_alpha F^alpha_nu xi^nu
            # g_munu = eta_ab e^a_mu e^b_nu
            
            # e0
            e0 = xi_col.squeeze(-1) # P x 4
            
            # e1
            xi_raised = torch.bmm(g_inv, xi_col).squeeze(-1) # P x 4
            e1 = torch.bmm(F, xi_raised.unsqueeze(-1)).squeeze(-1) # P x 4
            
            # e2: Dual tensor *F
            # Epsilon tensor: in flat space, epsilon_0123 = 1
            # We construct *F_mu_nu
            F_raised = torch.bmm(torch.bmm(g_inv, F), g_inv)
            # Covariant dual: *F_ab = 1/2 * e_abcd * F^cd
            # We can approximate this on the flat signature coordinates:
            epsilon = torch.zeros(4, 4, 4, 4, device=device)
            # Levi-Civita symbol
            for i in range(4):
                for j in range(4):
                    for k in range(4):
                        for l in range(4):
                            if len({i,j,k,l}) == 4:
                                # Count inversions
                                arr = [i, j, k, l]
                                inv = 0
                                for x in range(4):
                                    for y in range(x+1, 4):
                                        if arr[x] > arr[y]:
                                            inv += 1
                                epsilon[i, j, k, l] = 1.0 if inv % 2 == 0 else -1.0
                                
            # *F_ab = 1/2 * sum_cd (epsilon_abcd * F^cd)
            star_F = torch.zeros(P, 4, 4, device=device)
            for a in range(4):
                for b in range(4):
                    for c in range(4):
                        for d in range(4):
                            star_F[:, a, b] += 0.5 * epsilon[a, b, c, d] * F_raised[:, c, d]
                            
            e2 = torch.bmm(star_F, xi_raised.unsqueeze(-1)).squeeze(-1)
            
            # e3 = F^2 xi
            e3 = torch.bmm(F, torch.bmm(F, xi_raised.unsqueeze(-1))).squeeze(-1)
            
            # Normalize to avoid numerical scaling blowup
            def norm_vec(v):
                n = torch.sqrt(torch.sum(v**2, dim=1, keepdim=True) + 1e-8)
                return v / n
                
            e0_n = e0
            e1_n = norm_vec(e1)
            e2_n = norm_vec(e2)
            e3_n = norm_vec(e3)
            
            # g_munu = eta_ab e^a_mu e^b_nu
            # = e0_mu e0_nu - e1_mu e1_nu - e2_mu e2_nu - e3_mu e3_nu (if signature +---)
            g_out = torch.zeros(P, 4, 4, device=device)
            for a in range(4):
                ea = [e0_n, e1_n, e2_n, e3_n][a].unsqueeze(-1)
                g_out += eta_diag[a] * torch.bmm(ea, ea.transpose(1, 2))
            return g_out
            
            # Alternatively, check Candidate E: background tetrad support
        elif name == "E":
            # e_a = Minkowski frame (identity matrix) + delta e_a (emergent tetrad)
            g_D = MetricConstructionRegistry.compute_candidate_metric("D", F, xi, g_inv, config)
            # Add explicit background support
            return 0.5 * eta_batch + 0.5 * g_D
            
        else:
            raise ValueError(f"Unknown Candidate Metric: {name}")
