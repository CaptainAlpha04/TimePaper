import numpy as np
from theory import TheoryConfig, SimulationConfig


class NoGoAnalyzer:
    @staticmethod
    def get_nogo_theorem() -> str:
        return (
            "Theorem (Algebraic Obstruction to Emergence):\n"
            "A metric constructed algebraically only from a single covector xi_mu and its antisymmetric "
            "exterior derivative F_munu is not generically guaranteed to be full-rank Lorentzian. "
            "In the void limit F=0, any construction depending only on xi_mu xi_nu has rank <= 1. "
            "Therefore a field-only algebraic metric ansatz of this class fails unless additional independent "
            "frame fields, background structure, or derivative-generated independent directions are introduced."
        )


class AnalyticLimitAnalyzer:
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
    def run_all_limits(v=1.0, E=1.5, B=1.2) -> dict:
        results = {}

        # Define limits
        # Candidate A: rank-one condensate: g_munu = xi_mu xi_nu
        # Candidate B: field-square: g_munu = - F_mu_alpha g_inv_alpha_beta F_beta_nu
        # Candidate C: mixed: g_munu = xi_mu xi_nu - F_mu_alpha g_inv_alpha_beta F_beta_nu
        # Candidate D: emergent tetrad (e^a_mu): e^0 = xi, e^1 = F xi, e^2 = *F xi, e^3 = F^2 xi
        # Candidate E: background tetrad: e^a_mu = e_Minkowski + delta e^a_mu (adds eta)

        # 1. Void Limit: F = 0, xi = (v, 0, 0, 0)
        # Candidate A: g = diag(v^2, 0, 0, 0) -> rank 1
        # Candidate B: g = diag(0, 0, 0, 0) -> rank 0
        # Candidate C: g = diag(v^2, 0, 0, 0) -> rank 1
        # Candidate D: g = diag(v^2, 0, 0, 0) -> rank 1 (frame degenerates to rank 1)
        # Candidate E: g = diag(v^2+1, -1, -1, -1) -> rank 4, signature +---

        limits = ["void_limit", "condensate_only", "pure_electric", "pure_magnetic"]

        for lim in limits:
            results[lim] = {}

            if lim in ["void_limit", "condensate_only"]:
                # F = 0, xi = (v, 0, 0, 0)
                g_A = np.diag([v**2, 0, 0, 0])
                g_B = np.zeros((4, 4))
                g_C = np.diag([v**2, 0, 0, 0])
                g_D = np.diag([v**2, 0, 0, 0])
                g_E = np.diag([v**2 + 1, -1, -1, -1])
            elif lim == "pure_electric":
                # F_01 = E, xi = (v, 0, 0, 0)
                g_A = np.diag([v**2, 0, 0, 0])
                g_B = np.diag([E**2, -(E**2), 0, 0])
                g_C = np.diag([v**2 + E**2, -(E**2), 0, 0])
                g_D = np.diag(
                    [v**2 + E**2, -(E**2), 0, 0]
                )  # e^0, e^1 active, e^2, e^3 degenerate
                g_E = np.diag([v**2 + E**2 + 1, -(E**2) - 1, -1, -1])
            elif lim == "pure_magnetic":
                # F_23 = B, xi = (v, 0, 0, 0)
                g_A = np.diag([v**2, 0, 0, 0])
                g_B = np.diag([0, 0, -(B**2), -(B**2)])
                g_C = np.diag([v**2, 0, -(B**2), -(B**2)])
                g_D = np.diag(
                    [v**2, 0, -(B**2), -(B**2)]
                )  # e^0 active, e^1, e^2, e^3 degenerate (F xi = 0)
                g_E = np.diag([v**2 + 1, -1, -(B**2) - 1, -(B**2) - 1])

            for cand, mat in zip(["A", "B", "C", "D", "E"], [g_A, g_B, g_C, g_D, g_E]):
                rank, sig, eigs = AnalyticLimitAnalyzer.analyze_rank_and_signature(mat)
                results[lim][cand] = {
                    "rank": rank,
                    "signature": sig,
                    "eigenvalues": eigs,
                    "collapsed": rank < 4,
                    "notes": f"Candidate {cand} in {lim} has rank {rank}.",
                }

        return results
