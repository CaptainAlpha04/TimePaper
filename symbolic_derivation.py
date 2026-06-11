import os
import sympy as sp
from theory import TheoryConfig


class ActionBuilder:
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

        # 2. Kinetic Term: L_kin = -a/4 * F_mu_nu * F^mu_nu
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

        # 3. Potential Term: L_pot = -lambda_pot/4 * (g^mu_nu xi_mu xi_nu - v_vev^2)^2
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


class SymbolicDeriver:
    @staticmethod
    def derive_all(output_file: str = "symbolic_equations_full.txt") -> dict:
        lagrangian_dict = ActionBuilder.build_lagrangian()
        coords = lagrangian_dict["coords"]
        xi = lagrangian_dict["xi"]
        g = lagrangian_dict["g"]
        g_inv = lagrangian_dict["g_inv"]
        L_total = lagrangian_dict["L_total"]

        # Derive Euler-Lagrange equations for xi_mu
        xi_el_eqs = []
        for i in range(4):
            term1 = L_total.diff(xi[i])
            term2 = 0
            for j in range(4):
                deriv = sp.diff(xi[i], coords[j])
                dL_dderiv = L_total.diff(deriv)
                term2 += sp.diff(dL_dderiv, coords[j])
            xi_el_eqs.append(term1 - term2)

        # Derive Stress-Energy tensor (metric variation of kinetic + potential)
        L_matter = lagrangian_dict["L_kinetic"] + lagrangian_dict["L_potential"]
        T_munu = sp.zeros(4, 4)
        for mu in range(4):
            for nu in range(4):
                dL_dg_inv = L_matter.diff(g_inv[mu, nu])
                T_munu[mu, nu] = -2 * dL_dg_inv + g[mu, nu] * L_matter

        # Write full equations to appendix file
        os.makedirs(
            os.path.dirname(output_file) if os.path.dirname(output_file) else ".",
            exist_ok=True,
        )
        with open(output_file, "w", encoding="utf-8") as f:
            f.write(
                "========================================================================\n"
            )
            f.write(
                "        APPENDIX: COMPONENT-LEVEL SYMBOLIC EQUATIONS OF MOTION          \n"
            )
            f.write(
                "========================================================================\n\n"
            )

            f.write("--- 1. Lagrangian Densities ---\n")
            f.write(f"L_kinetic:\n  {lagrangian_dict['L_kinetic']}\n\n")
            f.write(f"L_potential:\n  {lagrangian_dict['L_potential']}\n\n")
            f.write(f"L_constraint:\n  {lagrangian_dict['L_constraint']}\n\n")
            f.write(f"L_total:\n  {L_total}\n\n")

            f.write("--- 2. Euler-Lagrange Equations for xi_mu ---\n")
            for idx, eq in enumerate(xi_el_eqs):
                f.write(f"Component {idx} (E_xi_{idx} = 0):\n  {eq}\n\n")

            f.write("--- 3. Stress-Energy Tensor T_mu_nu ---\n")
            for i in range(4):
                for j in range(4):
                    f.write(f"T_{i}{j}:\n  {T_munu[i, j]}\n\n")

        return {
            "lagrangian": lagrangian_dict,
            "xi_el_eqs": xi_el_eqs,
            "T_munu": T_munu,
            "compact_formulas": {
                "xi_el": "a * \\nabla_\\nu F^{\\nu\\mu} - \\lambda_{pot} * (X - v_{vev}^2) * \\xi^\\mu + F_{constraint}^\\mu = 0",
                "T_munu": "T_{\\mu\\nu} = a * (F_{\\mu\\alpha} F_\\nu^\\alpha - 1/4 * g_{\\mu\\nu} F_{\\alpha\\beta} F^{\\alpha\\beta}) + g_{\\mu\\nu} V(X) - 2 V'(X) \\xi_\\mu \\xi_\\nu",
                "V_pot": "V(X) = \\lambda_{pot}/4 * (X - v_{vev}^2)^2",
            },
        }
