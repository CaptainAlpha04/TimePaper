import torch
from dataclasses import dataclass, field


@dataclass
class TheoryConfig:
    theory_mode: (
        str  # "FIELD_ONLY_CONSTRAINED", "BACKGROUND_EFFECTIVE", "VACUUM_SUPPORTED"
    )
    metric_mode: str  # "DERIVED_FROM_ACTION", "CONSTRAINED_BY_LAGRANGE_MULTIPLIER", "PHENOMENOLOGICAL_ANSATZ", "BACKGROUND_SUPPORTED_EFFECTIVE_MODEL"
    signature: str  # "+---" or "-+++"
    include_background: bool
    include_einstein_hilbert: bool
    include_constraint: bool
    include_xi_potential: bool
    include_decoherence: bool
    constants: dict = field(
        default_factory=lambda: {
            "a": 1.0,  # xi kinetic parameter
            "lambda_pot": 0.5,  # potential coupling
            "v_vev": 1.0,  # potential VEV
            "beta_c": 1.0,  # constraint scaling
            "Mg": 1.0,  # Gravitational scale
        }
    )


@dataclass
class SimulationConfig:
    grid_size: int = 32
    L: float = 4.0
    device: str = "cuda" if torch.cuda.is_available() else "cpu"
    seed: int = 42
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
    boundary_type: str = "fixed"
    boundary_penalty: float = 200.0

    # Solver defaults
    solver_steps: int = 50
    solver_lr: float = 0.01
    theta: float = 0.3
    numerical_inverse_eps: float = 1e-5
    void_threshold: float = 0.1

    # Conformal parameters (legacy baseline comparison)
    a_conformal: float = 0.05
    b_conformal: float = 0.05

    # Decoherence parameters
    decoherence_steps: int = 50
    m_chi: float = 1.5
    gamma_fixed: float = 0.001
    gamma_sweep: list[float] = field(
        default_factory=lambda: [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1]
    )
