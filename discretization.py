import torch
import numpy as np
from theory import SimulationConfig

class Grid3D:
    def __init__(self, config: SimulationConfig):
        self.grid_size = config.grid_size
        self.L = config.L
        self.device = torch.device(config.device)
        self.dx = (2.0 * self.L) / (self.grid_size - 1)
        
        lin = torch.linspace(-self.L, self.L, self.grid_size, device=self.device)
        self.z, self.y, self.x = torch.meshgrid(lin, lin, lin, indexing='ij')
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
