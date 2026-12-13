# Brute-force stand-in for scipy.spatial.cKDTree (nearest neighbour only), used by the referee
# to avoid installing packages. Exact, just slower.
import numpy as np
class cKDTree:
    def __init__(self, B):
        self.B = np.asarray(B, float)
        self.b2 = (self.B ** 2).sum(1)
    def query(self, A):
        A = np.asarray(A, float)
        d2 = (A ** 2).sum(1)[:, None] - 2 * A @ self.B.T + self.b2[None, :]
        idx = d2.argmin(1)
        d = np.sqrt(np.maximum(d2[np.arange(len(A)), idx], 0.0))
        return d, idx
