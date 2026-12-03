import sys
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from sollab_analysis import spectrum


def free_free_chain(n, k_over_m):
    """First-order state matrix of an unconstrained n-mass chain (one rigid-body Jordan block)."""
    lap = np.zeros((n, n))
    for i in range(n - 1):
        lap[i, i] += 1; lap[i + 1, i + 1] += 1; lap[i, i + 1] -= 1; lap[i + 1, i] -= 1
    a = np.zeros((2 * n, 2 * n))
    a[:n, n:] = np.eye(n)
    a[n:, :n] = -k_over_m * lap
    states = [f"s{i}" for i in range(n)] + [f"v{i}" for i in range(n)]
    return SimpleNamespace(A=a, states=states)


class SpectrumTests(unittest.TestCase):
    def test_stiff_chain_with_rigid_mode_passes_scaled_residual_check(self):
        # ||A|| ~ 1e8, as in a 32-cell acoustic column; the unscaled atol used to reject the zero mode.
        op = free_free_chain(32, 0.25e8)
        spec = spectrum(op, zero_tol=1e-2)
        self.assertEqual(sum(row["zero"] for row in spec.table), 2)
        omegas = sorted(row["omega"] for row in spec.table if not row["zero"])
        expected = sorted(2 * np.sqrt(0.25e8) * abs(np.sin(np.pi * j / (2 * 32))) for j in range(1, 32) for _ in (0, 1))
        np.testing.assert_allclose(omegas, expected, rtol=1e-9)


if __name__ == "__main__":
    unittest.main()
