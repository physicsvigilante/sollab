"""Pure scalar measurement contracts, independent of a viewer installation."""
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import sollab_measure as m


class MeasureTests(unittest.TestCase):
    def test_phase_and_weighting(self):
        t = np.linspace(0, 6*np.pi, 601)
        y = 2 + 3*np.sin(t) - 0.4*np.cos(2*t)
        fit = m.fit(t, y, 1, order=2, floor=0.5)
        np.testing.assert_allclose(fit["coeff"], [-3j, -0.4], atol=1e-13)
        self.assertAlmostEqual(fit["phase"][0], -np.pi/2)
        self.assertIsNone(fit["phase"][1])
        self.assertLess(fit["residual"], 1e-13)
        self.assertAlmostEqual(abs(m.fit(t, y, 1)["coeff"][0]), 3)
        with self.assertRaises(ValueError):
            m.fit(t[::10], y[::10], 1)

    def test_events(self):
        t = [0, 1, 1, 2, 3]
        y = [-2, -1, 1, -1, 1]
        self.assertEqual(m.extrema(t, y, end=1)["max"], -1)
        self.assertEqual(m.extrema(t, y, start=1)["max"], 1)
        self.assertEqual(m.jumps(t, y), [dict(time=1, before=-1, after=1)])
        np.testing.assert_equal(m.crossings(t, y), [2.5])
        with self.assertRaises(ValueError):
            m.mean_rate(t, y)
        np.testing.assert_equal(m.crossings(t, [-1, 0, 0, 1, 2]), [1])

    def test_rate_and_period(self):
        t = np.linspace(0, 8*np.pi, 1000)
        np.testing.assert_allclose(m.periods(t, np.sin(t), method="cubic"), 2*np.pi, atol=1e-9)
        self.assertAlmostEqual(m.mean_rate(t, -t**3, .1, 2.3, -3*t**2),
                               (.1**3-2.3**3)/2.2)
        for end in (True, np.inf, -1, 30):
            with self.assertRaises(ValueError):
                m.extrema(t, t, end=end)


if __name__ == "__main__":
    unittest.main()
