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

    def test_event_group_period_ambiguity(self):
        for t,y in [
            ([0,.5,1,1.25,1.5,1.5,1.5,1.75,2,2.5,3],
             [-1,0,1,-1,-1e-12,1e-12,.5,1,-1,0,1]),
            ([0,.5,1,1.1,1.2,1.2,1.8,1.8,2,2.2,2.5,3],
             [-1,0,1,-.5,-1e-12,1e-12,1e-12,-1e-12,1,-1,0,1])]:
            with self.assertRaisesRegex(ValueError,"ambiguous"):
                m.periods(t,y,event_tol=1e-10)
        np.testing.assert_equal(m.crossings([0,1,1,2,2,3],
            [-1,-1e-12,-1e-12,1e-12,1e-12,1],event_tol=1e-10),[1.5])

    def test_hermite_consistency(self):
        for rate in ([0,-2,-4],[0,2000,4000]):
            with self.assertRaises(ValueError):
                m.mean_rate([0,1,2],[0,1,4],.25,2,rate)
        with self.assertRaises(ValueError):
            m.mean_rate([0,1,2,3],[2,0,0,2],1.25,2,[3,1,-1,-3])
        self.assertAlmostEqual(m.mean_rate([0,1,2],[0,-1e-22,1],.2,2,[0,1e-22,1]),1/1.8)

    def test_mat_aliases(self):
        from unittest.mock import patch
        data=dict(Aclass=np.array([list(s.ljust(12)) for s in ("Atrajectory","1.1","binTrans")]),
                  name=np.array([list(s) for s in ("time","plus","back","miss")]).T,
                  dataInfo=np.array([[0,0,0,1],[1,1,-1,1]]),data_2=np.array([[0.,1.,1.,2.]]))
        with patch.object(m,"loadmat",return_value=data):
            r=m.Run(__file__)
            np.testing.assert_equal(r["plus"],r.t)
            np.testing.assert_equal(r["back"],-r.t)
            with self.assertRaises(ValueError):
                r["miss"]
            for name in data:
                with patch.object(m,"loadmat",return_value={k:v for k,v in data.items() if k!=name}):
                    with self.assertRaises(ValueError):
                        m.Run(__file__)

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
