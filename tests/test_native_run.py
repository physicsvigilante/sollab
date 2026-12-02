import sys
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from native_run import bracket, extract_stop_reason, is_stable, is_unstable, locate, spectral_point


class NativeRunTests(unittest.TestCase):
    def test_extract_stop_reason_variants(self):
        self.assertEqual(extract_stop_reason("LOG_SUCCESS | info | The simulation finished successfully."),
                         (None, None, False))
        init_log = (
            "LOG_STDOUT | info | Simulation call terminate() at initialization (time 0.000000)\n"
            "|          | |    | Message : Sticking refused: inspect N"
        )
        self.assertEqual(extract_stop_reason(init_log), ("Sticking refused: inspect N", 0.0, True))
        event_log = (
            "LOG_STDOUT | info | Simulation call terminate() at time 0.454545\n"
            "|          | |    | Message : Peg string reached zero tension"
        )
        self.assertEqual(extract_stop_reason(event_log), ("Peg string reached zero tension", 0.454545, False))

    def test_bracket_accepts_opposite_regimes_and_rejects_bad_bounds_or_sides(self):
        def fake(x):
            return SimpleNamespace(stop_reason=None if x < 1.0 else "refused")

        lo, hi, width = bracket(fake, 0.99, 1.01,
                                expect_low=lambda r: r.stop_reason is None,
                                expect_high=lambda r: r.stop_reason == "refused")
        self.assertIsNone(lo.stop_reason)
        self.assertEqual(hi.stop_reason, "refused")
        self.assertAlmostEqual(width, 0.02)

        with self.assertRaises(ValueError):
            bracket(fake, 1.01, 0.99, expect_low=lambda r: True, expect_high=lambda r: True)
        with self.assertRaisesRegex(AssertionError, "Upper flank"):
            bracket(fake, 0.90, 0.95,
                    expect_low=lambda r: r.stop_reason is None,
                    expect_high=lambda r: r.stop_reason == "refused")

    def test_locate_bisection_and_failure_modes(self):
        target = 1.23456
        calls = []

        def fake(x):
            calls.append(x)
            return SimpleNamespace(stop_reason=None if x < target else "refused", x=x)

        res = locate(fake, 0.0, 2.0,
                     expect_low=lambda r: r.stop_reason is None,
                     expect_high=lambda r: r.stop_reason == "refused",
                     tol=1e-4)
        self.assertLessEqual(res.width, 1e-4)
        self.assertTrue(res.low <= target <= res.high)
        self.assertAlmostEqual(res.midpoint, target, delta=1e-4)
        # ceil(log2(2.0 / 1e-4)) = 15 bisection steps + 2 initial flanks = 17 runs
        self.assertEqual(res.runs, 17)
        self.assertEqual(len(calls), 17)
        self.assertIsNone(res.low_result.stop_reason)
        self.assertEqual(res.high_result.stop_reason, "refused")

        # Initial bracket already tighter than tol => 2 runs
        tight = locate(fake, 1.2345, 1.2346,
                       expect_low=lambda r: r.stop_reason is None,
                       expect_high=lambda r: r.stop_reason == "refused",
                       tol=1e-3)
        self.assertEqual(tight.runs, 2)

        with self.assertRaises(ValueError):
            locate(fake, 0.0, 2.0, expect_low=lambda r: True, expect_high=lambda r: True, tol=0.0)
        with self.assertRaises(RuntimeError):
            locate(fake, 0.0, 2.0,
                   expect_low=lambda r: r.stop_reason is None,
                   expect_high=lambda r: r.stop_reason == "refused",
                   tol=1e-6, max_iter=3)
        # Ambiguous (both True) and unclassified (both False) midpoints fail closed
        with self.assertRaisesRegex(AssertionError, "unclassified/ambiguous"):
            locate(lambda x: SimpleNamespace(v=x), 0.0, 2.0,
                   expect_low=lambda r: r.v < 0.5, expect_high=lambda r: r.v > 1.5, tol=1e-3)
        with self.assertRaisesRegex(AssertionError, "unclassified/ambiguous"):
            locate(lambda x: SimpleNamespace(v=x), 0.0, 2.0,
                   expect_low=lambda r: r.v <= 1.5, expect_high=lambda r: r.v >= 0.5, tol=1e-3)

    def test_spectral_point_and_locate_stability_onset(self):
        # Synthetic A(p) = diag(0 [neutral mode], [[p - 0.3, -4], [4, p - 0.3]])
        def fake_op(model, params, **kwargs):
            p = params["p"]
            A = np.array([[0.0, 0.0, 0.0], [0.0, p - 0.3, -4.0], [0.0, 4.0, p - 0.3]])
            return SimpleNamespace(A=A, states=["neutral", "x", "v"])

        with patch("sollab_analysis.operating_point", side_effect=fake_op):
            loc = locate(
                lambda p: spectral_point(None, {"p": p}),
                0.0, 1.0,
                expect_low=is_stable(),
                expect_high=is_unstable(),
                tol=1e-5,
            )
        self.assertLessEqual(loc.width, 1e-5)
        self.assertTrue(loc.low <= 0.3 <= loc.high)
        self.assertLess(loc.low_result.max_real, 0.0)
        self.assertGreater(loc.high_result.max_real, 0.0)

        # Pure zero spectrum refuses stability classification
        with patch("sollab_analysis.operating_point",
                   return_value=SimpleNamespace(A=np.zeros((1, 1)), states=["z"])):
            with self.assertRaisesRegex(ValueError, "No non-zero eigenvalues"):
                spectral_point(None, {})


if __name__ == "__main__":
    unittest.main()
