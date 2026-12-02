import sys
from pathlib import Path
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from native_run import bracket, extract_stop_reason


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


if __name__ == "__main__":
    unittest.main()
