import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from event_balance import Body, check_event_balance

EXACT = dict(mass=0, linear=0, angular=0, kinetic=0)


class EventBalanceTests(unittest.TestCase):
    def test_plastic_capture(self):
        result = check_event_balance(
            [Body(2, 0, 3), Body(1, 0, 0)], [Body(3, 0, 2)],
            tolerances=EXACT, mass_transfer=0, impulses=(), reference=0,
            couple_impulse=0, energy_transfers={"capture loss": -3},
        )
        self.assertEqual(result, dict(mass=0, linear=(0, 0), angular=0, kinetic=0))

    def test_equal_mass_elastic_pair(self):
        result = check_event_balance(
            [Body(2, 0, 3), Body(2, 0, 0)], [Body(2, 0, 0), Body(2, 0, 3)],
            tolerances=dict(linear=0, kinetic=0), impulses=(), energy_transfers={},
        )
        self.assertEqual(result, dict(mass=None, linear=(0, 0), angular=None, kinetic=0))

    def test_fixed_pivot_capture(self):
        pre = [Body(2, [1, 0], [0, 3], inertia=2)]
        post = [Body(2, [1, 0], [0, 1.5], inertia=2, spin=1.5)]
        declared = dict(tolerances=EXACT, mass_transfer=0, reference=[0, 0],
                        couple_impulse=0, energy_transfers={"capture loss": -4.5})
        check_event_balance(pre, post, impulses=[([0, 0], [0, -3])], **declared)
        with self.assertRaisesRegex(ValueError, "linear residual"):
            check_event_balance(pre, post, impulses=(), **declared)
        with self.assertRaisesRegex(ValueError, "angular residual"):
            check_event_balance(pre, post, impulses=[([1, 0], [0, -3])], **declared)

    def test_undeclared_energy_gain(self):
        pre, post = [Body(1, 0, 0)], [Body(1, 0, 2)]
        with self.assertRaisesRegex(ValueError, "kinetic balance is missing"):
            check_event_balance(pre, post, tolerances={"kinetic": 0})
        with self.assertRaisesRegex(ValueError, "kinetic residual 2.0"):
            check_event_balance(pre, post, tolerances={"kinetic": 0}, energy_transfers={})
        check_event_balance(pre, post, tolerances={"kinetic": 0}, energy_transfers={"work": 2})

    def test_nonfinite_and_unknown_balance_fail(self):
        state = [Body(1, 0, 0)]
        with self.assertRaisesRegex(ValueError, "mass residual"):
            check_event_balance(state, state, tolerances={"mass": 0}, mass_transfer=float("nan"))
        with self.assertRaisesRegex(ValueError, "Unknown"):
            check_event_balance(state, state, tolerances={"energy": 0})


if __name__ == "__main__":
    unittest.main()
