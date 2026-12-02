import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from event_balance import Body, check_event_balance, composite_body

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


    def test_composite_body_includes_intrinsic_inertias(self):
        bar_I = 3.2 * 1.7**2 / 12
        incoming = [
            Body(3.2, [0, 0], [0, 0], inertia=bar_I, spin=0),
            Body(0.65, [-0.51, 0], [0, 2.3], inertia=0.02, spin=0),
            Body(1.1, [0.32, 0], [0, -1.6], inertia=0.02, spin=0),
        ]
        comp = composite_body(incoming)
        self.assertAlmostEqual(comp.mass, 4.95, places=12)
        self.assertAlmostEqual(comp.inertia, 1.092286767677, places=12)
        self.assertAlmostEqual(comp.spin, -1.212641738826, places=12)
        loss = (0.5 * (0.65 * 2.3**2 + 1.1 * 1.6**2)
                - 0.5 * comp.mass * (comp.velocity[0]**2 + comp.velocity[1]**2)
                - 0.5 * comp.inertia * comp.spin**2)
        self.assertAlmostEqual(loss, 2.317052726962, places=12)
        check_event_balance(
            incoming, [comp], tolerances=dict(mass=1e-12, linear=1e-12, angular=1e-12, kinetic=1e-12),
            mass_transfer=0, impulses=(), reference=[0, 0], couple_impulse=0,
            energy_transfers={"capture loss": -loss},
        )
        with self.assertRaises(ValueError):
            composite_body([])


if __name__ == "__main__":
    unittest.main()
