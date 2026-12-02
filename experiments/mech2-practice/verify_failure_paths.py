"""Fast self-test for the two survey false-success paths."""
from pathlib import Path
import runpy
from subprocess import CalledProcessError
import unittest
from unittest.mock import Mock

from verify_controls import ModelExecutionException, ModelicaSystemError, require_initial_refusal

BATCH2 = Path(__file__).resolve().parents[1] / "mech2-practice-2" / "verify_batch2.py"
check_live_cut_loss_power = runpy.run_path(str(BATCH2))["check_live_cut_loss_power"]


class FailurePaths(unittest.TestCase):
    def test_refusal_rejects_unexpected_success(self):
        for diagnostic in (
            "PlanarRope: initial rope tension is non-positive (slack at t=0)",
            "Initial static rolling friction exceeded",
        ):
            with self.subTest(diagnostic=diagnostic):
                model = Mock()
                model.simulate.return_value = None
                with self.assertRaisesRegex(AssertionError, "unexpectedly succeeded"):
                    require_initial_refusal(model, Path("unused.mat"), diagnostic)

    def test_refusal_rejects_wrong_native_diagnostic(self):
        process_error = CalledProcessError(1, ["simulation"], output="unrelated runtime failure")
        execution_error = ModelExecutionException("executable failed")
        execution_error.__cause__ = process_error
        simulation_error = ModelicaSystemError("cannot execute model")
        simulation_error.__cause__ = execution_error
        model = Mock()
        model.simulate.side_effect = simulation_error
        with self.assertRaisesRegex(AssertionError, "Expected initialization refusal"):
            require_initial_refusal(model, Path("unused.mat"), "Initial static rolling friction exceeded")

    def test_live_cut_rejects_corrupt_loss_power(self):
        check_live_cut_loss_power(0.0)
        with self.assertRaisesRegex(AssertionError, "lossPower exceeded.*1 W"):
            check_live_cut_loss_power(1.0)


if __name__ == "__main__":
    unittest.main()
