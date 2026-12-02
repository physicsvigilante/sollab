"""Fast fail-closed self-tests and a native ignored-override probe."""
from pathlib import Path
from shutil import copyfile
import runpy
from subprocess import CalledProcessError, CompletedProcess, run
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

import numpy as np

from verify_controls import ModelExecutionException, ModelicaSystemError, require_initial_refusal

from native_toolchain import environment, require_effective_overrides, require_overrides_applied
from sollab_analysis import open_model
from trajectory_checks import require_coverage

BATCH2 = Path(__file__).resolve().parents[1] / "mech2-practice-2" / "verify_batch2.py"
check_live_cut_loss_power = runpy.run_path(str(BATCH2))["check_live_cut_loss_power"]
B0 = BATCH2.parents[1] / "transitions-b" / "verify_b0.py"
simulate_b0 = runpy.run_path(str(B0))["simulate"]
CROPPED_COAST = Path(__file__).with_name("b0_coast_cropped.mat")


def cropped_coast_control():
    with TemporaryDirectory(prefix="b0-cropped-") as scratch:
        root = Path(scratch)
        mat = root / "joined_p2.mat"
        model = Mock()
        model.getWorkDirectory.return_value = root

        def reply(*args, **kwargs):
            copyfile(CROPPED_COAST, mat)
            return CompletedProcess(args, 0, "The simulation finished successfully.", "")

        with patch("subprocess.run", side_effect=reply):
            simulate_b0(model, "RopeCaptureB0.JoinedCapture", mat, stop_time=3.0, step_size=0.01)



class FailurePaths(unittest.TestCase):
    def test_cropped_coast_rejects_successful_runtime(self):
        with self.assertRaisesRegex(AssertionError, "JoinedCapture: wrong final time"):
            cropped_coast_control()

    def test_coverage_rejects_missing_interval(self):
        with self.assertRaisesRegex(AssertionError, "incomplete time grid"):
            require_coverage(np.array([0.0, 0.01, 0.03]), 0.03, 0.01, "coast")
    def test_override_warnings_name_every_rejected_quantity(self):
        require_overrides_applied("The simulation finished successfully.")
        log = (
            "LOG_STDOUT | warning | It is NOT POSSIBLE to override the following quantity: derived\n"
            "LOG_STDOUT | warning | simulation_input_xml.c: override variable name not found in model: missing\n"
            "LOG_STDOUT | warning | Cannot override parameter spring.c\n"
            "LOG_SUCCESS | info | The simulation finished successfully."
        )
        with self.assertRaisesRegex(RuntimeError, r"override\(s\): derived; missing; spring\.c"):
            require_overrides_applied(log)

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


def native_override_control():
    """Exit 1 via the guard after a successful native run ignores a derived start."""
    with TemporaryDirectory(prefix="override-control-") as scratch:
        root = Path(scratch)
        source = root / "OverrideControl.mo"
        source.write_text(
            "model OverrideControl\n"
            "  parameter Real base = 2;\n"
            "  parameter Real derived = 2*base;\n"
            "  Real x(start=0,fixed=true);\n"
            "equation\n  der(x) = derived;\n"
            "end OverrideControl;\n",
            encoding="ascii",
        )
        with open_model("OverrideControl", [source], root) as model:
            build = Path(model.getWorkDirectory())
            mat = build / "probe.mat"
            proc = run(
                [build / "OverrideControl.exe", "-override=derived=99", "-stopTime=0.1", f"-r={mat}"],
                cwd=build, env=environment(), capture_output=True, text=True, check=True,
            )
            log = proc.stdout + proc.stderr
            if "The simulation finished successfully." not in log:
                raise RuntimeError(log)
            print(log, flush=True)
            require_effective_overrides(mat, {"derived": 4})
            try:
                require_effective_overrides(mat, {"derived": 99})
            except ValueError as exc:
                if "Effective override 'derived': requested 99.0" not in str(exc):
                    raise
                print(exc, flush=True)
            else:
                raise AssertionError("The effective-value check accepted the ignored override")
            require_overrides_applied(log)
    raise AssertionError("The native override control unexpectedly succeeded")


if __name__ == "__main__":
    if sys.argv[1:] == ["--native-override"]:
        native_override_control()
    if sys.argv[1:] == ["--cropped-coast"]:
        cropped_coast_control()
        sys.exit(0)
    unittest.main()
