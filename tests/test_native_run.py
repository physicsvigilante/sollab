import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from native_run import (
    NativeBuild,
    bracket,
    build_models,
    extract_stop_reason,
    is_stable,
    is_unstable,
    locate,
    spectral_point,
)
from sollab_analysis import mode_shape, operating_point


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
        # Synthetic A(p) = diag(0 [declared cyclic mode], [[p - 0.3, -4], [4, p - 0.3]])
        def fake_op(model, params, **kwargs):
            p = params["p"]
            A = np.array([[0.0, 0.0, 0.0], [0.0, p - 0.3, -4.0], [0.0, 4.0, p - 0.3]])
            return SimpleNamespace(A=A, states=["theta", "x", "v"])

        with patch("sollab_analysis.operating_point", side_effect=fake_op):
            loc = locate(
                lambda p: spectral_point(None, {"p": p}, neutral=("theta",), neutral_count=1),
                0.0, 1.0,
                expect_low=is_stable(),
                expect_high=is_unstable(),
                tol=1e-5,
            )
            # Declared neutral direction is recorded with reason; undeclared or wrong count marks indeterminate
            self.assertEqual(len(loc.low_result.excluded), 1)
            self.assertEqual(loc.low_result.excluded[0]["dominant"], "theta")
            pt_undecl = spectral_point(None, {"p": 0.1})
            self.assertTrue(pt_undecl.indeterminate)
            with self.assertRaisesRegex(ValueError, "Indeterminate"):
                is_stable()(pt_undecl)
            pt_bad_cnt = spectral_point(None, {"p": 0.1}, neutral=("theta",), neutral_count=2)
            self.assertTrue(pt_bad_cnt.indeterminate)
            with self.assertRaisesRegex(ValueError, "Indeterminate"):
                is_stable()(pt_bad_cnt)
        self.assertLessEqual(loc.width, 1e-5)
        self.assertTrue(loc.low <= 0.3 <= loc.high)
        self.assertLess(loc.low_result.max_real, 0.0)
        self.assertGreater(loc.high_result.max_real, 0.0)

        # Pure zero spectrum refuses stability classification
        with patch("sollab_analysis.operating_point",
                   return_value=SimpleNamespace(A=np.zeros((1, 1)), states=["z"])):
            with self.assertRaisesRegex(ValueError, "No non-zero eigenvalues"):
                spectral_point(None, {})

    def test_spectral_point_indeterminate_near_zero_and_real_crossing(self):
        # A = diag(-1, +5e-9): undeclared near-zero mode must NOT report stable
        with patch("sollab_analysis.operating_point",
                   return_value=SimpleNamespace(A=np.diag([-1.0, 5e-9]), states=["x", "y"])):
            pt = spectral_point(None, {})
            self.assertTrue(pt.indeterminate)
            self.assertTrue(np.isnan(pt.max_real))
            self.assertEqual(len(pt.spectrum.values), 2)
            with self.assertRaisesRegex(ValueError, "Indeterminate"):
                is_stable()(pt)
            with self.assertRaisesRegex(ValueError, "Indeterminate"):
                is_unstable()(pt)

        # locate across diag(-1, p) on [-1e-7, 1e-7] must either enclose 0 or refuse with "Indeterminate band"
        def fake_real(model, params, **kwargs):
            return SimpleNamespace(A=np.diag([-1.0, params["p"]]), states=["x", "y"])

        with patch("sollab_analysis.operating_point", side_effect=fake_real):
            with self.assertRaisesRegex(ValueError, "Indeterminate band"):
                locate(
                    lambda p: spectral_point(None, {"p": p}),
                    -1e-7, 1e-7,
                    expect_low=is_stable(),
                    expect_high=is_unstable(),
                    tol=1e-9,
                )
            with self.assertRaisesRegex(ValueError, "Indeterminate band"):
                locate(
                    lambda p: spectral_point(None, {"p": p}),
                    -1e-7, 1.3e-7,
                    expect_low=is_stable(),
                    expect_high=is_unstable(),
                    tol=1e-9,
                )
            # Coarse tolerance that stops outside [-1e-8, 1e-8] encloses 0 cleanly
            coarse = locate(
                lambda p: spectral_point(None, {"p": p}),
                -1e-7, 1.3e-7,
                expect_low=is_stable(),
                expect_high=is_unstable(),
                tol=6e-8,
            )
            self.assertTrue(coarse.low < 0.0 < coarse.high)

    def test_build_models_deletes_stale_artifacts_and_refuses_empty_result(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            out = Path(tmpdir)
            for suffix in (".exe", "_init.xml", "_info.json"):
                (out / f"Foo{suffix}").write_text("stale", encoding="utf8")

            # Mock omc returning rc=0 with empty buildModel result {"", ""}
            fake_proc = SimpleNamespace(returncode=0, stdout='{"", ""}\n""\n', stderr="")
            with patch("native_run.subprocess.run", return_value=fake_proc):
                with self.assertRaisesRegex(AssertionError, "empty result"):
                    build_models("Foo", [], out=out)
            self.assertFalse((out / "Foo.exe").exists())

            # Even if a mocked process rewrites Foo.exe while returning empty strings, refuse
            def rewrite_and_empty(*args, **kwargs):
                for suffix in (".exe", "_init.xml", "_info.json"):
                    (out / f"Foo{suffix}").write_text("fake", encoding="utf8")
                return fake_proc

            with patch("native_run.subprocess.run", side_effect=rewrite_and_empty):
                with self.assertRaisesRegex(AssertionError, "empty result"):
                    build_models("Foo", [], out=out)

    def test_allow_fail_validates_successful_runs_and_bracket_exclusivity(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            out = Path(tmpdir)
            (out / "Demo.exe").write_text("", encoding="utf8")
            # Stale mat/log must be deleted before running; zero-exit success with no MAT must fail
            (out / "probe.mat").write_text("stale", encoding="utf8")
            (out / "probe.log").write_text("stale", encoding="utf8")
            build = NativeBuild(out, {}, ["Demo"], stop=1.0, step=0.1)
            ok_no_mat = SimpleNamespace(
                returncode=0,
                stdout="LOG_SUCCESS | info | The simulation finished successfully.\n",
                stderr="",
            )
            with patch("native_run.subprocess.run", return_value=ok_no_mat):
                with self.assertRaisesRegex(AssertionError, "missing result file"):
                    build.run("probe", allow_fail=True)
            self.assertFalse((out / "probe.mat").exists())

        # Endpoint satisfying both predicates must be rejected by bracket
        with self.assertRaisesRegex(AssertionError, "exclusive regime check"):
            bracket(
                lambda x: SimpleNamespace(v=x),
                0.0, 2.0,
                expect_low=lambda r: r.v <= 1.0,
                expect_high=lambda r: r.v >= 0.0,
            )

    def test_mode_shape_displacement_only_and_operating_point_baseline_reset(self):
        # Mixed (s, v) eigenvector where |v| >> |s| (high frequency omega=1e13): displacement coords must still resolve
        op = SimpleNamespace(states=["m1.s", "m2.s", "m1.v", "m2.v"])
        mode = np.array([1e-13 + 0j, 2e-13 + 0j, 1.0j, 2.0j])
        shape = mode_shape(op, mode, ["m1.s", "m2.s"], "m1.s")
        np.testing.assert_allclose(shape.real, [1.0, 2.0], atol=1e-12)

        # operating_point resets prior overrides back to open_model baseline on every call
        with tempfile.TemporaryDirectory() as tmpdir:
            class FakeModel:
                def __init__(self):
                    self._params = {"a": "1.0", "b": "2.0"}
                    self._override_variables = {}
                    self._sollab_baseline = dict(self._params)
                    self.seen = []

                def getWorkDirectory(self):
                    return Path(tmpdir)

                def setParameters(self, **kw):
                    for k, v in kw.items():
                        self._params[k] = str(v)
                        self._override_variables[k] = str(v)

                def linearize(self, lintime=0, simargs=None):
                    self.seen.append((dict(self._params), dict(self._override_variables)))
                    return SimpleNamespace(
                        A=np.array([[-1.0]]), B=np.zeros((1, 0)), C=np.zeros((0, 1)), D=np.zeros((0, 0)),
                        stateVars=["x"], inputVars=[], outputVars=[], x0=np.array([0.0]),
                    )

                def getSolutions(self, names=None, resultfile=None):
                    if names is None:
                        return ["time", "x"]
                    return np.zeros((len(names), 1))

            fm = FakeModel()
            operating_point(fm, {"a": 9.0}, log_check=False)
            operating_point(fm, {"b": 7.0}, log_check=False)
            self.assertEqual(fm.seen[0], ({"a": "9.0", "b": "2.0"}, {"a": "9.0"}))
            self.assertEqual(fm.seen[1], ({"a": "1.0", "b": "7.0"}, {"b": "7.0"}))


if __name__ == "__main__":
    unittest.main()
