import math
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
    _check_witnesses,
    _unpack_visual_spec,
    bracket,
    build_models,
    extract_stop_reason,
    is_stable,
    is_unstable,
    locate,
    spectral_point,
)
from sollab_analysis import energy_ledger, export_energy_instance, mode_shape, open_model, operating_point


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

    def test_unpack_visual_spec_and_tuple_of_strings_in_build_models(self):
        self.assertEqual(_unpack_visual_spec(["a", "b"]), ({"a", "b"}, set()))
        self.assertEqual(_unpack_visual_spec(("a", "b")), ({"a", "b"}, set()))
        self.assertEqual(_unpack_visual_spec(("a",)), ({"a"}, set()))
        self.assertEqual(_unpack_visual_spec({"a", "b"}), ({"a", "b"}, set()))
        self.assertEqual(_unpack_visual_spec(({"a", "b"}, {"c"})), ({"a", "b"}, {"c"}))
        self.assertEqual(_unpack_visual_spec(({"a", "b"}, ())), ({"a", "b"}, set()))

        with self.assertRaises(TypeError):
            _unpack_visual_spec("a")
        with self.assertRaises(ValueError):
            _unpack_visual_spec(("a", {"b"}))
        with self.assertRaises(ValueError):
            _unpack_visual_spec([["a"], ["b"]])

        with tempfile.TemporaryDirectory() as tmpdir:
            out = Path(tmpdir)

            def fake_omc(*args, **kwargs):
                for suffix in (".exe", "_init.xml", "_info.json"):
                    (out / f"Vis{suffix}").write_text("ok", encoding="utf8")
                (out / "Vis_visual.xml").write_text(
                    "<visualization><shape><ident>vis.a</ident></shape><shape><ident>vis.b</ident></shape></visualization>",
                    encoding="utf8",
                )
                return SimpleNamespace(returncode=0, stdout='{"Vis", "Vis_init.xml"}\n""\n', stderr="")

            with patch("native_run.subprocess.run", side_effect=fake_omc):
                # 2-tuple of strings must be treated as two present idents, not (present="vis.a", absent="vis.b")
                build_models("Vis", [], out=out, visuals=("vis.a", "vis.b"))
                build_models("Vis", [], out=out, visuals=({"vis.a"}, {"vis.c"}))
                with self.assertRaisesRegex(AssertionError, "visual objects mismatch"):
                    build_models("Vis", [], out=out, visuals=({"vis.a"}, {"vis.b"}))

    def test_build_models_refuses_auto_generated_inner_world(self):
        # Mocked check for the exact OMC warning text
        with tempfile.TemporaryDirectory() as tmpdir:
            out = Path(tmpdir)
            warn_log = (
                '[Body.mo:6:3-6:53:writable] Warning: An inner declaration for outer component '
                'planarWorld could not be found and was automatically generated.\n'
                '{"Wrong", "Wrong_init.xml"}\n'
            )
            fake_proc = SimpleNamespace(returncode=0, stdout=warn_log, stderr="")
            with patch("native_run.subprocess.run", return_value=fake_proc):
                with self.assertRaisesRegex(RuntimeError, "auto-generated a missing inner component"):
                    build_models("Wrong", [], out=out)

        # Real OMC check: PlanarMechanics world misnamed as `world` instead of `planarWorld`
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            bad = tmp / "WrongWorldName.mo"
            bad.write_text(
                "model WrongWorldName\n"
                "  inner PlanarMechanics.PlanarWorld world(constantGravity = {0, -10});\n"
                "  PlanarMechanics.Parts.Body b(m = 1, I = 1,\n"
                "    r(start = {0, 0}, each fixed = true), v(start = {0, 0}, each fixed = true),\n"
                "    phi(start = 0, fixed = true), w(start = 0, fixed = true));\n"
                "end WrongWorldName;\n",
                encoding="utf8",
            )
            with self.assertRaisesRegex(RuntimeError, "planarWorld"):
                build_models("WrongWorldName", [bad], out=tmp / "out_bad", stop=0.1, intervals=10)

            good = tmp / "RightWorldName.mo"
            good.write_text(
                "model RightWorldName\n"
                "  inner PlanarMechanics.PlanarWorld planarWorld(constantGravity = {0, -10});\n"
                "  PlanarMechanics.Parts.Body b(m = 1, I = 1,\n"
                "    r(start = {0, 0}, each fixed = true), v(start = {0, 0}, each fixed = true),\n"
                "    phi(start = 0, fixed = true), w(start = 0, fixed = true));\n"
                "end RightWorldName;\n",
                encoding="utf8",
            )
            build = build_models("RightWorldName", [good], out=tmp / "out_good", stop=0.1, intervals=10)
            res = build.run("ok", observables=("planarWorld.g[2]",))
            self.assertAlmostEqual(float(res.data["planarWorld.g[2]"][0]), -10.0, places=12)

    def test_witness_catches_multibody_fixed_rotation_fold_and_passes_locked_revolute(self):
        # Unit validation of malformed witness specs
        with self.assertRaises(TypeError):
            _check_witnesses([("x", lambda p: (0.0, 1e-6))], {}, lambda k: np.array([0.0]), "bad")
        with self.assertRaises(TypeError):
            _check_witnesses({"x": lambda p: 0.0}, {}, lambda k: np.array([0.0]), "bad")
        with self.assertRaises(ValueError):
            _check_witnesses({"x": lambda p: (0.0, -1.0)}, {}, lambda k: np.array([0.0]), "bad")

        # Real OMC regression: MultiBody.Parts.FixedRotation folds `angle` at compile time on -override,
        # whereas locked MultiBody.Joints.Revolute + Rotational.Components.Fixed updates at runtime.
        theta_35 = math.radians(35.0)
        theta_50 = math.radians(50.0)
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            src = tmp / "FoldWitness.mo"
            src.write_text(
                "package FoldWitness\n"
                "  import MB = Modelica.Mechanics.MultiBody;\n"
                "  import Rot = Modelica.Mechanics.Rotational;\n"
                "  model FoldedFrame\n"
                f"    parameter Real theta = {theta_35:.17g};\n"
                "    inner MB.World world(gravityType = MB.Types.GravityTypes.NoGravity);\n"
                "    MB.Parts.FixedRotation rot(n = {0, 0, 1}, angle = 90.0 - theta * 180.0 / Modelica.Constants.pi);\n"
                "    MB.Parts.FixedTranslation rod(r = {1, 0, 0});\n"
                "    MB.Parts.PointMass pm(m = 1);\n"
                "  equation\n"
                "    connect(world.frame_b, rot.frame_a);\n"
                "    connect(rot.frame_b, rod.frame_a);\n"
                "    connect(rod.frame_b, pm.frame_a);\n"
                "  end FoldedFrame;\n"
                "  model LockedRevoluteFrame\n"
                f"    parameter Real theta = {theta_35:.17g};\n"
                "    inner MB.World world(gravityType = MB.Types.GravityTypes.NoGravity);\n"
                "    MB.Joints.Revolute rev(n = {0, 0, 1}, useAxisFlange = true);\n"
                "    Rot.Components.Fixed lock(phi0 = Modelica.Constants.pi / 2.0 - theta);\n"
                "    MB.Parts.FixedTranslation rod(r = {1, 0, 0});\n"
                "    MB.Parts.PointMass pm(m = 1);\n"
                "  equation\n"
                "    connect(world.frame_b, rev.frame_a);\n"
                "    connect(lock.flange, rev.axis);\n"
                "    connect(rev.frame_b, rod.frame_a);\n"
                "    connect(rod.frame_b, pm.frame_a);\n"
                "  end LockedRevoluteFrame;\n"
                "end FoldWitness;\n",
                encoding="utf8",
            )
            build = build_models(
                [("FoldWitness.FoldedFrame", "FoldedFrame"),
                 ("FoldWitness.LockedRevoluteFrame", "LockedRevoluteFrame")],
                [src],
                out=tmp / "out",
                stop=0.1,
                intervals=10,
            )
            tip_y_witness = {"rod.frame_b.r_0[2]": lambda p: (math.cos(p["theta"]), 1e-6)}
            tip_y_tuple_witness = {"rod.frame_b.r_0[2]": (lambda p: math.cos(p["theta"]), 1e-6)}

            # At build-time angle (35 deg) the folded model matches
            build.run("folded_35", model="FoldedFrame", params={"theta": theta_35}, witness=tip_y_witness)
            # On runtime override to 50 deg, theta updates but rod stays at 35 deg: witness MUST catch it
            with self.assertRaisesRegex(AssertionError, r"witness 'rod\.frame_b\.r_0\[2\]'"):
                build.run("folded_50", model="FoldedFrame", params={"theta": theta_50}, witness=tip_y_witness)

            # Locked Revolute + Rotational.Fixed updates at runtime and passes both witness forms
            r35 = build.run("locked_35", model="LockedRevoluteFrame", params={"theta": theta_35}, witness=tip_y_witness)
            r50 = build.run("locked_50", model="LockedRevoluteFrame", params={"theta": theta_50}, witness=tip_y_tuple_witness)
            self.assertAlmostEqual(float(r35.read("rod.frame_b.r_0[2]")[0]), math.cos(theta_35), places=9)
            self.assertAlmostEqual(float(r50.read("rod.frame_b.r_0[2]")[0]), math.cos(theta_50), places=9)

    def test_energy_ledger_transformer_closure_and_indefinite_refusal(self):
        source = Path(__file__).resolve().parents[1] / "experiments/electrical-regimes/CoupledCoils.mo"
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            build = build_models(("CoupledCoils",), [source], out=tmp, stop=0.1, intervals=1000)
            with open_model("CoupledCoils", [source], tmp / "omc") as model:
                instance = export_energy_instance(model, "CoupledCoils", tmp / "coils.instance.json")
            for coupling in (0.6, -0.6):
                with self.subTest(coupling=coupling):
                    run = build.run(f"coupling-{coupling}", params={"k": coupling})
                    ledger = energy_ledger(run.mat, instance, energy_tol=1e-6)
                    self.assertGreater(float(np.max(ledger.electrical)), 0.01)
                    self.assertLessEqual(float(np.max(np.abs(ledger.residual))), 1e-6)
            run = build.run("indefinite", params={"k": 1.1})
            with self.assertRaisesRegex(ValueError, "inductance matrix is not positive semidefinite"):
                energy_ledger(run.mat, instance, energy_tol=1e-6)

    def test_energy_ledger_rope_power_tol_optional_without_rope_and_required_with_rope(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            # 1. No-rope model: omitting rope_power_tol must succeed; negative rope_power_tol must fail
            no_rope_mo = tmp / "SimpleOsc.mo"
            no_rope_mo.write_text(
                "model SimpleOsc\n"
                "  Modelica.Mechanics.Translational.Components.Fixed wall(s0 = 0);\n"
                "  Modelica.Mechanics.Translational.Components.Spring sp(c = 10, s_rel0 = 0);\n"
                "  Modelica.Mechanics.Translational.Components.Mass m(m = 1, s(start = 0.2, fixed = true), v(start = 0, fixed = true));\n"
                "equation\n"
                "  connect(wall.flange, sp.flange_a);\n"
                "  connect(sp.flange_b, m.flange_a);\n"
                "end SimpleOsc;\n",
                encoding="utf8",
            )
            with open_model("SimpleOsc", [no_rope_mo], tmp / "osc_work") as mod_osc:
                inst_osc = export_energy_instance(mod_osc, "SimpleOsc", tmp / "osc.instance.json")
                mod_osc.setSimulationOptions(stopTime=0.5, stepSize=0.005, tolerance=1e-10)
                mod_osc.simulate(resultfile=str(tmp / "osc.mat"))
            ledger_osc = energy_ledger(tmp / "osc.mat", inst_osc, energy_tol=1e-7)
            self.assertLessEqual(float(np.max(np.abs(ledger_osc.residual))), 1e-7)
            self.assertEqual(ledger_osc.rope_peak_power, {})
            with self.assertRaisesRegex(ValueError, "rope power tolerance"):
                energy_ledger(tmp / "osc.mat", inst_osc, energy_tol=1e-7, rope_power_tol=-1.0)

            # 2. Model containing PlanarRope: omitting rope_power_tol must fail closed
            rope_mo = tmp / "TwoBlockRope.mo"
            rope_mo.write_text(
                "model TwoBlockRope\n"
                "  inner PlanarMechanics.PlanarWorld planarWorld(constantGravity = {0, -9.81});\n"
                "  PlanarMechanics.Parts.Fixed g1(r = {0, 0}, phi = 0);\n"
                "  PlanarMechanics.Parts.Fixed g2(r = {1, 0}, phi = 0);\n"
                "  PlanarMechanics.Joints.Prismatic rail1(r = {0, 1}, s(start = -0.5, fixed = true), v(start = 0, fixed = true));\n"
                "  PlanarMechanics.Joints.Prismatic rail2(r = {0, 1}, s(start = -0.5, fixed = true), v(start = 0, fixed = false));\n"
                "  PlanarMechanics.Parts.Body b1(m = 2, I = 1);\n"
                "  PlanarMechanics.Parts.Body b2(m = 1, I = 1);\n"
                "  PlanarMechanics.Parts.Fixed p1(r = {0.1, 0}, phi = 0);\n"
                "  PlanarMechanics.Parts.Fixed p2(r = {0.9, 0}, phi = 0);\n"
                "  Sollab.Ropes.PlanarRope rope(nPulleys = 2, R = {0.1, 0.1}, s = {-1, -1}, animate = false);\n"
                "equation\n"
                "  connect(g1.frame, rail1.frame_a);\n"
                "  connect(rail1.frame_b, b1.frame_a);\n"
                "  connect(g2.frame, rail2.frame_a);\n"
                "  connect(rail2.frame_b, b2.frame_a);\n"
                "  connect(b1.frame_a, rope.frame_start);\n"
                "  connect(p1.frame, rope.frame_pulley[1]);\n"
                "  connect(p2.frame, rope.frame_pulley[2]);\n"
                "  connect(b2.frame_a, rope.frame_end);\n"
                "end TwoBlockRope;\n",
                encoding="utf8",
            )
            with open_model("TwoBlockRope", [rope_mo], tmp / "rope_work") as mod_rope:
                inst_rope = export_energy_instance(mod_rope, "TwoBlockRope", tmp / "rope.instance.json")
                mod_rope.setSimulationOptions(stopTime=0.2, stepSize=0.002, tolerance=1e-10)
                mod_rope.simulate(resultfile=str(tmp / "rope.mat"))
            with self.assertRaisesRegex(ValueError, "rope_power_tol is required"):
                energy_ledger(tmp / "rope.mat", inst_rope, energy_tol=1e-6)
            ledger_rope = energy_ledger(tmp / "rope.mat", inst_rope, energy_tol=1e-6, rope_power_tol=1e-6)
            self.assertLessEqual(float(np.max(np.abs(ledger_rope.residual))), 1e-6)
            self.assertIn("rope", ledger_rope.rope_peak_power)


if __name__ == "__main__":
    unittest.main()
