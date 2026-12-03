import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.io import loadmat, savemat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from native_run import build_models
from sollab_analysis import (
    ENERGY_ROLES,
    SUPPORTED_ENERGY_CLASSES,
    energy_ledger,
    export_energy_instance,
    open_model,
)


def _flip_mat_channel_sign(src_mat: Path, dst_mat: Path, channel: str) -> Path:
    """Negate a single MAT channel without altering aliases that share the same data_2 row."""
    raw = loadmat(src_mat, chars_as_strings=False)
    names = ["".join(chars).strip() for chars in raw["name"].T]
    idx = names.index(channel)
    mat = loadmat(src_mat, chars_as_strings=True)
    mat["dataInfo"][1, idx] = -mat["dataInfo"][1, idx]
    savemat(dst_mat, {k: v for k, v in mat.items() if not k.startswith("__")}, format="4")
    return dst_mat


class GuideFrictionTests(unittest.TestCase):
    def test_guide_friction_registered_as_dissipator(self):
        self.assertIn("Sollab.Mechanics.GuideFriction", ENERGY_ROLES["dissipator"])
        self.assertIn("Sollab.Mechanics.GuideFriction", SUPPORTED_ENERGY_CLASSES)

    def test_energy_ledger_closure_and_negative_controls(self):
        with tempfile.TemporaryDirectory(prefix="gf-ledger-") as tmpdir:
            tmp = Path(tmpdir)
            src = tmp / "GuideFrictionLedger.mo"
            src.write_text(
                """
package GuideFrictionLedger
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational;
  import Heat = Modelica.Thermal.HeatTransfer.Components;
  import Blocks = Modelica.Blocks.Sources;

  model InclineNoHeatPort
    parameter Real theta = 0.5;
    parameter Real mu_s = 0.35;
    parameter Real mu_k = 0.25;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81});
    PM.Parts.Fixed ramp(r = {0, 0}, phi = theta);
    Sollab.Mechanics.GuideFriction guide(
      r = {1, 0}, supportSide = 1, mu_s = mu_s, mu_k = mu_k,
      useHeatPort = false,
      s(start = 2.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = 2.0, I = 0.0);
  equation
    connect(ramp.frame, guide.frame_a);
    connect(guide.frame_b, blockBody.frame_a);
  end InclineNoHeatPort;

  model InclineWithHeatPort
    parameter Real theta = 0.5;
    parameter Real mu_s = 0.35;
    parameter Real mu_k = 0.25;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81});
    PM.Parts.Fixed ramp(r = {0, 0}, phi = theta);
    Sollab.Mechanics.GuideFriction guide(
      r = {1, 0}, supportSide = 1, mu_s = mu_s, mu_k = mu_k,
      useHeatPort = true,
      s(start = 2.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = 2.0, I = 0.0);
    Heat.HeatCapacitor cal(C = 1.0, T(start = 300.0, fixed = true));
  equation
    connect(ramp.frame, guide.frame_a);
    connect(guide.frame_b, blockBody.frame_a);
    connect(guide.heatPort, cal.port);
  end InclineWithHeatPort;

  model DrivenFlangeWithHeatPort
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81});
    PM.Parts.Fixed base(r = {0, 0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction guide(
      r = {1, 0}, supportSide = 1, mu_s = 0.3, mu_k = 0.25,
      useFlange = true, useHeatPort = true,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = 2.0, I = 0.0);
    Trans.Sources.Force drive(useSupport = false, f = 15.0);
    Heat.HeatCapacitor cal(C = 1.0, T(start = 300.0, fixed = true));
  equation
    connect(base.frame, guide.frame_a);
    connect(guide.frame_b, blockBody.frame_a);
    connect(drive.flange, guide.flange_a);
    connect(guide.heatPort, cal.port);
  end DrivenFlangeWithHeatPort;

  model RoughToSmoothLedger
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81});
    PM.Parts.Fixed base(r = {0, 0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction guide(
      r = {1, 0}, supportSide = 1, mu_s = 0.3, mu_k = 0.25,
      useRoughSwitch = true, useHeatPort = false,
      s(start = 0.0, fixed = true), v(start = 4.0, fixed = true));
    PM.Parts.Body blockBody(m = 2.0, I = 0.0);
    Blocks.BooleanStep roughStep(startTime = 0.4, startValue = true);
  equation
    connect(base.frame, guide.frame_a);
    connect(guide.frame_b, blockBody.frame_a);
    connect(roughStep.y, guide.isRough);
  end RoughToSmoothLedger;
end GuideFrictionLedger;
""",
                encoding="utf8",
            )

            # 1. useHeatPort = false: zero audited equations, ledger closes cleanly; tampered lossPower fails
            with open_model("GuideFrictionLedger.InclineNoHeatPort", [src], tmp / "w1") as mod:
                inst1 = export_energy_instance(mod, "GuideFrictionLedger.InclineNoHeatPort", tmp / "inst1.json")
                mod.setSimulationOptions(stopTime=0.6, stepSize=0.002, tolerance=1e-10)
                mat1 = tmp / "m1.mat"
                mod.simulate(resultfile=str(mat1))
            led1 = energy_ledger(mat1, inst1, energy_tol=1e-6)
            self.assertEqual(led1.audited_equations, ())
            self.assertGreater(float(led1.heat[-1]), 1.0)
            self.assertLessEqual(float(np.max(np.abs(led1.residual))), 1e-6)

            tampered1 = _flip_mat_channel_sign(mat1, tmp / "m1_bad.mat", "guide.lossPower")
            with self.assertRaisesRegex(ValueError, "Energy closure exceeds tolerance"):
                energy_ledger(tampered1, inst1, energy_tol=1e-6)

            # 2. useHeatPort = true + HeatCapacitor: heat counted once in thermal, heat == 0; tampered lossPower fails
            with open_model("GuideFrictionLedger.InclineWithHeatPort", [src], tmp / "w2") as mod:
                inst2 = export_energy_instance(mod, "GuideFrictionLedger.InclineWithHeatPort", tmp / "inst2.json")
                mod.setSimulationOptions(stopTime=0.6, stepSize=0.002, tolerance=1e-10)
                mat2 = tmp / "m2.mat"
                mod.simulate(resultfile=str(mat2))
            led2 = energy_ledger(mat2, inst2, energy_tol=1e-6)
            self.assertEqual(led2.audited_equations, ())
            self.assertAlmostEqual(float(np.max(np.abs(led2.heat))), 0.0, places=12)
            self.assertGreater(float(led2.thermal[-1]), 1.0)
            self.assertAlmostEqual(float(led2.thermal[-1]), float(led1.heat[-1]), places=5)

            tampered2 = _flip_mat_channel_sign(mat2, tmp / "m2_bad.mat", "guide.lossPower")
            with self.assertRaisesRegex(ValueError, "heatPort flux mismatch"):
                energy_ledger(tampered2, inst2, energy_tol=1e-6)

            # 3. useFlange = true + external Force + HeatCapacitor
            with open_model("GuideFrictionLedger.DrivenFlangeWithHeatPort", [src], tmp / "w3") as mod:
                inst3 = export_energy_instance(mod, "GuideFrictionLedger.DrivenFlangeWithHeatPort", tmp / "inst3.json")
                mod.setSimulationOptions(stopTime=0.6, stepSize=0.002, tolerance=1e-10)
                mat3 = tmp / "m3.mat"
                mod.simulate(resultfile=str(mat3))
            led3 = energy_ledger(
                mat3,
                inst3,
                energy_tol=1e-5,
                audited_equations=('GuideFrictionLedger.DrivenFlangeWithHeatPort.drive modifier: f = "15.0"',),
            )
            self.assertGreater(float(led3.work[-1]), 5.0)
            self.assertGreater(float(led3.thermal[-1]), 1.0)

            # 4. useRoughSwitch = true + BooleanStep: zero audited equations, energy closes across switch
            with open_model("GuideFrictionLedger.RoughToSmoothLedger", [src], tmp / "w4") as mod:
                inst4 = export_energy_instance(mod, "GuideFrictionLedger.RoughToSmoothLedger", tmp / "inst4.json")
                mod.setSimulationOptions(stopTime=0.8, stepSize=0.002, tolerance=1e-10)
                mat4 = tmp / "m4.mat"
                mod.simulate(resultfile=str(mat4))
            led4 = energy_ledger(mat4, inst4, energy_tol=1e-5)
            self.assertEqual(led4.audited_equations, ())
            self.assertLessEqual(float(np.max(np.abs(led4.residual))), 1e-5)

            # 5. Negative control: useHeatPort = true with unconnected heatPort in instance JSON must fail closed
            import json
            inst_unconn = json.loads(Path(inst2).read_bytes())
            inst_unconn["connections"] = [
                c for c in inst_unconn.get("connections", [])
                if "heatPort" not in json.dumps(c)
            ]
            inst_unconn_path = tmp / "inst2_unconnected.json"
            inst_unconn_path.write_text(json.dumps(inst_unconn), encoding="utf8")
            with self.assertRaisesRegex(ValueError, "Unconnected heatPort"):
                energy_ledger(mat2, inst_unconn_path, energy_tol=1e-5)

    def test_runtime_overrides_and_liftoff_contracts(self):
        with tempfile.TemporaryDirectory(prefix="gf-contract-") as tmpdir:
            tmp = Path(tmpdir)
            src = tmp / "GuideFrictionContract.mo"
            src.write_text(
                """
package GuideFrictionContract
  import PM = PlanarMechanics;

  model InclineSweep
    parameter Real theta = 0.5;
    parameter Real mu_s = 0.4;
    parameter Real mu_k = 0.3;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81});
    PM.Parts.Fixed ramp(r = {0, 0}, phi = theta);
    Sollab.Mechanics.GuideFriction guide(
      r = {1, 0}, supportSide = 1, mu_s = mu_s, mu_k = mu_k,
      s(start = 1.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body b(m = 2.0, I = 0.0);
  equation
    connect(ramp.frame, guide.frame_a);
    connect(guide.frame_b, b.frame_a);
  end InclineSweep;

  model RuntimeLiftOffAssert
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81});
    PM.Parts.Fixed base(r = {0, 0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction namedGuide(
      r = {1, 0}, supportSide = 1, mu_s = 0.3, mu_k = 0.2,
      refuseLiftOff = true, stopOnRefusal = false,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body b(m = 1.0, I = 0.0);
    PM.Sources.WorldForce lift(force = {0.0, 20.0 * time, 0.0}, animation = false);
  equation
    connect(base.frame, namedGuide.frame_a);
    connect(namedGuide.frame_b, b.frame_a);
    connect(lift.frame_b, b.frame_a);
  end RuntimeLiftOffAssert;

  model RuntimeLiftOffTerm
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81});
    PM.Parts.Fixed base(r = {0, 0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction termGuide(
      r = {1, 0}, supportSide = 1, mu_s = 0.3, mu_k = 0.2,
      refuseLiftOff = true, stopOnRefusal = true,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body b(m = 1.0, I = 0.0);
    PM.Sources.WorldForce lift(force = {0.0, 20.0 * time, 0.0}, animation = false);
  equation
    connect(base.frame, termGuide.frame_a);
    connect(termGuide.frame_b, b.frame_a);
    connect(lift.frame_b, b.frame_a);
  end RuntimeLiftOffTerm;

  model IndicatorOnlyLiftOff
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81});
    PM.Parts.Fixed base(r = {0, 0}, phi = 0.0);
    Sollab.Mechanics.GuideFriction indGuide(
      r = {1, 0}, supportSide = 1, mu_s = 0.3, mu_k = 0.2,
      refuseLiftOff = false,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body b(m = 1.0, I = 0.0);
    PM.Sources.WorldForce lift(force = {0.0, 20.0 * time, 0.0}, animation = false);
  equation
    connect(base.frame, indGuide.frame_a);
    connect(indGuide.frame_b, b.frame_a);
    connect(lift.frame_b, b.frame_a);
  end IndicatorOnlyLiftOff;
end GuideFrictionContract;
""",
                encoding="utf8",
            )
            build = build_models(
                [
                    ("GuideFrictionContract.InclineSweep", "InclineSweep"),
                    ("GuideFrictionContract.RuntimeLiftOffAssert", "RuntimeLiftOffAssert"),
                    ("GuideFrictionContract.RuntimeLiftOffTerm", "RuntimeLiftOffTerm"),
                    ("GuideFrictionContract.IndicatorOnlyLiftOff", "IndicatorOnlyLiftOff"),
                ],
                [src],
                out=tmp / "build",
                stop=0.8,
                intervals=160,
                tol=1e-10,
            )

            # Runtime -override on theta, mu_s, mu_k verified with geometric + dynamic witnesses
            r_stick = build.run(
                "stick",
                model="InclineSweep",
                params={"theta": 0.4, "mu_s": 0.5, "mu_k": 0.2},
                observables=("guide.a", "guide.N", "guide.f_friction", "guide.mode"),
                witness={"guide.N": lambda p: (2.0 * 9.81 * math.cos(p["theta"]), 1e-6)},
            )
            self.assertAlmostEqual(float(r_stick.data["guide.a"][-1]), 0.0, places=9)
            self.assertEqual(int(round(r_stick.data["guide.mode"][-1])), 0)

            r_slip = build.run(
                "slip",
                model="InclineSweep",
                params={"theta": 0.6, "mu_s": 0.4, "mu_k": 0.15},
                observables=("guide.a", "guide.N", "guide.f_friction", "guide.mode"),
                witness={"guide.N": lambda p: (2.0 * 9.81 * math.cos(p["theta"]), 1e-6)},
            )
            a_exp = -9.81 * (math.sin(0.6) - 0.15 * math.cos(0.6))
            self.assertAlmostEqual(float(r_slip.data["guide.a"][-1]), a_exp, delta=1e-6 * abs(a_exp))

            # Default fail-closed assert on lift-off names the instance and exits non-zero
            r_assert = build.run("lo_assert", model="RuntimeLiftOffAssert", allow_fail=True)
            self.assertNotEqual(r_assert.returncode, 0)
            self.assertIn("namedGuide", r_assert.log)

            # stopOnRefusal = true cleanly terminates at t = 9.81 / 20 and names the instance
            r_term = build.run("lo_term", model="RuntimeLiftOffTerm", event="termGuide")
            self.assertAlmostEqual(r_term.stop_time, 9.81 / 20.0, delta=1e-5)

            # Indicator-only mode runs to completion and exposes liftOff, refusedLiftOff, t_liftOff
            r_ind = build.run(
                "lo_ind",
                model="IndicatorOnlyLiftOff",
                observables=("indGuide.N", "indGuide.liftOff", "indGuide.refusedLiftOff", "indGuide.t_liftOff", "indGuide.mode"),
            )
            self.assertLess(float(r_ind.data["indGuide.N"][-1]), -5.0)
            self.assertEqual(int(round(r_ind.data["indGuide.liftOff"][-1])), 1)
            self.assertEqual(int(round(r_ind.data["indGuide.refusedLiftOff"][-1])), 1)
            self.assertAlmostEqual(float(r_ind.data["indGuide.t_liftOff"][-1]), 9.81 / 20.0, delta=1e-5)
            self.assertEqual(int(round(r_ind.data["indGuide.mode"][-1])), 2)


if __name__ == "__main__":
    unittest.main()
