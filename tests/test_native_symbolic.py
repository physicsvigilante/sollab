import json
from pathlib import Path
import sys
import tempfile
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from native_symbolic import SymbolicRefusal, SymbolicSystem, extract


def assignment(index, target, rhs, *, section="regular"):
    return dict(eqIndex=index, section=section, tag="assign", defines=[target], equation=[rhs])


class NativeSymbolicTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.info, self.init, self.flat = (Path(tmp.name) / name
                                           for name in ("info.json", "init.xml", "flat.mo"))
        self.flat_text = None
        self.document = dict(format="Transformational debugger info", version=1,
                             info={"name": "Fixture"}, functions=[],
                             equations=[assignment(1, "der(q)", "-k * q")])
        self.metadata = """<fmiModelDescription modelName="Fixture"
          numberOfContinuousStates="1" numberOfEventIndicators="0" numberOfTimeEvents="0"
          numberOfExternalObjects="0" numberOfInputVariables="0">
          <ModelVariables>
            <ScalarVariable name="q" classType="rSta"><Real/></ScalarVariable>
            <ScalarVariable name="k" classType="rPar" variability="parameter"
              causality="parameter" alias="noAlias" isValueChangeable="true">
              <Real fixed="true" start="2"/>
            </ScalarVariable>
            <ScalarVariable name="opposite" alias="negatedAlias" aliasVariable="q">
              <Real/>
            </ScalarVariable>
          </ModelVariables>
        </fmiModelDescription>"""

    def extract(self, symbolic=("k",)):
        self.info.write_text(json.dumps(self.document))
        self.init.write_text(self.metadata)
        if self.flat_text is None:
            return extract(self.info, self.init, symbolic=symbolic)
        self.flat.write_text(self.flat_text)
        return extract(self.info, self.init, symbolic=symbolic, flat_path=self.flat)

    def test_assignment_alias_and_linearization(self):
        system = self.extract()
        q, = system.states
        k, = system.parameters
        self.assertEqual(system.rates, (-k*q,))
        self.assertEqual(system.relation("opposite"), -q)
        self.assertEqual(system.linearization({q: 0}), sp.Matrix([[-k]]))
        with self.assertRaisesRegex(SymbolicRefusal, "equilibrium"):
            system.linearization({q: 1, k: 2})

    def test_torn_block_and_noncancelled_domain(self):
        self.document["equations"] = [
            dict(eqIndex=1, section="regular", tag="torn", defines=["f"],
                 parent=3, equation=["k * a"]),
            dict(eqIndex=2, section="regular", tag="residual", parent=3,
                 equation=["f + k * q"]),
            dict(eqIndex=3, section="regular", tag="tornsystem", defines=["a"],
                 display="linear", unknowns=2),
            assignment(4, "der(q)", "a"),
        ]
        system = self.extract()
        self.assertEqual(system.rates, (-system.states[0],))
        self.assertEqual(system.nonzero, system.parameters)
        with self.assertRaisesRegex(SymbolicRefusal, "nonzero"):
            system.linearization({system.states[0]: 0, system.parameters[0]: 0})
        self.document["equations"].pop(1)
        with self.assertRaisesRegex(SymbolicRefusal, "residual count"):
            self.extract()

    def test_unsupported_disconnected_equation_refuses_whole_export(self):
        for rhs in ("pre(q)", "if q > 0 then q else 0", "External.evaluate(q)",
                    "lookup(q)", "q[1:2]", "1.0 / 0.0", "1 # omitted", "q ** 2"):
            with self.subTest(rhs=rhs):
                self.document["equations"][1:] = [assignment(2, "unused", rhs)]
                with self.assertRaises(SymbolicRefusal):
                    self.extract()

    def test_folded_and_unused_parameters_refuse(self):
        original = self.metadata
        self.metadata = original.replace('isValueChangeable="true"', 'isValueChangeable="false"')
        with self.assertRaisesRegex(SymbolicRefusal, "folded"):
            self.extract()
        self.metadata = original
        self.document["equations"] = [assignment(1, "der(q)", "-q")]
        with self.assertRaisesRegex(SymbolicRefusal, "absent from regular"):
            self.extract()

    def test_event_indicators_or_when_refuse(self):
        original = self.metadata
        self.metadata = original.replace('numberOfEventIndicators="0"', 'numberOfEventIndicators="1"')
        with self.assertRaisesRegex(SymbolicRefusal, "Event indicators"):
            self.extract()
        self.metadata = original
        self.document["equations"].append(dict(eqIndex=2, section="regular", tag="when"))
        with self.assertRaisesRegex(SymbolicRefusal, "when"):
            self.extract()

    def test_unsupported_constant_binding_cannot_use_start_guess(self):
        self.metadata = self.metadata.replace('causality="parameter"', 'causality="calculatedParameter"')
        with self.assertRaisesRegex(SymbolicRefusal, "binding"):
            self.extract(symbolic=())

    def test_calculated_vector_requires_matching_binding_and_metadata(self):
        for i, start in enumerate((3, 4), 1):
            self.metadata = self.metadata.replace("</ModelVariables>", f"""
              <ScalarVariable name="direction[{i}]" variability="parameter"
                causality="calculatedParameter" alias="noAlias"><Real fixed="true" start="0"/></ScalarVariable>
              <ScalarVariable name="axis[{i}]" variability="parameter"
                causality="parameter" alias="noAlias"><Real fixed="true" start="{start}"/></ScalarVariable>
              </ModelVariables>""")
        vector = dict(eqIndex=2, section="parameter", tag="assign", defines=["direction"],
                      uses=["axis[1]", "axis[2]"],
                      equation=["axis / sqrt(axis[1]^2.0 + axis[2]^2.0)"])
        self.document["equations"] = [assignment(1, "der(q)", "-direction[1]*q"), vector]
        system = self.extract(symbolic=())
        self.assertEqual(system.rates, (-sp.Rational(3, 5)*system.states[0],))
        vector["uses"] = ["axis[1]"]
        with self.assertRaisesRegex(SymbolicRefusal, "dependencies"):
            self.extract(symbolic=())
        vector["uses"] = ["axis[1]", "axis[2]"]
        original = self.metadata
        self.metadata = original.replace('name="axis[2]" variability="parameter"',
                                         'name="axis[2]" variability="continuous"')
        with self.assertRaisesRegex(SymbolicRefusal, "Non-parameter"):
            self.extract(symbolic=())
        self.metadata = original
        self.document["equations"].append(dict(vector, eqIndex=3, defines=["direction[1]"],
                                               equation=["1"]))
        with self.assertRaisesRegex(SymbolicRefusal, "Ambiguous vector"):
            self.extract(symbolic=())

    def test_calculated_scalar_rejects_initial_or_state_binding(self):
        self.metadata = self.metadata.replace('causality="parameter"', 'causality="calculatedParameter"')
        binding = dict(eqIndex=2, section="parameter", tag="assign",
                       defines=["k"], equation=["sqrt(4)"])
        self.document["equations"].append(binding)
        system = self.extract(symbolic=())
        self.assertEqual(system.rates, (-2*system.states[0],))
        binding["equation"] = ["q"]
        with self.assertRaisesRegex(SymbolicRefusal, "Unresolved scalar"):
            self.extract(symbolic=())
        binding.update(section="initial", equation=["2"])
        with self.assertRaisesRegex(SymbolicRefusal, "Unresolved constant binding"):
            self.extract(symbolic=())

    def test_mechanical_reduction_refuses_invalid_probes_and_rest_point(self):
        q, v, u = sp.symbols("q v u", real=True)
        probes = {"u": "drive.flange"}
        source = {"u": ("drive.flange", q, "m/s")}
        for acceleration, message in [(u**2-q, "mobility affine"), (q, "Singular"),
                                      (v*u-q, "mobility affine"), (-u-q, "not positive definite")]:
            system = SymbolicSystem((q, v), (u,), (v, acceleration), {}, (), source, {v: "m/s"})
            with self.subTest(acceleration=acceleration), self.assertRaisesRegex(SymbolicRefusal, message):
                system.mechanical_reduction((q,), (v,), probes)
        m = sp.Symbol("m", real=True)
        system = SymbolicSystem((q, v), (u, m), (v, (u-q)/m), {}, (), source, {v: "m/s"})
        with self.assertRaisesRegex(SymbolicRefusal, "independent effort"):
            system.mechanical_reduction((q,), (v,), {})
        mechanics = system.mechanical_reduction((q,), (v,), probes)
        self.assertEqual(mechanics.positive_definite, (m > 0,))
        with self.assertRaisesRegex(SymbolicRefusal, "zero equilibrium velocities"):
            mechanics.stiffness({q: 0, v: 1})
        with self.assertRaisesRegex(SymbolicRefusal, "does not resolve to an equilibrium"):
            mechanics.stiffness({q: 1, v: 0})

    def test_export_verifies_probe_binding_and_flange_velocity(self):
        self.metadata = self.metadata.replace('numberOfContinuousStates="1"', 'numberOfContinuousStates="2"')
        self.metadata = self.metadata.replace("</ModelVariables>", """
            <ScalarVariable name="v" classType="rSta"><Real unit="m/s"/></ScalarVariable>
            <ScalarVariable name="drive.f_constant" alias="noAlias" variability="parameter"
              causality="calculatedParameter"><Real/></ScalarVariable>
            <ScalarVariable name="drive.flange.f" alias="negatedAlias"
              aliasVariable="drive.f_constant"><Real/></ScalarVariable>
            <ScalarVariable name="drive.flange.s" alias="alias" aliasVariable="port"><Real/></ScalarVariable>
          </ModelVariables>""")
        self.document["variables"] = {"drive.f_constant": {"unit": "N", "source": {"typeLst": [
            "Fixture", "Modelica.Mechanics.Translational.Sources.ConstantForce",
        ]}}}
        self.document["equations"] = [
            assignment(1, "der(q)", "v"),
            assignment(2, "der(v)", "drive.f_constant - q"),
            assignment(3, "drive.f_constant", "k", section="parameter"),
            assignment(4, "drive.useSupport", "false", section="parameter"),
            assignment(5, "port", "q"),
        ]
        efforts = {"k": "drive.flange"}
        system = self.extract()
        q, v = system.states
        with self.assertRaisesRegex(SymbolicRefusal, "needs the flattened model"):
            system.mechanical_reduction((q,), (v,), efforts)
        self.flat_text = FLAT
        system = self.extract()
        self.assertEqual(system.mechanical_reduction((q,), (v,), efforts).mass, sp.eye(1))
        for position in ("2*q", "-q", "0"):
            with self.subTest(position=position):
                self.document["equations"][-1]["equation"] = [position]
                with self.assertRaisesRegex(SymbolicRefusal, "velocity is not identically"):
                    self.extract().mechanical_reduction((q,), (v,), efforts)
        self.document["equations"][-1]["equation"] = ["q"]
        for binding in ("2*k", "-k"):
            with self.subTest(binding=binding):
                self.document["equations"][2]["equation"] = [binding]
                with self.assertRaisesRegex(SymbolicRefusal, "No verified unit effort source"):
                    self.extract().mechanical_reduction((q,), (v,), efforts)

    def test_flat_model_isolation_refuses_every_other_use_of_the_probe(self):
        # The compiled export merges a second source into the flange sum (Echo: 2*drive.f_constant
        # with echo.f an alias), so isolation is decided on the flattened model.
        self.test_export_verifies_probe_binding_and_flange_velocity()
        self.document["equations"][2]["equation"] = ["k"]
        self.flat_text = FLAT
        efforts = {"k": "drive.flange"}
        q, v = self.extract().states
        self.extract().mechanical_reduction((q,), (v,), efforts)
        uses = {
            "second source via the source parameter": "  echo.f = drive.f_constant;\n",
            "second source via the flange flow": "  extra.f = 0.5 * drive.flange.f;\n",
            "second source via the source force": "  extra.f = drive.f;\n",
            "second source via the independent parameter": "  extra.f = k;\n",
            "flange flow in a second sum": "  drive.flange.f + other.flange_a.f = 0.0;\n",
            "scaled flow sum": "  2.0 * drive.flange.f + body.flange_a.f = 0.0;\n",
            "mixed equation": "  body.flange_a.f = drive.flange.f;\n",
            "initial equation": "initial equation\n  body.v = drive.f_constant;\n",
            "algorithm": "algorithm\n  extra.f := drive.f_constant;\n",
        }
        for label, use in uses.items():
            with self.subTest(label):
                self.flat_text = FLAT.replace("end Fixture;", use + "end Fixture;")
                with self.assertRaisesRegex(SymbolicRefusal, "outside its source|flow sum"):
                    self.extract().mechanical_reduction((q,), (v,), efforts)
        declarations = {
            "calculated parameter": "  final parameter Real copy = 3.0 * drive.f_constant;\n",
            "start value": "  Real w(start = k);\n",
        }
        for label, use in declarations.items():
            with self.subTest(label):
                self.flat_text = FLAT.replace("equation", use + "equation", 1)
                with self.assertRaisesRegex(SymbolicRefusal, "in the declaration"):
                    self.extract().mechanical_reduction((q,), (v,), efforts)
        for label, text in {"other class": FLAT.replace("Fixture", "Other"),
                            "unbound source": FLAT.replace(" = k ", " = 2.0 * k ")}.items():
            with self.subTest(label):
                self.flat_text = text
                with self.assertRaisesRegex(SymbolicRefusal, "not class Fixture|in the declaration"):
                    self.extract().mechanical_reduction((q,), (v,), efforts)


# A flattened single-source model in instantiateModel layout; strings hold no structure.
FLAT = """class Fixture
  parameter Real k(unit = "N") = 2.0 "probe; = drive.f_constant + x";
  parameter Real drive.f_constant(quantity = "Force", unit = "N") = k "Nominal force";
  Real drive.f "Driving force";
  Real drive.flange.f "Cut force";
  Real body.flange_a.f;
  Real spring.flange_b.f;
equation
  drive.flange.f + body.flange_a.f + spring.flange_b.f = 0.0;
  drive.f = -drive.f_constant;
  drive.f = drive.flange.f;
end Fixture;
"""


if __name__ == "__main__":
    unittest.main()
