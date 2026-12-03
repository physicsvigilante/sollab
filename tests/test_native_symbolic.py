import json
from pathlib import Path
import sys
import tempfile
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from native_symbolic import SymbolicRefusal, SymbolicSystem, extract


def assignment(index, target, rhs, **extra):
    return dict(eqIndex=index, section="regular", tag="assign", defines=[target],
                equation=[rhs], **extra)


class NativeSymbolicTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.info, self.init = (Path(tmp.name) / name for name in ("info.json", "init.xml"))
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
        return extract(self.info, self.init, symbolic=symbolic)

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
        for acceleration, message in [(u**2-q, "mobility affine"), (q, "Singular"),
                                      (v*u-q, "mobility affine")]:
            system = SymbolicSystem((q, v), (u,), (v, acceleration), {}, ())
            with self.subTest(acceleration=acceleration), self.assertRaisesRegex(SymbolicRefusal, message):
                system.mechanical_reduction((q,), (v,), (u,))
        system = SymbolicSystem((q, v), (u,), (v, u-q), {}, ())
        with self.assertRaisesRegex(SymbolicRefusal, "independent effort"):
            system.mechanical_reduction((q,), (v,), ())
        mechanics = system.mechanical_reduction((q,), (v,), (u,))
        with self.assertRaisesRegex(SymbolicRefusal, "zero equilibrium velocities"):
            mechanics.stiffness({q: 0, v: 1})
        with self.assertRaisesRegex(SymbolicRefusal, "does not resolve to an equilibrium"):
            mechanics.stiffness({q: 1, v: 0})


if __name__ == "__main__":
    unittest.main()
