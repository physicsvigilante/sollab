import json
from pathlib import Path
import sys
import tempfile
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from native_symbolic import SymbolicRefusal, extract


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


if __name__ == "__main__":
    unittest.main()
