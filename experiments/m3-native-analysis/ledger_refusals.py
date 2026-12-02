"""Native negative controls. Run from the worktree with a scratch directory argument."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from sollab_analysis import energy_ledger, export_energy_instance, open_model

out = Path(sys.argv[1]).resolve()
out.mkdir(parents=True, exist_ok=True)
cases = {
    "UnlistedForce": ("""model ForceBase
  Modelica.Mechanics.Translational.Components.Mass mass(m=1);
  Modelica.Mechanics.Translational.Sources.Force push;
equation
  connect(push.flange, mass.flange_a);
  push.f = 2;
end ForceBase;
model UnlistedForce extends ForceBase; end UnlistedForce;""", "ForceBase Equation", None),
    "PhysicalModifier": ("""model PhysicalModifier
  Modelica.Mechanics.Translational.Components.Mass mass(m=1, s(start=0, fixed=true), v(start=0, fixed=true));
  Modelica.Mechanics.Translational.Sources.Force push(f=2);
equation
  connect(push.flange, mass.flange_a);
end PhysicalModifier;""", 'PhysicalModifier.push modifier: f = "2"', None),
    "HiddenStore": ("""model HiddenStore
  Real energy(start=1, fixed=true);
equation
  der(energy) = -energy;
end HiddenStore;""", "HiddenStore Equation", None),
    "Unsupported": ("""model Unsupported
  Modelica.Blocks.Sources.Constant constantSignal(k=1);
end Unsupported;""", "Unsupported component constantSignal", None),
    "ConditionalPhysics": ("""model ConditionalPhysics
  parameter Boolean hasMass = true annotation(Evaluate = true);
  Modelica.Mechanics.Translational.Components.Mass mass(m=1, s(start=1, fixed=true), v(start=0, fixed=true)) if hasMass;
  Modelica.Mechanics.Translational.Components.Spring spring(c=10, s_rel0=0);
  Modelica.Mechanics.Translational.Components.Fixed wall;
equation
  connect(wall.flange, spring.flange_a);
  connect(spring.flange_b, mass.flange_a);
end ConditionalPhysics;""", "Unsupported component array or conditional mass", None),
    "UnresolvedCondition": ("""model UnresolvedCondition
  parameter Boolean animate = true annotation(Evaluate = true);
  Modelica.Mechanics.Translational.Components.Mass mass(m=1, s(start=1, fixed=true), v(start=0, fixed=true));
  Modelica.Mechanics.Translational.Components.Spring spring(c=10, s_rel0=0);
  Modelica.Mechanics.Translational.Components.Fixed wall;
  Sollab.Visualizers.BoxView vis(x=mass.s, y=0, phi=0) if animate;
equation
  connect(wall.flange, spring.flange_a);
  connect(spring.flange_b, mass.flange_a);
end UnresolvedCondition;""", "Unsupported component array or conditional vis", lambda data: [
        el.__setitem__("condition", {"binding": "animate and true"})
        for el in data["elements"] if el.get("name") == "vis"
    ]),
    "VisualizerComputedField": ("""model VisualizerComputedField
  Modelica.Mechanics.Translational.Components.Mass mass(m=1, s(start=1, fixed=true), v(start=0, fixed=true));
  Modelica.Mechanics.Translational.Components.Spring spring(c=10, s_rel0=0);
  Modelica.Mechanics.Translational.Components.Fixed wall;
  Sollab.Visualizers.SpringView sv(A={0,0,0}, B={mass.s,0,0});
equation
  connect(wall.flange, spring.flange_a);
  connect(spring.flange_b, mass.flange_a);
end VisualizerComputedField;""", "VisualizerComputedField.sv modifier: L =", lambda data: [
        el["modifiers"].__setitem__("L", "mass.s")
        for el in data["elements"] if el.get("name") == "sv"
    ]),
}

for name, (source, reason, patch) in cases.items():
    path = out / (name + ".mo")
    path.write_text(source)
    with open_model(name, [path], out) as model:
        instance = export_energy_instance(model, name, out / (name + ".json"))
        mat = out / (name + ".mat")
        model.simulate(resultfile=mat)
        if patch is not None:
            data = json.loads(instance.read_text(encoding="utf8"))
            patch(data)
            instance = out / (name + ".patched.json")
            instance.write_text(json.dumps(data), encoding="utf8")
        try:
            energy_ledger(mat, instance, energy_tol=1e-6, rope_power_tol=1e-8)
        except ValueError as error:
            if reason not in str(error):
                raise
            print(name, error)
        else:
            raise AssertionError(f"Ledger accepted {name}")
