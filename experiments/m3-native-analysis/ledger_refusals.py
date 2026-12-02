"""Native negative controls. Run from the worktree with a scratch directory argument."""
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
model UnlistedForce extends ForceBase; end UnlistedForce;""", "ForceBase Equation"),
    "HiddenStore": ("""model HiddenStore
  Real energy(start=1, fixed=true);
equation
  der(energy) = -energy;
end HiddenStore;""", "HiddenStore Equation"),
    "Unsupported": ("""model Unsupported
  Modelica.Blocks.Sources.Constant constantSignal(k=1);
end Unsupported;""", "Unsupported component constantSignal"),
}

for name, (source, reason) in cases.items():
    path = out / (name + ".mo")
    path.write_text(source)
    with open_model(name, [path], out) as model:
        instance = export_energy_instance(model, name, out / (name + ".json"))
        mat = out / (name + ".mat")
        model.simulate(resultfile=mat)
        try:
            energy_ledger(mat, instance, energy_tol=1e-6, rope_power_tol=1e-8)
        except ValueError as error:
            if reason not in str(error):
                raise
            print(name, error)
        else:
            raise AssertionError(f"Ledger accepted {name}")
