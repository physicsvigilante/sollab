from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path.cwd() / "tools"))
from sollab_analysis import open_model, operating_point, spectrum, mode_shape, export_energy_instance, energy_ledger

source = Path("experiments/m3-native-analysis/RopeRest.mo")
out = Path(sys.argv[1]).resolve()
out.mkdir(parents=True, exist_ok=True)
with open_model("RopeRest", [source], out) as model:
    for mass in (2.0, 2.5):
        op = operating_point(model, {"mb.m": mass}, ["rope.T", "a.s", "b.s", "rope.L_total"], ["a.v", "b.v", "a.a", "b.a"])
        modes = spectrum(op)
        i = modes.values.imag.argmax()
        shape = mode_shape(op, modes.vectors[:, i], ["a.s"], "a.s")
        np.testing.assert_allclose([op.row["a.s"], op.row["a.s"] + op.row["b.s"], op.row["rope.L_total"], op.row["rope.T"], modes.values[i].imag],
                                  [1+(mass-2)*9.81/16, 2, 4+np.pi/4, mass*9.81, np.sqrt(16/(2+mass))], atol=1e-6)
        print(mass, op.row["a.s"], modes.values[i], shape, op.margins)
    assert model.sendExpression(f'writeFile("{out.as_posix()}/flat.mo", instantiateModel(RopeRest))')

dynamic = out / "RopeRelease.mo"
dynamic.write_text(source.read_text().replace("RopeRest", "RopeRelease").replace("der(a.v)=0;", "a.s=1;"))
with open_model("RopeRelease", [dynamic], out) as model:
    instance = export_energy_instance(model, "RopeRelease", out / "release.json")
    model.setSimulationOptions(stopTime=1, tolerance=1e-10)
    model.simulate(resultfile=out / "release.mat")
    ledger = energy_ledger(out / "release.mat", instance, energy_tol=1e-6, rope_power_tol=1e-8,
                           audited_equations=["RopeRelease InitialEquation: a.s = 1;"])
    assert ledger.time[-1] == 1 and np.ptp(ledger.kinetic) > 0.1
    print("peak energy residual (J)", max(abs(ledger.residual)))
