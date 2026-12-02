"""Build each native fixture into a separate directory under the supplied scratch path."""
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

from OMPython import OMCSessionLocal

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_toolchain import OM, PM, PROFILE, REPO, environment
from sollab_analysis import export_energy_instance


def build(name):
    dest = Path(sys.argv[1]).resolve() / name
    dest.mkdir(exist_ok=True, parents=True)
    os.environ.update(environment(), OPENMODELICALIBRARY=str(PROFILE / ".openmodelica/libraries"),
                      TMP=str(dest), TEMP=str(dest))
    session = OMCSessionLocal(omhome=str(OM))
    cmd = session.sendExpression
    try:
        cmd(f'cd("{dest.as_posix()}")')
        assert cmd('loadModel(Modelica,{"4.1.0"})')
        for path in (PM, REPO / "Sollab/package.mo"):
            assert cmd(f'loadFile("{path.as_posix()}")')
        if name in ("RodOnCart", "FixedFace", "CartChannel", "RotatingFace"):
            assert cmd(f'loadFile("{(HERE / (name+".mo")).as_posix()}")')
        else:
            assert cmd(f'loadString("model {name} extends Sollab.Examples.ObliqueWedgeImpact(animate={str(name=="WithView").lower()}); end {name};")')
        for cls in ("Sollab.Mechanics.PointLinePort", name):
            check = cmd(f"checkModel({cls})")
            diagnostics = cmd("getErrorString()", parsed=False)
            assert "globally balanced" in check and "Warning:" not in diagnostics and "Error:" not in diagnostics, (check, diagnostics)
            print(name, check, diagnostics, flush=True)
        if name == "RodOnCart":
            cmd('setCommandLineOptions("--generateSymbolicLinearization --linearizationDumpLanguage=python")')
        else:
            export_energy_instance(session, name, dest / "instance.json")
        result = cmd(f'buildModel({name},stopTime=0.2,numberOfIntervals=10000,tolerance=1e-10)')
        print(result,cmd("getErrorString()"),flush=True)
        assert result and result[0]
    finally:
        cmd("quit()")


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(build, sys.argv[2:] or ["FixedFace", "WithoutView", "WithView", "RodOnCart", "CartChannel", "RotatingFace"]))
