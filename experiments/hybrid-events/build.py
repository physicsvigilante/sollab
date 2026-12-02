"""Build native binaries in caller-owned scratch space, retaining diagnostics."""
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import sys

from OMPython import OMCSessionLocal

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_toolchain import OM, PM, PROFILE, environment
from sollab_analysis import export_energy_instance

CASES = "Supported MovingSupported Flight MovingFlight RadialLatch MovingLatch RadialGap MovingGap TetherLatch Pair WheelReset WheelGap WheelProbe WheelApproach Floor".split()


def build(args):
    out, name = args
    dest = out / name
    dest.mkdir(exist_ok=True, parents=True)
    os.environ.update(environment(), OPENMODELICALIBRARY=str(PROFILE / ".openmodelica/libraries"),
                      TEMP=str(dest), TMP=str(dest))
    session = OMCSessionLocal(omhome=str(OM))
    try:
        for expr in (f'cd("{dest.as_posix()}")', 'loadModel(Modelica,{"4.1.0"})',
                     f'loadFile("{PM.as_posix()}")', f'loadFile("{(HERE/"Hybrid.mo").as_posix()}")'):
            if not session.sendExpression(expr):
                raise RuntimeError(session.sendExpression("getErrorString()"))
        cls = "Hybrid." + name
        if name == "Floor":
            export_energy_instance(session, cls, dest / "instance.json")
        result = session.sendExpression(f'buildModel({cls},tolerance=1e-10)')
        errors = session.sendExpression("getErrorString()", parsed=False)
        (dest/"build.log").write_text(str(result)+"\n"+errors, encoding="utf8")
        print(name, result, flush=True)
        return bool(result and result[0])
    finally:
        session.sendExpression("quit()")


if __name__ == "__main__":
    cases = sys.argv[2:] or CASES
    with ProcessPoolExecutor(max_workers=2) as pool:
        ok = list(pool.map(build, [(Path(sys.argv[1]).resolve(), name) for name in cases]))
    sys.exit(0 if all(ok) else 1)
