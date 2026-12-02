"""Build each M4 assembly and export its equation inventory in the same OMC session."""
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import sys

from OMPython import OMCSessionLocal

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_toolchain import OM, PM, PROFILE, environment
from sollab_analysis import export_energy_instance

OUT = REPO.parent / "assessments/m4-2026-12-02/audit-update"
NAMES = "Atwood Reference Bearing DryBearing HeldBearing PullCylinder SplitSheave Oblique Yoyo Hoist Spool ElevatedSpool".split()


def run(name):
    dest = OUT / name
    dest.mkdir(parents=True, exist_ok=True)
    env = environment()
    env.update(OPENMODELICALIBRARY=str(PROFILE / ".openmodelica/libraries"), TEMP=str(dest), TMP=str(dest))
    os.environ.update(env)
    cls = "Cases." + name
    result = dest / (cls + "_res.mat")
    result.unlink(missing_ok=True)
    session = OMCSessionLocal(omhome=str(OM))
    try:
        session.sendExpression(f'cd("{dest.as_posix()}")')
        setup = ['loadModel(Modelica,{"4.1.0"})']
        setup.extend(f'loadFile("{p.as_posix()}")' for p in (PM, REPO/"Sollab/package.mo", HERE/"Cases.mo"))
        for expr in setup:
            if not session.sendExpression(expr):
                raise RuntimeError(f"{expr}: {session.sendExpression('getErrorString()')}")
        export_energy_instance(session, cls, dest / "instance.json")
        simulation = session.sendExpression(f'simulate({cls},stopTime=0.3,numberOfIntervals=300,tolerance=1e-9)')
        log = simulation["messages"] + "\n" + session.sendExpression("getErrorString()", parsed=False)
        (dest / "compiler.log").write_text(log, encoding="utf8")
        if not result.exists() or "simulation finished successfully" not in log.lower():
            raise RuntimeError(f"See {dest}/compiler.log")
    finally:
        session.sendExpression("quit()")


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(run, sys.argv[1:] or NAMES))
