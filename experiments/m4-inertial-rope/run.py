"""Build and run the seven assemblies in isolated scratch directories."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_toolchain import OM, PM, PROFILE, environment

OUT = REPO.parent / "assessments/m4-2026-12-02"
NAMES = "Atwood Reference Bearing DryBearing HeldBearing PullCylinder SplitSheave Oblique Yoyo Hoist Spool ElevatedSpool".split()


def run(name):
    dest = OUT / name
    dest.mkdir(parents=True, exist_ok=True)
    env = environment()
    env.update(OPENMODELICALIBRARY=str(PROFILE / ".openmodelica/libraries"), TEMP=str(dest), TMP=str(dest))
    cls = "Cases." + name
    mos = ['loadModel(Modelica,{"4.1.0"});']
    mos += [f'loadFile("{path.as_posix()}");' for path in (PM, REPO/"Sollab/package.mo", HERE/"Cases.mo")]
    mos += [f'writeFile("instance.json",getModelInstance({cls}));',
            f'simulate({cls},stopTime=0.3,numberOfIntervals=300,tolerance=1e-9);']
    (dest/"run.mos").write_text("\ngetErrorString();\n".join(mos)+"\ngetErrorString();")
    result = dest/(cls+"_res.mat")
    result.unlink(missing_ok=True)
    log = subprocess.run([OM/"bin/omc.exe", "run.mos"], cwd=dest, env=env,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (dest/"compiler.log").write_bytes(log.stdout)
    if log.returncode or not result.exists() or b"simulation finished successfully" not in log.stdout.lower():
        raise RuntimeError(f"See {dest}/compiler.log")


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(run,sys.argv[1:] or NAMES))
