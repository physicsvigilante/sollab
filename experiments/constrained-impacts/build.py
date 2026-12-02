"""Compile the same component assembly with each native linearization backend."""
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_toolchain import OM, PM, REPO, PROFILE, environment


def build(root, mode, case):
    dest = root / mode / case
    dest.mkdir(exist_ok=True, parents=True)
    executable = dest / (case + ".exe")
    executable.unlink(missing_ok=True)
    flag = " --generateSymbolicLinearization" if mode == "symbolic" else ""
    mos = [
        'loadModel(Modelica,{"4.1.0"});',
        f'loadFile("{PM.as_posix()}");',
        f'loadFile("{(REPO / "Sollab/package.mo").as_posix()}");',
        f'loadFile("{(HERE / (case + ".mo")).as_posix()}");',
        f'setCommandLineOptions("--linearizationDumpLanguage=python{flag}");',
        f'buildModel({case},stopTime=0.001,numberOfIntervals=10,outputFormat="csv");',
    ]
    if case == "BeforeCapture":
        mos.insert(3, f'loadFile("{(HERE / "RetainedCapture.mo").as_posix()}");')
    if case == "TwoPorts":
        mos.insert(3, f'loadFile("{(HERE / "TautPair.mo").as_posix()}");')
    (dest / "build.mos").write_text("\ngetErrorString();\n".join(mos)+"\ngetErrorString();")
    env = environment()
    env.update(OPENMODELICALIBRARY=str(PROFILE / ".openmodelica/libraries"), TMP=str(dest), TEMP=str(dest))
    with (dest / "build.log").open("w") as log:
        subprocess.run([OM / "bin/omc", "build.mos"], cwd=dest, env=env, stdout=log,
                       stderr=subprocess.STDOUT, check=True, timeout=240)
    if not executable.exists():
        raise RuntimeError((dest / "build.log").read_text())


if __name__ == "__main__":
    for case in ("RailDisk", "BeforeCapture", "RetainedCapture"):
        build(Path(sys.argv[1]).resolve(), "symbolic", case)
    for mode in ("symbolic", "numeric"):
        for case in ("HingedRod", "TautPair", "TwoPorts"):
            build(Path(sys.argv[1]).resolve(), mode, case)
