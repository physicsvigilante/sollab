"""Build and run pinned OMC binaries. Outputs go into the directory passed by the caller."""
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_toolchain import OM, PROFILE, environment

CASES = "PairEvent PairGap PairPhase WheelEvent WheelGap WheelLocked WheelProbe LockedProbe PowerContact WheelPhase FloorEvent FloorPhase FloorGap".split()
ENV = environment()
ENV["OPENMODELICALIBRARY"] = str(PROFILE / ".openmodelica/libraries")


def build(out, cases):
    out.mkdir(parents=True, exist_ok=True)
    source = HERE / "ImpactTrials.mo"
    lines = ['loadModel(Modelica,{"4.1.0"});', f'loadFile("{source.as_posix()}");', 'getErrorString();']
    for case in cases:
        lines.extend([f'buildModel(ImpactTrials.{case},outputFormat="csv",tolerance=1e-10);',
                      'getErrorString();'])
    script = out / "build.mos"
    script.write_text("\n".join(lines))
    with (out / "build.log").open("w") as log:
        subprocess.run([OM/"bin/omc.exe", script], cwd=out, env=ENV, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    build_log = (out / "build.log").read_text()
    for case in cases:
        if f"ImpactTrials.{case}_init.xml" not in build_log or not (out / f"ImpactTrials.{case}.exe").exists():
            raise RuntimeError(f"Missing {case}. See {out}/build.log")


if __name__ == "__main__":
    build(Path(sys.argv[1]).resolve(), sys.argv[2:] or CASES)
