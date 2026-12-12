"""Compile each native example with the existing thermal qualification toolchain."""

import json
import subprocess
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
repo = here.parents[1]
sys.path.insert(0, str(here.parent / "thermal-a"))
from build import OM, PM, digest, env
from build import sources as library_sources


def sources():
    return library_sources() | {f.name: digest(f) for f in here.glob("*.mo")}


if __name__ == "__main__":
    assert __debug__ and sys.argv[1].isalnum()
    w = here / "results" / sys.argv[1]
    w.mkdir(parents=True)
    (w / "sources.json").write_text(json.dumps(sources(), indent=2))
    script = 'getVersion();setCommandLineOptions("--numProcs=2");loadModel(Modelica,{"4.1.0"});getVersion(Modelica);\n'
    for f in [
        PM,
        repo / "Sollab/package.mo",
        here / "Probe.mo",
        here / "Mount.mo",
        here / "Reducer.mo",
    ]:
        script += f'loadFile("{f.as_posix()}");getErrorString();\n'
    script += "getVersion(PlanarMechanics);\n"
    models = ["Probe", "Reducer", "Mount", "Bend", "Vane"]
    for m in models:
        cls = (
            m if m in ("Mount", "Probe", "Reducer") else "Sollab.Examples.Momentum." + m
        )
        script += f'buildModel({cls},fileNamePrefix="{m}");getErrorString();\n'
    (w / "build.mos").write_text(script)
    with (w / "build.log").open("w") as out:
        subprocess.run(
            [OM / "bin/omc.exe", "-d=visxml", "build.mos"],
            cwd=w,
            env=env(w),
            stdout=out,
            stderr=subprocess.STDOUT,
            check=True,
            timeout=480,
        )
    log = (w / "build.log").read_text(errors="replace")
    print(log[-1800:])
    assert "Error:" not in log and "4.1.0" in log and "1.7.0" in log
    assert all((w / (m + ".exe")).exists() for m in models)
