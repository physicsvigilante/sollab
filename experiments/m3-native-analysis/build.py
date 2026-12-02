"""Build the selected experiments with the pinned Windows compiler, preserving native outputs."""
import os
from pathlib import Path
import subprocess
import sys
from contextlib import ExitStack

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
VIEWER = REPO.parent
OUT = VIEWER / "assessments/m3-2026-12-02"
TOOLS = VIEWER.parent / "sollab-tools"
OM = TOOLS / "openmodelica-1.28.0-dev-2213"
PROFILE = TOOLS / "profiles/om-1.28-dev/AppData/Roaming"
PM = VIEWER / "m1-native/libraries/PlanarMechanics-8cfd91913caf663ee4b7918790165a266f477f95/PlanarMechanics/package.mo"


def environment():
    env = os.environ.copy()
    env.update(APPDATA=str(PROFILE), OPENMODELICALIBRARY="L:/")
    bins = ("bin", "lib/omc", "tools/msys/ucrt64/bin", "tools/msys/mingw64/bin")
    env["PATH"] = os.pathsep.join([*(str(OM / p) for p in bins), env["PATH"]])
    return env


def build(case):
    dest = Path("S:/") / case
    dest.mkdir(exist_ok=True)
    files = [PM, REPO / "Sollab/package.mo"]
    if case == "RopeInferRest":
        files.append(HERE / "RopeRest.mo")
    files.append(HERE / (case + ".mo"))
    setup = ['getVersion();', 'loadModel(Modelica,{"4.1.0"});']
    setup += [f'loadFile("{p.as_posix()}");' for p in files]
    commands = ['setCommandLineOptions("-d=infoXmlOperations --linearizationDumpLanguage=modelica");',
                f'writeFile("flat.mo",instantiateModel({case}));',
                f'buildModel({case},outputFormat="csv");']
    for level, math in [("flat","false"), ("flat","true"), ("optimiser","true"), ("backEnd","true")]:
        commands.append(f'dumpXMLDAE({case},"{level}",addMathMLCode={math},fileNamePrefix="{level}_{math}");')
    if case == "PendulumRest":
        for k in (7, 14):
            comparison = dest / f"script_k{k}"
            comparison.mkdir(exist_ok=True)
            (comparison / "linearized_model.mo").unlink(missing_ok=True)
            commands.append(f'cd("{comparison.as_posix()}");')
            commands.append(f'linearize({case},stopTime=0,outputFormat="csv",simflags="-override=spring.c={k},seed=0");')

    (dest / "run.mos").write_text("\ngetErrorString();\n".join(setup + commands) + "\ngetErrorString();")
    (dest / (case + ".exe")).unlink(missing_ok=True)
    env = environment()
    env.update(TEMP=str(dest), TMP=str(dest))
    with (dest / "compiler.log").open("w") as log:
        subprocess.run([OM / "bin/omc.exe", "run.mos"], cwd=dest, env=env,
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    if case == "PendulumRest":
        for k in (7, 14):
            if not (dest / f"script_k{k}/linearized_model.mo").is_file():
                raise RuntimeError(f"Missing fresh scripted linearization for k={k}")
    if not (dest / (case + ".exe")).is_file():
        raise RuntimeError(f"Build failed. See {OUT / case / 'compiler.log'}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        for drive, path in [("S:", OUT), ("L:", PROFILE / ".openmodelica/libraries")]:
            subprocess.run(["subst", drive, str(path)], check=True)
            stack.callback(subprocess.run, ["subst", drive, "/D"], check=True)
        for name in sys.argv[1:] or ["RopeRest", "PendulumRest", "WedgeRest", "RopeInferRest"]:
            build(name)
