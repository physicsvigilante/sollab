"""Export two existing Sollab bindings and one rename using headless OMC."""
from pathlib import Path
import os
import subprocess

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parents[2]/"sollab-tools"
OM = TOOLS/"openmodelica-1.28.0-dev-2213"
PROFILE = TOOLS/"profiles/om-1.28-dev/AppData/Roaming"
ROOT = HERE.parents[1]/"sollab-main"
PM = next((TOOLS/"profiles/om-1.28-dev/libraries").glob("PlanarMechanics*/PlanarMechanics/package.mo"))
OUT = HERE/"routed-rope"
OUT.mkdir(exist_ok=True)
seeds = {"TwoPulleyOblique":(2,200), "ThreeMovablePulley":(.25,100)}
parts = ["package RopeAttributionCases"]
cases = dict(seeds, TwoPulleyRenamed=seeds["TwoPulleyOblique"])
for dest in cases:
    origin = "TwoPulleyOblique" if dest=="TwoPulleyRenamed" else dest
    src = (ROOT/f"Sollab/Examples/{origin}.mo").read_text(encoding="utf-8")
    src = src.split("\n",1)[1].replace("Boolean animate = true","Boolean animate = false")
    if dest!=origin:
        import re
        src=re.sub(r"\brope\b","line",src).replace(origin,dest)
    parts.append(src)
parts.append("end RopeAttributionCases;")
(OUT/"RopeAttributionCases.mo").write_text("\n".join(parts),encoding="utf8")
commands = ["getVersion();",'loadModel(Modelica, {"4.1.0"});',
            f'loadFile("{PM.as_posix()}");', f'loadFile("{(ROOT/"Sollab/package.mo").as_posix()}");',
            'loadFile("RopeAttributionCases.mo");','setCommandLineOptions("-d=infoXmlOperations");',
            'writeFile("PlanarRope.source.mo",list(Sollab.Ropes.PlanarRope));',
            'getClassInformation(Sollab.Ropes.PlanarRope);']
for name,(stop,count) in cases.items():
    cls="RopeAttributionCases."+name
    commands.extend((f'writeFile("{name}.instance.json",getModelInstance({cls}));',
                     f'writeFile("{name}.flat.mo",instantiateModel({cls}));',
                     f'simulate({cls},stopTime={stop},numberOfIntervals={count},tolerance=1e-10,fileNamePrefix="{name}");',
                     'getErrorString();'))
(OUT/"export.mos").write_text("\n".join(commands)+"\n")
env=dict(os.environ,OPENMODELICAHOME=str(OM),APPDATA=str(PROFILE),
         OPENMODELICALIBRARY=str(PROFILE/".openmodelica/libraries"))
env["PATH"]=os.pathsep.join(str(OM/p) for p in ("bin","lib/omc","tools/msys/ucrt64/bin","tools/msys/mingw64/bin"))+os.pathsep+env["PATH"]
with (OUT/"omc.log").open("w",encoding="utf8") as log:
    subprocess.run([OM/"bin/omc.exe","export.mos"],cwd=OUT,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
