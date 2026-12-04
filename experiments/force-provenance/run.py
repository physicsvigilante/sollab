from pathlib import Path
import os
import subprocess

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parents[2] / "sollab-tools"
OM = TOOLS / "openmodelica-1.28.0-dev-2213"
PROFILE = TOOLS / "profiles/om-1.28-dev/AppData/Roaming"
PM = next((TOOLS / "profiles/om-1.28-dev/libraries").glob("PlanarMechanics*/PlanarMechanics/package.mo"))
env = dict(os.environ, OPENMODELICAHOME=str(OM), APPDATA=str(PROFILE),
           OPENMODELICALIBRARY=str(PROFILE / ".openmodelica/libraries"))
env["PATH"] = os.pathsep.join(str(OM / p) for p in
    ("bin", "lib/omc", "tools/msys/ucrt64/bin", "tools/msys/mingw64/bin")) + os.pathsep + env["PATH"]
compiler = OM / "bin/omc.exe"
classes = ("SpringMass", "CartPendulum", "SpringCartPendulum", "MovingWedgeGF")
components = (
    "Modelica.Mechanics.Translational.Components.Mass",
    "Modelica.Mechanics.Translational.Components.Spring",
    "Modelica.Mechanics.Translational.Components.Damper",
    "Modelica.Mechanics.Translational.Interfaces.PartialCompliant",
    "PlanarMechanics.Interfaces.Frame",
    "PlanarMechanics.Parts.Body", "PlanarMechanics.Joints.Prismatic",
    "PlanarMechanics.Joints.Revolute", "PlanarMechanics.Parts.FixedTranslation",
    "PlanarMechanics.PlanarWorld", "PlanarMechanics.Parts.FixedRotation",
    "Sollab.Mechanics.GuideFriction",
)
commands = [
    'getVersion();', 'loadModel(Modelica, {"4.1.0"});',
    f'loadFile("{PM.as_posix()}");',
    f'loadFile("{(HERE.parents[1] / "sollab-main/Sollab/package.mo").as_posix()}");',
    'loadFile("ForceProvenance.mo");',
    'getErrorString();', 'setCommandLineOptions("-d=infoXmlOperations");',
]
for component in components:
    filename = component.split(".")[-1]
    commands.extend((f'writeFile("source-{filename}.mo",list({component}));',
                     f'getClassInformation({component});'))
for name in classes:
    model = f"ForceProvenance.{name}"
    commands.extend((
        f'writeFile("{name}.instance.json",getModelInstance({model}));',
        f'writeFile("{name}.flat.mo",instantiateModel({model}));',
        f'getComponents({model});', f'getConnectionCount({model});',
        f'getNthConnection({model},1);', f'getNthEquation({model},1);',
        f'simulate({model},stopTime=2,numberOfIntervals=200,tolerance=1e-10,fileNamePrefix="{name}");',
        'getErrorString();',
    ))
script = HERE / "export.mos"
script.write_text("\n".join(commands) + "\n", encoding="utf-8")
with (HERE / "omc.log").open("w", encoding="utf-8") as log:
    subprocess.run([compiler, script.name], cwd=HERE, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
