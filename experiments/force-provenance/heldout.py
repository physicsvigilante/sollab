"""Build one changed topology using the same native export settings."""
from pathlib import Path
import os
import re
import subprocess

here = Path(__file__).resolve().parent
tools = here.parents[2] / "sollab-tools"
om = tools / "openmodelica-1.28.0-dev-2213"
profile = tools / "profiles/om-1.28-dev/AppData/Roaming"
source = (here/"ForceProvenance.mo").read_text()
model = re.search(r"  model CartPendulum\n.*?  end CartPendulum;", source, re.S)[0]
model = model.replace("CartPendulum", "HeldOut").replace("mounted=false", "mounted=true")
model = model.replace("    PM.Parts.Body bob(m=m,I=0,", "    PM.Parts.Body bob(m=m,I=0.04,")
model = model.replace("  equation", "    PM.Parts.FixedTranslation standoff(r={0.25,0.20},animate=false);\n  equation")
model = model.replace("connect(rail.frame_b,hinge.frame_a);",
                      "connect(rail.frame_b,standoff.frame_a);\n    connect(standoff.frame_b,hinge.frame_a);")
names = {"rail":"track", "cart":"carrier", "hinge":"pivot", "rod":"link",
         "bob":"payload", "ground":"base", "cartSpring":"returnElement"}
model = re.sub(r"\b("+"|".join(names)+r")\b",lambda match:names[match[0]],model)
(here/"HeldOut.mo").write_text(model.replace("  model HeldOut\n",
    "model HeldOut\n    import PM = PlanarMechanics;\n"
    "    import Tr = Modelica.Mechanics.Translational.Components;\n",1))
(here/"SharedNode.mo").write_text("""
model SharedNode
  extends HeldOut;
  PlanarMechanics.Parts.Body spare(m=0.3,I=0,animate=false);
equation
  connect(track.frame_b,spare.frame_a);
end SharedNode;
""")
prefix = (here/"export.mos").read_text().split('loadFile("ForceProvenance.mo");')[0]
(here/"heldout.mos").write_text(prefix+'''
loadFile("HeldOut.mo");
loadFile("SharedNode.mo");
setCommandLineOptions("-d=infoXmlOperations");
writeFile("HeldOut.instance.json",getModelInstance(HeldOut));
writeFile("HeldOut.flat.mo",instantiateModel(HeldOut));
simulate(HeldOut,stopTime=2,numberOfIntervals=200,tolerance=1e-10);
getErrorString();
writeFile("SharedNode.instance.json",getModelInstance(SharedNode));
writeFile("SharedNode.flat.mo",instantiateModel(SharedNode));
simulate(SharedNode,stopTime=2,numberOfIntervals=200,tolerance=1e-10);
getErrorString();
''')
env = dict(os.environ, OPENMODELICAHOME=str(om), APPDATA=str(profile),
           OPENMODELICALIBRARY=str(profile/".openmodelica/libraries"))
env["PATH"] = os.pathsep.join(str(om/p) for p in
    ("bin", "lib/omc", "tools/msys/ucrt64/bin", "tools/msys/mingw64/bin")) + os.pathsep + env["PATH"]
with (here/"heldout-omc.log").open("w") as log:
    subprocess.run([om/"bin/omc.exe","heldout.mos"],cwd=here,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)

if any(not (here/f"{name}_res.mat").is_file() for name in ("HeldOut", "SharedNode")):
    raise RuntimeError("No native result; inspect heldout-omc.log")
