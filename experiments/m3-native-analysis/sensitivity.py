from build import HERE, OM, OUT, environment
from math import exp
import csv
import subprocess

dest = OUT / "Decay"
dest.mkdir(exist_ok=True)
mos = f'''loadFile("{(HERE / "Decay.mo").as_posix()}");
setCommandLineOptions("--calculateSensitivities");
simulate(Decay,method="ida",simflags="-idaSensitivity",outputFormat="csv",tolerance=1e-9);
getErrorString();'''
(dest / "run.mos").write_text(mos)
with (dest / "compiler.log").open("w") as log:
    subprocess.run([OM / "bin/omc.exe","run.mos"], cwd=dest, env=environment(), stdout=log, stderr=subprocess.STDOUT, check=True)
with (dest / "Decay_res.csv").open() as f:
    last = list(csv.DictReader(f))[-1]
assert abs(float(last["$Sensitivities.k.x"])+exp(-2)) < 1e-8
print(last)
