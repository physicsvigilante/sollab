"""Stage ordinary Modelica source files and generate a standard OMC run.mos.

Invoke from repository root. No per-model scripting or custom model grammar.
"""
import argparse
import re
import shutil
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument("model")
p.add_argument("stage",type=Path)
p.add_argument("--source",type=Path,action="append",default=[])
p.add_argument("--stop",type=float,default=8.)
p.add_argument("--intervals",type=int,default=800)
a=p.parse_args()
assert re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*(\.[A-Za-z_][A-Za-z0-9_]*)*",a.model)
assert 0<a.stop<=1000 and 1<=a.intervals<=20000
a.stage.mkdir(parents=True,exist_ok=False)
here=Path(__file__).resolve().parent
sources=[]
for s in a.source:
    assert s.is_file() and re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*\.mo",s.name)
    assert s.name not in sources
    sources.append(s.name)
    shutil.copyfile(s,a.stage/s.name)
shutil.copyfile(here/"collect.py",a.stage/"analyze.py")
# Reuse the actual reader from the previous native wedge experiment.
shutil.copyfile(here.parent/"wedge-native-rerun"/"resolve.py",a.stage/"resolve.py")
lines=['if not loadModel(Modelica, {"4.1.0"}, requireExactVersion=true) then print(getErrorString()); exit(1); end if;',
 'if getVersion(Modelica) <> "4.1.0" then exit(1); end if;',
 'if not setCommandLineOptions("+d=visxml") then print(getErrorString()); exit(1); end if;']
for s in sources:
    lines.append(f'if not loadFile("{s}") then print(getErrorString()); exit(1); end if;')
lines += [f'flat := instantiateModel({a.model});',
 'if flat == "" then print(getErrorString()); exit(1); end if;',
 'if not writeFile("results/flattened.mo",flat) then exit(1); end if;',
 f'simulate({a.model},startTime=0,stopTime={a.stop:.17g},numberOfIntervals={a.intervals},tolerance=1e-9,method="dassl",outputFormat="mat",fileNamePrefix="native");',
 'getErrorString();']
(a.stage/"run.mos").write_text("\n".join(lines)+"\n")
(a.stage/"model.txt").write_text(a.model+"\n")
