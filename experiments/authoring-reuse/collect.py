"""Automatically export native visual bindings and top-level Real outputs."""
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from resolve import resolve,out
data,scene,inventory=resolve("native")
assert scene,"No native visual objects: supply Modelica visualizers or use an animated MSL model."
t=data["time"]
assert len(t)>1 and abs(t[0])<1e-12
assert np.isfinite(t).all() and np.all(np.diff(t)>=0) and t[-1]>t[0]
root=ET.parse("native_init.xml").getroot()
units={}
for var in root.iter("ScalarVariable"):
    name=var.get("name","")
    if var.get("causality")!="output" or not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*(\[\d+(,\d+)*\])?",name):
        continue
    real=var.find("Real")
    if real is None:
        continue
    assert name in data,("Missing output",name)
    assert np.isfinite(data[name]).all(),name
    units[name]=real.get("unit","")
assert units,"No top-level Real outputs discovered; add ordinary Modelica output declarations."
payload={"time":t.tolist(),"objects":[{k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in o.items()} for o in scene.values()],
 "observables":{k:data[k].tolist() for k in units},"observable_units":units,
 "model":Path("model.txt").read_text().strip(),"source":"Native OpenModelica visual XML + MAT + init XML"}
(out/"resolved_scene.json").write_text(json.dumps(payload,separators=(",",":"),allow_nan=False)+"\n")
result={"model":payload["model"],"samples":len(t),"output_units":units,"visual_inventory":inventory}
(out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print(json.dumps(result))
