"""Independent closed-form checks of native OMC samples."""
import csv,json,math,shutil
from pathlib import Path
import numpy as np
with open("wedge_res.csv",newline="") as f:
    rows=list(csv.DictReader(f))
names=("time","q","v","a","tension","springForce","kinetic","springEnergy","gravityPotential","energy")
d={n:np.array([float(r[n]) for r in rows]) for n in names}
assert len(rows)>=801 and abs(d["time"][0])<1e-12 and abs(d["time"][-1]-8)<1e-9
assert np.all(np.diff(d["time"])>=0) and all(np.all(np.isfinite(x)) for x in d.values())
m1,m2,k,g,theta=2.,1.5,12.,9.81,math.pi/6
w=math.sqrt(k/(m1+m2)); qe=(m2-m1*math.sin(theta))*g/k
t=d["time"]
q=qe*(1-np.cos(w*t)); v=qe*w*np.sin(w*t); a=qe*w*w*np.cos(w*t)
expected={"q":q,"v":v,"a":a,"tension":m2*(g-a),"springForce":k*q,
          "kinetic":.5*(m1+m2)*v*v,"springEnergy":.5*k*q*q,
          "gravityPotential":(m1*g*math.sin(theta)-m2*g)*q,"energy":np.zeros_like(t)}
errors={n:float(np.max(abs(d[n]-x))) for n,x in expected.items()}
assert all(e<2e-5 for e in errors.values()),errors
assert np.min(d["tension"])>0 and np.min(d["q"])>-1e-5 and np.max(d["q"])<.82
out=Path("results"); shutil.copyfile("wedge_res.csv",out/"trajectory.csv")
result={"samples":len(rows),"max_absolute_errors_by_quantity":errors,
        "equilibrium_m":qe,"period_s":2*math.pi/w,"analytic_max_extension_m":2*qe,
        "analytic_max_speed_m_per_s":qe*w,
        "sampled_min_tension_N":float(np.min(d["tension"])),
        "sampled_max_tension_N":float(np.max(d["tension"])),
        "sampled_max_extension_m":float(np.max(d["q"])),
        "model_scope":"fixed wedge, no friction, massless ideal pulley and taut inextensible rope"}
(out/"result.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result))
