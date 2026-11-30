"""Experiment-specific scientific checks; not part of the reusable visualization path."""
import json,math,sys
from pathlib import Path
import numpy as np
root=Path(sys.argv[1])
def data(name):
    return json.loads((root/name/"resolved_scene.json").read_text())
d=data("wedge"); a={k:np.asarray(v) for k,v in d["observables"].items()}; t=np.asarray(d["time"])
assert abs(t[-1]-8)<1e-9 and len(t)>=801
assert set(a)=={"q","v","a","tension","springForce","kinetic","springEnergy","gravityPotential","energy"},list(a)
m1,m2,k,g,theta=2.,1.25,12.,9.81,math.pi/6
w=math.sqrt(k/(m1+m2)); qe=(m2-m1*math.sin(theta))*g/k
q=qe*(1-np.cos(w*t)); v=qe*w*np.sin(w*t); acc=qe*w*w*np.cos(w*t)
ref={"q":q,"v":v,"a":acc,"tension":m2*(g-acc),"springForce":k*q,
 "kinetic":.5*(m1+m2)*v*v,"springEnergy":.5*k*q*q,
 "gravityPotential":(m1*g*math.sin(theta)-m2*g)*q,"energy":np.zeros_like(t)}
err={k:float(np.max(np.abs(a[k]-v))) for k,v in ref.items()}
assert max(err.values())<2e-5 and np.min(a["tension"])>0,err
assert len(d["objects"])==28
spring=next(o for o in d["objects"] if o["id"]=="springShape")
assert np.max(abs(np.asarray(spring["dims"])[:,0]-1-a["q"]))<1e-8
e=data("pendulum"); t=np.array(e["time"]); a={k:np.asarray(v) for k,v in e["observables"].items()}
assert len(t)>=501 and abs(t[-1]-5)<1e-9
assert set(a)=={"q1","q2","w1","w2"}|{f"{name}[{i}]" for name in ("tip","elbow") for i in (1,2,3)},list(a)
q1,q2=a["q1"],a["q2"]
elbow=.5*np.column_stack((np.cos(q1),np.sin(q1),np.zeros_like(q1)))
tip=elbow+.5*np.column_stack((np.cos(q1)*np.cos(q2),np.sin(q1)*np.cos(q2),-np.sin(q2)))
def xyz(name): return np.column_stack([a[f"{name}[{i}]"] for i in (1,2,3)])
kin=max(float(np.max(abs(xyz("tip")-tip))),float(np.max(abs(xyz("elbow")-elbow))))
assert kin<1e-8 and len(e["objects"])==4 and np.ptp(tip[:,2])>.05
for i,begin,end in [(1,np.zeros_like(elbow),elbow),(2,elbow,tip)]:
    o=next(o for o in e["objects"] if o["id"].startswith(f"boxBody{i}.") and o["kind"]=="box")
    p=np.array(o["origin"]); far=p+np.asarray(o["axes"])[:,0,:]*np.asarray(o["dims"])[:,0,None]
    assert max(np.max(abs(p-begin)),np.max(abs(far-end)))<1e-8
result={"wedge_analytic_max_errors":err,"wedge_equilibrium_m":qe,"wedge_period_s":2*math.pi/w,
 "pendulum_kinematic_max_error_m":kin,"scope":"wedge independent dynamics; pendulum conditional kinematics, not full dynamic verification"}
(root/"scientific-checks.json").write_text(json.dumps(result,indent=2)+"\n"); print(json.dumps(result))
