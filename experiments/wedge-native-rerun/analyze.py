"""Verify composition, visual noninterference, and native geometry against independent physics."""
import json, math
import numpy as np
from scipy.integrate import solve_ivp
from resolve import resolve, out
eq,empty1,ei=resolve("equations")
base,empty2,bi=resolve("base")
vis,scene,vi=resolve("visual")
assert not empty1 and not empty2
t=vis["time"]
assert len(t)>=801 and abs(t[0])<1e-12 and abs(t[-1]-8)<1e-9
assert np.array_equal(t,base["time"]) and np.array_equal(t,eq["time"])
names=("q","v","a","tension","springForce","kinetic","springEnergy","gravityPotential","energy")
m1,m2,k,g,theta=2.,1.5,12.,9.81,math.pi/6
w=math.sqrt(k/(m1+m2)); qe=(m2-m1*math.sin(theta))*g/k
q=qe*(1-np.cos(w*t)); v=qe*w*np.sin(w*t); a=qe*w*w*np.cos(w*t)
expected={"q":q,"v":v,"a":a,"tension":m2*(g-a),"springForce":k*q,
 "kinetic":.5*(m1+m2)*v*v,"springEnergy":.5*k*q*q,
 "gravityPotential":(m1*g*math.sin(theta)-m2*g)*q,"energy":np.zeros_like(t)}
def errors(A,B):
    return {key:float(np.max(np.abs(A[key]-B[key]))) for key in names}
analytical={label:errors(data,expected) for label,data in [("equations",eq),("base",base),("visual",vis)]}
composition=errors(base,eq); decoration=errors(vis,base)
for e in [*analytical.values(),composition,decoration]:
    assert max(e.values())<2e-5,e
ref=solve_ivp(lambda t,y:[y[1],(m2*g-m1*g*math.sin(theta)-k*y[0])/(m1+m2)],
 (0.,8.),[0.,0.],method="DOP853",rtol=1e-12,atol=1e-13,dense_output=True).sol(t)
ode=float(np.max(np.abs(ref-np.vstack((vis["q"],vis["v"])))))
assert ode<2e-5 and np.min(vis["tension"])>0
expected_ids={"inclineRail","baseRail","upright","anchorShape","inclineBlock","hangingBlock",
 "springShape","pulleyShape","pulleyMarker","ropeIncline","ropeHanging",
 "inclineTension","inclineSpring","inclineGravity","hangTension","hangGravity"}|{f"ropeArc[{i}]" for i in range(1,13)}
assert set(scene)==expected_ids,(set(scene)-expected_ids,expected_ids-set(scene))
def start(name): return scene[name]["origin"]
def end(name):
    o=scene[name]; return o["origin"]+o["dims"][:,0,None]*o["axes"][:,0,:]
def vector(name): return scene[name]["world_vector"]
def check(a,b):
    e=float(np.max(np.abs(a-b))); assert e<1e-8,e; return e
u=np.array([math.cos(theta),math.sin(theta),0.]); n=np.array([-math.sin(theta),math.cos(theta),0.]); ey=np.array([0.,1.,0.])
p=(1.5+vis["q"][:,None])*u+.2*n
checks={
 "block_center":check((start("inclineBlock")+end("inclineBlock"))/2,p),
 "spring_block_joint":check(end("springShape"),start("inclineBlock")),
 "spring_anchor_joint":check(start("springShape"),end("anchorShape")),
 "spring_extension":check(scene["springShape"]["dims"][:,0]-1,vis["q"]),
 "rope_block_joint":check(start("ropeIncline"),end("inclineBlock")),
 "rope_top_tangent":check(end("ropeIncline"),start("ropeArc[1]")),
 "rope_bottom_tangent":check(end("ropeArc[12]"),end("ropeHanging")),
 "rope_hanging_joint":check(start("ropeHanging"),end("hangingBlock")),
 "rope_length":check(scene["ropeIncline"]["dims"][:,0]+scene["ropeHanging"]["dims"][:,0],2.8),
 "pulley_marker_angle":check(scene["pulleyMarker"]["axes"][:,0,:],np.column_stack((np.cos(-vis["q"]/.23),np.sin(-vis["q"]/.23),np.zeros_like(t)))),
 "incline_tension":check(vector("inclineTension"),vis["tension"][:,None]*u),
 "incline_spring":check(vector("inclineSpring"),-vis["springForce"][:,None]*u),
 "incline_gravity":check(vector("inclineGravity"),-m1*g*math.sin(theta)*u),
 "hang_tension":check(vector("hangTension"),vis["tension"][:,None]*ey),
 "hang_gravity":check(vector("hangGravity"),-m2*g*ey)}
for i in range(1,12): checks[f"arc_joint_{i}"]=check(end(f"ropeArc[{i}]"),start(f"ropeArc[{i+1}]"))
for o in scene.values():
    if o["kind"]=="vector":
        assert np.all(o["quantity"]==1) and not np.any(o["head_at_origin"]) and not np.any(o["two_headed"])
payload={"time":t.tolist(),"objects":[{k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in o.items()} for o in scene.values()],
 "observables":{k:vis[k].tolist() for k in names},"source":"Native OMC XML/MAT","units":"SI"}
(out/"resolved_scene.json").write_text(json.dumps(payload,separators=(",",":"),allow_nan=False)+"\n")
result={"samples":len(t),"analytical_max_errors":analytical,"component_vs_equations":composition,
 "decorated_vs_component":decoration,"scipy_ode_position_velocity_max_error":ode,"visual_inventory":vi,
 "visual_geometry_checks":checks,"min_tension_N":float(np.min(vis["tension"]))}
(out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print(json.dumps(result))
