"""Inspect real OMC visual XML and test its result bindings, not a general renderer."""
import collections
import csv
import json
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

out=Path("results")
def save(name):
    p=Path(name)
    if p.is_file():
        shutil.copyfile(p,out/p.name)
    return p
def trajectory(prefix):
    p=save(prefix+"_res.csv")
    with p.open(newline="") as f:
        r=csv.DictReader(f)
        fields=r.fieldnames
        rows=list(r)
    assert rows and fields is not None
    return {k:np.array([float(row[k]) for row in rows]) for k in fields}
def visual(prefix):
    p=save(prefix+"_visual.xml")
    if not p.exists():
        return None
    root=ET.parse(p).getroot()
    assert root.tag=="visualization",root.tag
    return root

a,b=trajectory("visible"),trajectory("hidden")
v,h=visual("visible"),visual("hidden")
assert v is not None,"No visual XML exported"
for prefix in ("visible","hidden"):
    save(prefix+"_init.xml")
    save(prefix+"_info.json")
t=a["time"]
assert np.all(np.diff(t)>=0) and abs(t[0])<1e-12 and abs(t[-1]-5)<1e-10
assert np.array_equal(t,b["time"]), "Comparison needs identical times"
def cols(data,name,n):
    return np.column_stack([data[f"{name}[{i}]"] for i in range(1,n+1)])
physical_names=["q1","q2","w1","w2"]+[f"{name}[{i}]" for name in ("elbow","tip") for i in range(1,4)]
physical_err={name:float(np.max(np.abs(a[name]-b[name]))) for name in physical_names}
assert max(physical_err.values())<1e-6, physical_err

# All visual fields are inspected, and all cref bindings inventoried.
refs=sorted({node.text.strip() for node in v.iter("cref")})
missing=sorted(set(refs)-set(a))
node_types=dict(collections.Counter(node.tag for node in v.iter()))
objects=[{"id":obj.findtext("ident"),"kind":obj.tag,
          "type":obj.findtext("type"),"fields":{f.tag:len(f) for f in obj}}
         for obj in v]
print("NATIVE VISUAL OBJECTS:",json.dumps(objects))
print("XML BINDING INVENTORY:",json.dumps({"refs":len(refs),"missing":missing,"node_types":node_types}))
# Some result formats omit constant parameters. Inspect rather than substitute guesses.
assert not missing, "Missing visual CSV references: "+str(missing)
assert all(np.isfinite(a[key]).all() for key in refs)
assert h is None or len(h)==0, "Disabled world animation unexpectedly exported objects"
assert len(v)>0

# Resolve only the observed, supported numeric literal and reference subset.
def numeric(node):
    if node.tag=="cref":
        return a[node.text.strip()]
    if node.tag in ("exp","enum"):
        return np.full(t.shape,float(node.text.strip()))
    if node.tag=="bconst":
        return np.full(t.shape,1. if node.text.strip()=="true" else 0.)
    raise ValueError("Unsupported visual expression "+node.tag)
def field(obj,name,n):
    children=list(obj.find(name))
    assert len(children)==n,(obj.findtext("ident"),name,len(children),n)
    return np.column_stack([numeric(e) for e in children])
def normalize(x):
    length=np.linalg.norm(x,axis=1)
    assert np.min(length)>1e-12
    return x/length[:,None]

# Modelica R.T maps world to local; local offsets map to world with T transposed.
# Use row vectors so local @ T implements the inverse coordinate transform.
scene=[]
rot_errors=[]
for obj in v:
    assert obj.tag=="shape",obj.tag
    ident=obj.findtext("ident")
    T=field(obj,"T",9).reshape(-1,3,3)
    err=float(np.max(abs(T@np.transpose(T,(0,2,1))-np.eye(3))))
    assert err<1e-7 and np.max(abs(np.linalg.det(T)-1))<1e-7,(ident,err)
    rot_errors.append(err)
    r=field(obj,"r",3)
    origin=r+np.einsum("ni,nij->nj",field(obj,"r_shape",3),T)
    e1=normalize(field(obj,"lengthDir",3))
    e3=normalize(np.cross(e1,field(obj,"widthDir",3)))
    e2=np.cross(e3,e1)
    axes=np.stack((e1,e2,e3),axis=1)@T
    dims=np.column_stack([field(obj,k,1)[:,0] for k in ("length","width","height")])
    color=field(obj,"color",3)
    extra=field(obj,"extra",1)[:,0]
    assert np.isfinite(origin).all() and np.isfinite(dims).all() and np.min(dims)>=0
    scene.append(dict(id=ident,kind=obj.findtext("type"),origin=origin,axes=axes,dims=dims,color=color,extra=extra))

# Independent kinematics using joint angles, not visual matrices.
q1,q2=a["q1"],a["q2"]
expected_elbow=.5*np.column_stack((np.cos(q1),np.sin(q1),np.zeros_like(q1)))
expected_tip=expected_elbow+.5*np.column_stack((np.cos(q1)*np.cos(q2),np.sin(q1)*np.cos(q2),-np.sin(q2)))
elbow,tip=cols(a,"elbow",3),cols(a,"tip",3)
kin_err=max(float(np.max(abs(elbow-expected_elbow))),float(np.max(abs(tip-expected_tip))))
assert kin_err<1e-8,kin_err
boxes=[o for o in scene if o["kind"]=="box"]
assert len(boxes)==2,[o["id"] for o in boxes]
endpoint_errors={}
for i in (1,2):
    matches=[o for o in boxes if o["id"].startswith(f"boxBody{i}.")]
    assert len(matches)==1,[o["id"] for o in boxes]
    o=matches[0]
    expected_origin=np.zeros_like(elbow) if i==1 else expected_elbow
    expected_end=expected_elbow if i==1 else expected_tip
    endpoint=o["origin"]+o["axes"][:,0,:]*o["dims"][:,0,None]
    e=max(float(np.max(abs(o["origin"]-expected_origin))),float(np.max(abs(endpoint-expected_end))))
    endpoint_errors[o["id"]]=e
    assert e<1e-8,(o["id"],e)
assert float(np.ptp(tip[:,2]))>0.05,"Expected nonplanar motion"

# A small neutral presentation payload: no physics evaluation during playback.
# All dimensions, colours, origins and axes are sourced from the native XML.
payload={"time":t.tolist(),"objects":[{k:(val.tolist() if isinstance(val,np.ndarray) else val) for k,val in o.items()} for o in scene],
         "source":"OpenModelica native visual XML plus result CSV","units":"SI"}
(out/"resolved_scene.json").write_text(json.dumps(payload,separators=(",",":"))+"\n")
result={"status":"PASS","samples":len(t),"csv_columns":len(a),
        "hidden_csv_columns":len(b),"visual_objects":objects,"shape_types":dict(collections.Counter(o["kind"] for o in scene)),
        "visual_cref_count":len(refs),"dynamic_cref_count":sum(np.ptp(a[k])>0 for k in refs),
        "unresolved_crefs":missing,"hidden_objects":len(h) if h is not None else 0,
        "hidden_xml_exists":h is not None,"xml_node_types":node_types,
        "max_physics_difference_animation_on_off":max(physical_err.values()),
        "max_rotation_orthogonality_error":max(rot_errors),
        "max_independent_kinematic_error_m":kin_err,"max_exported_box_endpoint_errors_m":endpoint_errors,
        "tip_z_range_m":[float(tip[:,2].min()),float(tip[:,2].max())]}
# bools from numpy in sum may be numpy integers.
result["dynamic_cref_count"]=int(result["dynamic_cref_count"])
(out/"result.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result))
