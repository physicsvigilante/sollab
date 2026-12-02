"""Inspect real OMC visual XML and test its result bindings, not a general renderer."""
import collections
import json
import shutil
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy.io import loadmat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "m3-native-analysis"))
from trajectory_checks import require_coverage

out=Path("results")
def save(name):
    p=Path(name)
    if p.is_file():
        shutil.copyfile(p,out/p.name)
    return p
def trajectory(prefix):
    p=save(prefix+"_res.mat")
    mat=loadmat(p,chars_as_strings=False)
    print("MAT arrays:",prefix,{k:list(v.shape) for k,v in mat.items() if not k.startswith("__")})
    info=mat["dataInfo"]
    names=mat["name"]
    # Standard OpenModelica/Dymola binTrans layout. Confirm dimensions, never guess alias signs.
    assert info.shape[0]==4 and names.shape[1]==info.shape[1],(info.shape,names.shape)
    names=["".join(names[:,j]).strip(" "+chr(0)) for j in range(names.shape[1])]
    assert len(set(names))==len(names)
    time=mat["data_2"][0]
    data={}
    for j,key in enumerate(names):
        dataset, signed_row=map(int,info[:2,j])
        if key=="time":
            data[key]=time
            continue
        assert dataset in (1,2) and signed_row!=0,(key,dataset,signed_row)
        values=mat[f"data_{dataset}"][abs(signed_row)-1]*np.sign(signed_row)
        if dataset==1:
            assert values.size==2 and values[0]==values[1],(key,values)
            values=np.full(time.shape,values[0])
        assert values.shape==time.shape,(key,values.shape,time.shape)
        data[key]=values
    assert "time" in data
    return data
def visual(prefix):
    p=save(prefix+"_visual.xml")
    if not p.exists():
        return None
    root=ET.parse(p).getroot()
    assert root.tag=="visualization",root.tag
    return root


def resolve(prefix):
    a=trajectory(prefix)
    root=visual(prefix)
    save(prefix+"_init.xml")
    t=a["time"]
    assert np.isfinite(t).all() and np.all(np.diff(t)>=0)
    if root is None:
        root=ET.Element("visualization")
    refs=sorted({n.text.strip() for n in root.iter("cref")})
    missing=sorted(set(refs)-set(a))
    inventory={"objects":[{"id":o.findtext("ident"),"kind":o.tag,"type":o.findtext("type")} for o in root],
        "references":len(refs),"missing":missing,
        "dynamic_references":int(sum(np.ptp(a[k])>0 for k in refs if k in a)),
        "xml_tags":dict(collections.Counter(n.tag for n in root.iter()))}
    print(prefix,"XML INVENTORY",json.dumps(inventory))
    assert not missing,missing
    def numeric(n):
        if n.tag=="cref": v=a[n.text.strip()]
        elif n.tag in ("exp","enum"): v=np.full(t.shape,float(n.text.strip()))
        elif n.tag=="bconst":
            assert n.text.strip() in ("true","false")
            v=np.full(t.shape,float(n.text.strip()=="true"))
        else: raise ValueError("Unsupported XML expression: "+ET.tostring(n,encoding="unicode"))
        assert np.isfinite(v).all()
        return v
    def field(o,name,n):
        children=list(o.find(name))
        assert len(children)==n,(o.findtext("ident"),name,len(children),n)
        return np.column_stack([numeric(e) for e in children])
    def unit(x):
        n=np.linalg.norm(x,axis=1)
        assert np.min(n)>1e-12
        return x/n[:,None]
    scene={}
    for o in root:
        name=o.findtext("ident")
        T=field(o,"T",9).reshape(-1,3,3)
        assert np.max(abs(T@T.transpose(0,2,1)-np.eye(3)))<1e-7
        assert np.max(abs(np.linalg.det(T)-1))<1e-7
        r=field(o,"r",3)
        color=field(o,"color",3)
        assert np.all((color>=0)&(color<=255)&(color==np.rint(color)))
        spec=field(o,"specCoeff",1)[:,0]
        if o.tag=="shape":
            origin=r+np.einsum("ni,nij->nj",field(o,"r_shape",3),T)
            e1=unit(field(o,"lengthDir",3))
            wd=field(o,"widthDir",3).copy()
            parallel=np.sum(np.cross(e1,wd)**2,axis=1)<=1e-6
            wd[parallel]=np.where((abs(e1[parallel,0])>1e-6)[:,None],[0.,1.,0.],[1.,0.,0.])
            e3=unit(np.cross(e1,wd)); e2=np.cross(e3,e1)
            axes=np.stack((e1,e2,e3),axis=1)@T
            dims=np.column_stack([field(o,k,1)[:,0] for k in ("length","width","height")])
            assert np.isfinite(origin).all() and np.all(dims>0)
            scene[name]=dict(id=name,kind=o.findtext("type"),origin=origin,axes=axes,dims=dims,
                             color=color,specular=spec,extra=field(o,"extra",1)[:,0])
        elif o.tag=="vector":
            coords=field(o,"coordinates",3)
            world=np.einsum("ni,nij->nj",coords,T)
            scene[name]=dict(id=name,kind="vector",origin=r,coordinates=coords,world_vector=world,
                color=color,specular=spec,quantity=field(o,"quantity",1)[:,0],
                head_at_origin=field(o,"headAtOrigin",1)[:,0],
                two_headed=field(o,"twoHeadedArrow",1)[:,0])
        else: raise ValueError("Unsupported visual type "+o.tag)
    return a,scene,inventory

for prefix in ("base","visual","gear"):
    for suffix in ("_res.mat","_visual.xml","_init.xml"):
        save(prefix+suffix)

a,empty,baseinfo=resolve("base")
b,scene,info=resolve("visual")
c,gears,gearinfo=resolve("gear")
assert len(empty)==0
assert set(scene)=={"blockShape","driverShape","springShape","floorShape","pullArrow","frictionArrow"},list(scene)
assert set(gears)=={"gear"}
t=b["time"]; tb=a["time"]
require_coverage(t, 19, .01, "visible stick-slip")
require_coverage(tb, 19, .01, "base stick-slip")
# Compare same ordered samples, retaining both sides of events.
assert t.shape==tb.shape,(t.shape,tb.shape)
time_delta=float(np.max(abs(t-tb)))
assert time_delta<2e-6,time_delta
physical=["x","velocity","pullForce","frictionForce","frictionMode","temperature","inputWork","mechanicalEnergy","heatEnergy"]
errs={k:float(np.max(abs(b[k]-a[k]))) for k in physical}
assert max(errs.values())<1e-5,errs
assert np.array_equal(b["frictionMode"],a["frictionMode"])
x=b["x"]; d=b["drive.s"]; mode=b["frictionMode"]
def err(actual,expect):
    e=float(np.max(abs(actual-expect)))
    assert e<1e-8,e
    return e
def vector(x,y=0,z=0):
    return np.column_stack((x,np.full(t.shape,y),np.full(t.shape,z)))
def start(o): return o["origin"]
def end(o): return o["origin"]+o["axes"][:,0,:]*o["dims"][:,0,None]
s=scene["springShape"]; block=scene["blockShape"]; driver=scene["driverShape"]
geometry={
 "block_center_m":err((start(block)+end(block))/2,vector(x,0.2)),
 "spring_to_block_m":err(start(s),end(block)),
 "spring_to_driver_m":err(end(s),start(driver)),
 "spring_length_m":err(s["dims"][:,0],0.75+d-x),
 "spring_windings":err(s["extra"],10),
 "block_RGB":err(block["color"],np.where((mode==1)[:,None],[230,145,35],[35,145,220])),
 "pull_N":err(scene["pullArrow"]["world_vector"],vector(b["pullForce"])),
 "friction_N":err(scene["frictionArrow"]["world_vector"],vector(-b["frictionForce"]))
}
for k in ("pullArrow","frictionArrow"):
    o=scene[k]
    assert np.all(o["quantity"]==1),o["quantity"]
    assert not np.any(o["head_at_origin"]) and not np.any(o["two_headed"])
assert len(np.unique(block["color"],axis=0))==2
assert np.ptp(s["dims"][:,0])>0.1
# Verify physical solution against analytical Coulomb stick-slip away from events.
first=3.; slip=(2*np.pi-2*np.arctan(2*.25/.25))/2
period=slip+2.; elapsed=np.maximum(t-first,0.)
cyc=np.floor(elapsed/period); tau=np.minimum(elapsed-cyc*period,slip)
xr=np.where(t<first,0.,cyc*.25*period+.25*tau+.25*(1-np.cos(2*tau))-.125*np.sin(2*tau))
vx=np.where((t>=first)&(elapsed-cyc*period<slip),.25*(1-np.cos(2*tau))+.5*np.sin(2*tau),0.)
assert np.max(abs(x-xr))<5e-5 and np.max(abs(b["velocity"]-vx))<5e-5
energy=float(np.max(abs(b["inputWork"]-b["mechanicalEnergy"]-b["heatEnergy"])))
assert energy<1e-5
keep=np.r_[t[:-1]!=t[1:],True]
tt,mm=t[keep],mode[keep]; ix=np.flatnonzero(mm[1:]!=mm[:-1])+1
assert len(ix)==8,(tt[ix],mm[ix])
events=[dict(time=float(tt[i]),mode=int(mm[i])) for i in ix]
pairs=[]
for i in np.flatnonzero(t[1:]==t[:-1]):
    if mode[i]!=mode[i+1]:
        pairs.append(dict(time=float(t[i]),incoming=int(i),outgoing=int(i+1),
            mode_before=int(mode[i]),mode_after=int(mode[i+1]),
            friction_before=float(b["frictionForce"][i]),friction_after=float(b["frictionForce"][i+1])))
# The exported gear pose uses independently checked native shaft motion.
g=gears["gear"]; tg=c["time"]; q=c["phi"]
require_coverage(tg, 3, .01, "gear animation")
assert g["kind"]=="gearwheel"
gear_checks={"angle_rad":err(q,0.2+2*tg),"angular_speed_rad_s":err(c["omega"],2.),
    "axis":err(g["axes"][:,0,:],np.tile([0,0,1],(len(tg),1))),
    "rotating_width_axis":err(g["axes"][:,1,:],np.column_stack((np.cos(q),np.sin(q),np.zeros_like(q)))),
    "teeth":err(g["extra"],12)}
def dump(prefix,data,objects,observables,events=None):
    payload={"time":data["time"].tolist(),"objects":[{k:(v.tolist() if isinstance(v,np.ndarray) else v)
        for k,v in o.items()} for o in objects.values()],
        "observables":{k:data[k].tolist() for k in observables},
        "source":"OpenModelica native visual XML + MAT","units":"SI",
        "events":events or []}
    (out/(prefix+"_scene.json")).write_text(json.dumps(payload,separators=(",",":"),allow_nan=False)+"\n")
dump("stick_slip",b,scene,physical,pairs)
dump("gear",c,gears,["phi","omega"])
result={"status":"PASS","stick_slip_samples":len(t),"base_samples":len(tb),"gear_samples":len(tg),
    "base_xml":baseinfo,"visual_xml":info,"gear_xml":gearinfo,
    "max_timestamp_difference_s":time_delta,"max_physical_differences":errs,
    "geometry_and_vector_errors":geometry,"spring_length_range_m":[float(s["dims"][:,0].min()),float(s["dims"][:,0].max())],
    "block_colours":np.unique(block["color"],axis=0).tolist(),"events":events,
    "recorded_event_side_pairs":pairs,"max_analytic_position_error_m":float(np.max(abs(x-xr))),
    "max_analytic_velocity_error_m_s":float(np.max(abs(b["velocity"]-vx))),
    "max_energy_residual_J":energy,"gear_checks":gear_checks}
(out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print(json.dumps(result))
