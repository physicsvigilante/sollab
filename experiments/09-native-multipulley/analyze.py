"""Inspect real OMC visual XML and test its result bindings, not a general renderer."""
import collections
import json
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy.io import loadmat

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


import math
(out/"web").mkdir(exist_ok=True)
for prefix in ("two","four","six","bare"):
    for suffix in ("_res.mat","_visual.xml","_init.xml"):
        save(prefix+suffix)
base,empty,baseinfo=resolve("bare")
assert not empty
physical=["q","sFree","v","vFree","a","aFree","tension","supportForce","ropeLength","energyResidual"]
cases=[]
for name,n in (("two",1),("four",2),("six",3)):
    d,scene,info=resolve(name)
    t=d["time"]
    M,g,R,H,y0,z0=4.,9.81,.28,3.2,1.3,2.65
    m=4.4/(2*n)
    acc=(2*n*m-M)*g/(M+(2*n)**2*m)
    tension=m*(g-2*n*acc)
    q=d["q"]; v=d["v"]; z=z0+d["sFree"]; y=y0+q
    assert len(t)>=201 and abs(t[-1]-2)<1e-10
    def error(got,want):
        return float(np.max(abs(np.asarray(got)-np.asarray(want))))
    physics={"q_m":error(q,.5*acc*t*t),"sFree_m":error(d["sFree"],-2*n*q),
      "v_m_s":error(v,acc*t),"vFree_m_s":error(d["vFree"],-2*n*v),
      "a_m_s2":error(d["a"],acc),"aFree_m_s2":error(d["aFree"],-2*n*acc),
      "tension_N":error(d["tension"],tension),"support_N":error(d["supportForce"],2*n*tension),
      "rope_length_m":error(d["ropeLength"],d["ropeLength"][0]),
      "energy_J":error(d["energyResidual"],0)}
    assert max(physics.values())<1e-6,physics
    assert np.min(d["tension"])>0 and np.max(y)<H-2*R and np.max(z)<H
    assert len(scene)==32*n+6,(name,len(scene),list(scene))
    def vec(x,yy,zz=0):
        return np.column_stack([np.broadcast_to(k,t.shape) for k in (x,yy,zz)])
    def obj(key):
        return scene["visuals."+key]
    def ends(key):
        o=obj(key)
        return o["origin"],o["origin"]+o["axes"][:,0,:]*o["dims"][:,0,None]
    geometry={}
    def check(key,expected_a,expected_b):
        A,B=ends(key)
        geometry[key]=max(error(A,expected_a),error(B,expected_b))
        assert geometry[key]<1e-8,(name,key,geometry[key])
        return A,B
    path=[]
    for i in range(1,n+1):
        cx=(4*i-3)*R; fx=(4*i-1)*R
        path.append(check(f"leg[{2*i-1}].tube",vec(cx-R,H),vec(cx-R,y)))
        for j in range(1,13):
            p0=math.pi*(j-1)/12;p1=math.pi*j/12
            path.append(check(f"lowerArc[{i},{j}].tube",vec(cx-R*math.cos(p0),y-R*math.sin(p0)),vec(cx-R*math.cos(p1),y-R*math.sin(p1))))
        path.append(check(f"leg[{2*i}].tube",vec(cx+R,y),vec(cx+R,H)))
        for j in range(1,13):
            p0=math.pi*(j-1)/12;p1=math.pi*j/12
            path.append(check(f"upperArc[{i},{j}].tube",vec(fx-R*math.cos(p0),H+R*math.sin(p0)),vec(fx-R*math.cos(p1),H+R*math.sin(p1))))
        for label,xx,yy,angle in (("lower",cx,y,(2*i-1)*q/R),("upper",fx,H,-2*i*q/R)):
            check(f"{label}[{i}].disc",vec(xx,yy,-.07),vec(xx,yy,.07))
            check(f"{label}[{i}].marker",vec(xx,yy,.08),
                  vec(xx+.82*R*np.cos(angle),yy+.82*R*np.sin(angle),.08))
    path.append(check(f"leg[{2*n+1}].tube",vec(4*n*R,H),vec(4*n*R,z)))
    continuity=max(error(path[j][1],path[j+1][0]) for j in range(len(path)-1))
    assert continuity<1e-8
    # Chord lengths are display approximations, not the physical arc lengths.
    drawn=sum(np.linalg.norm(B-A,axis=1) for A,B in path)
    expected_shortfall=2*n*(math.pi*R-24*R*math.sin(math.pi/24))
    assert error(d["ropeLength"]-drawn,expected_shortfall)<1e-8
    # Independently verify rigid attachment and load position on the same geometry.
    free=obj("freeBlock"); carrier=obj("carrier"); block=obj("loadBlock")
    assert error(free["origin"][:,1]+free["dims"][:,1]/2,z)<1e-8
    assert error(block["origin"][:,1],y-R-.45)<1e-8
    assert error(carrier["origin"][:,1],y-R-.16)<1e-8
    compare=None
    if n==2:
        assert np.array_equal(base["time"],t)
        compare={k:error(base[k],d[k]) for k in physical}
        assert max(compare.values())<1e-10,compare
    xml=(out/(name+"_visual.xml")).read_text()
    root=ET.fromstring(xml)
    refs=sorted({a.text.strip() for a in root.iter("cref")})
    # Direct native XML and MAT columns for the official browser core.
    columns={k:(d[k][:1] if np.ptp(d[k])==0 else d[k]).tolist() for k in refs}
    payload={"xml":xml,"time":t.tolist(),"cols":columns,
             "observables":{k:d[k].tolist() for k in physical},
             "n":n,"mass_load":M,"mass_free":m}
    (out/"web"/(name+".json")).write_text(json.dumps(payload,separators=(",",":"),allow_nan=False))
    cases.append({"case":name,"ratio":2*n,"samples":len(t),"native_shapes":len(scene),
      "resolved_references":len(refs),"max_geometry_error_m":max(geometry.values()),
      "max_rope_join_error_m":continuity,"chord_shortfall_m":expected_shortfall,
      "acceleration_m_s2":acc,"tension_N":tension,"load_travel_m":float(q[-1]),
      "free_travel_m":float(-d["sFree"][-1]),"max_physics_errors":physics,
      "visual_on_off_difference":compare})
result={"status":"PASS","cases":cases,"bare_shapes":len(empty)}
(out/"result.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result))
