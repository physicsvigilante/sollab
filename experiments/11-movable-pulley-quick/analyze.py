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
for prefix in ("normal","swapped","bare"):
    for suffix in ("_res.mat","_visual.xml","_init.xml"):
        save(prefix+suffix)
base,empty,baseinfo=resolve("bare")
assert not empty
physical=[f"{k}{i}" for k in ("q","v","a") for i in ("A","P","B","C")]+["T1","T2","energyResidual"]
cases=[]
def err(got,want):
    return float(np.max(abs(np.asarray(got)-np.asarray(want))))
for name,mB,mC in (("normal",1.1,1.3),("swapped",1.3,1.1)):
    d,scene,info=resolve(name)
    t=d["time"]
    assert abs(t[-1]-1.2)<1e-10 and len(t)>=241
    mA,mP,g=3.0,.4,9.81
    # Independent full Newton force balance plus the two rope acceleration constraints.
    mat=np.array([[mA,0,0,0,-1,0],[0,mP,0,0,-1,2],[0,0,mB,0,0,-1],[0,0,0,mC,0,-1],[1,1,0,0,0,0],[0,-2,1,1,0,0]],float)
    expected=np.linalg.solve(mat,[-mA*g,-mP*g,-mB*g,-mC*g,0,0])
    errors={}
    for j,i in enumerate(("A","P","B","C")):
        errors["q"+i]=err(d["q"+i],.5*expected[j]*t*t)
        errors["v"+i]=err(d["v"+i],expected[j]*t)
        errors["a"+i]=err(d["a"+i],expected[j])
    errors.update(T1=err(d["T1"],expected[4]),T2=err(d["T2"],expected[5]),
        rope1_constraint=err(d["qA"]+d["qP"],0),
        rope2_constraint=err(d["qB"]+d["qC"]-2*d["qP"],0),
        energy=err(d["energyResidual"],0))
    assert max(errors.values())<1e-7,errors
    assert min(d["T1"].min(),d["T2"].min())>0
    H,R1,R2,P0,A0,B0,C0=3.8,.62,.38,2.5,2.5,1.55,1.55
    yP=P0+d["qP"]; yA=A0+d["qA"]; yB=B0+d["qB"]; yC=C0+d["qC"]
    assert min(np.min(H-yA),np.min(H-yP-R2-.15),np.min(yP-yB),np.min(yP-yC))>.2
    assert min(yA.min(),yB.min(),yC.min())>.4
    assert len(scene)==39,(len(scene),list(scene))
    def vec(x,y,z=0):
        return np.column_stack([np.broadcast_to(a,t.shape) for a in (x,y,z)])
    def obj(key): return scene["visuals."+key]
    def ends(key):
        o=obj(key);return o["origin"],o["origin"]+o["axes"][:,0,:]*o["dims"][:,0,None]
    geo={}
    def check(key,A,B):
        a,b=ends(key)
        geo[key]=max(err(a,A),err(b,B))
        assert geo[key]<1e-8,(key,geo[key])
        return a,b
    lengths={}; joins={}
    for tag,cx,cy,R,yl,yr,phi in (
      ("top",0,H,R1,yA,yP+R2+.15,-d["qA"]/R1),
      ("bottom",R1,yP,R2,yB,yC,(d["qP"]-d["qB"])/R2)):
        path=[check(tag+".leftLeg.tube",vec(cx-R,yl),vec(cx-R,cy))]
        for j in range(1,13):
            def p(i):
                a=math.pi*i/12
                return vec(cx-R*math.cos(a),cy+R*math.sin(a))
            path.append(check(f"{tag}.wrap[{j}].tube",p(j-1),p(j)))
        path.append(check(tag+".rightLeg.tube",vec(cx+R,cy),vec(cx+R,yr)))
        check(tag+".wheel.disc",vec(cx,cy,-.07),vec(cx,cy,.07))
        check(tag+".wheel.marker",vec(cx,cy,.08),vec(cx+.82*R*np.cos(phi),cy+.82*R*np.sin(phi),.08))
        joins[tag]=max(err(path[i][1],path[i+1][0]) for i in range(len(path)-1))
        drawn=sum(np.linalg.norm(B-A,axis=1) for A,B in path)
        exact=2*cy-yl-yr+math.pi*R
        assert err(exact,exact[0])<1e-8
        assert err(exact-drawn,math.pi*R-24*R*math.sin(math.pi/24))<1e-8
        lengths[tag]=float(exact[0])
    for tag,xx,yy in (("A",-R1,yA),("B",R1-R2,yB),("C",R1+R2,yC)):
        a,b=ends(tag+".solid")
        geo[tag+"_attachment"]=err((a+b)/2+vec(0,.2),vec(xx,yy))
        assert geo[tag+"_attachment"]<1e-8
    check("hangerEye.tube",vec(R1,yP+R2+.15,-.15),vec(R1,yP+R2+.15,0))
    check("hanger.tube",vec(R1,yP,-.15),vec(R1,yP+R2+.15,-.15))
    comparison=None
    if name=="normal":
        assert np.array_equal(base["time"],t)
        comparison=max(err(base[k],d[k]) for k in physical)
        assert comparison<1e-8,comparison
    xml=(out/(name+"_visual.xml")).read_text()
    refs=sorted({a.text.strip() for a in ET.fromstring(xml).iter("cref")})
    payload={"xml":xml,"time":t.tolist(),"cols":{k:(d[k][:1] if np.ptp(d[k])==0 else d[k]).tolist() for k in refs},
        "observables":{k:d[k].tolist() for k in physical},"masses":[mA,mP,mB,mC]}
    (out/"web"/(name+".json")).write_text(json.dumps(payload,separators=(",",":"),allow_nan=False))
    cases.append(dict(case=name,samples=len(t),native_shapes=len(scene),resolved_refs=len(refs),
        accelerations=dict(zip(("A","P","B","C"),expected[:4].tolist())),
        tensions=expected[4:].tolist(),final_displacements={i:float(d["q"+i][-1]) for i in ("A","P","B","C")},
        physical_max_errors=errors,rope_lengths_m=lengths,rope_join_error_m=max(joins.values()),
        geometry_max_error_m=max(geo.values()),visual_on_off_max_difference=comparison))
result={"status":"PASS","cases":cases,"bare_shapes":len(empty)}
(out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print(json.dumps(result))

shutil.copyfile("index.html",out/"web"/"index.html")
