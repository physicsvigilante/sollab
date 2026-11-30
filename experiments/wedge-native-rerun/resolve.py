"""Experiment-local reuse of the validated XML/MAT subset from exploration 05."""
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

