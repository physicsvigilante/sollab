"""Package existing OMC visual XML and signed MAT result columns; no geometry solver."""
import json
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.io import loadmat

out = Path("results")
web = out / "web"
web.mkdir(exist_ok=True)
fields = {"T":9,"r":3,"r_shape":3,"lengthDir":3,"widthDir":3,
          "length":1,"width":1,"height":1,"extra":1,"color":3,"specCoeff":1}
supported = {"box","sphere","cylinder","cone"}
def write(path, value):
    path.write_text(json.dumps(value,separators=(",",":"),allow_nan=False))
def export(matpath):
    prefix = matpath.name[:-8]
    assert prefix and all(c.isalnum() or c in "_-" for c in prefix), prefix
    xmlpath = Path(prefix+"_visual.xml")
    initpath = Path(prefix+"_init.xml")
    xml = xmlpath.read_text()
    root = ET.fromstring(xml)
    init = ET.parse(initpath).getroot()
    assert root.tag=="visualization" and len(root)>0, prefix
    mat = loadmat(matpath,chars_as_strings=False)
    info = mat["dataInfo"]
    names = ["".join(mat["name"][:,j]).strip(" "+chr(0)) for j in range(mat["name"].shape[1])]
    assert info.shape==(4,len(names)) and len(set(names))==len(names)
    idx = {name:j for j,name in enumerate(names)}
    time = mat["data_2"][0]
    assert len(time)>1 and np.isfinite(time).all() and np.all(np.diff(time)>=0)
    experiment = init.find("DefaultExperiment")
    for name,actual in (("startTime",time[0]),("stopTime",time[-1])):
        expected = float(experiment.get(name))
        assert abs(actual-expected)<=1e-10*max(1,abs(expected)), (prefix,name,actual,expected)
    cols = {}
    def series(name):
        if name=="time":
            return time
        if name not in cols:
            j = idx[name]
            ds,i = map(int,info[:2,j])
            assert ds in (1,2) and i!=0,(prefix,name,ds,i)
            a = mat["data_"+str(ds)][abs(i)-1]*np.sign(i)
            assert np.isfinite(a).all(),(prefix,name)
            if ds==1:
                assert len(a)==2 and a[0]==a[1],name
                a = a[:1]
            else:
                assert a.shape==time.shape,name
                if np.all(a==a[0]):
                    a=a[:1]
            cols[name]=a
        return cols[name]
    def value(node):
        s=(node.text or "").strip()
        if node.tag=="cref":
            return series(s)
        if node.tag=="bconst":
            assert s in ("true","false")
            return np.array([float(s=="true")])
        assert node.tag in ("exp","enum"),node.tag
        a=float(s)
        assert np.isfinite(a),s
        return np.array([a])
    ids=set()
    warnings=[]
    for obj in root:
        assert obj.tag=="shape",f"{prefix}: unsupported native visual object {obj.tag}"
        kind=obj.findtext("type")
        ident=obj.findtext("ident")
        assert ident and ident not in ids and kind in supported,(prefix,ident,kind)
        ids.add(ident)
        for field,count in fields.items():
            nodes=list(obj.find(field))
            assert len(nodes)==count,(ident,field)
            vals=[value(node) for node in nodes]
            if field in ("length","width","height"):
                assert np.all(vals[0]>0),(ident,field)
            if field=="color":
                assert all(np.all((v>=0)&(v<=255)) for v in vals),ident
            if field=="extra" and np.any(vals[0]!=0):
                warnings.append(ident+": renderer may omit extra shape details")
    refs={n.text.strip() for n in root.iter("cref")}
    for key in refs:
        series(key)
    duplicate=np.flatnonzero(np.diff(time)==0)
    # Do not silently collapse different shape attributes at one timestamp.
    changed=[k for k in sorted(refs) if len(series(k))>1 and np.any(series(k)[duplicate]!=series(k)[duplicate+1])]
    assert not changed,("unsupported same-time visual jumps",changed[:8])
    metadata={v.get("name"):v for v in init.findall("./ModelVariables/ScalarVariable")}
    outputs=[k for k,v in metadata.items() if v.get("causality")=="output" and k in idx]
    if not outputs:
        outputs=[k for k,v in metadata.items() if v.get("classType")=="rSta" and k in idx]
    observables={}
    units={}
    for k in sorted(outputs)[:80]:
        v=metadata[k]
        scalar=next((c for c in v if c.tag in ("Real","Integer","Boolean","Enumeration")),None)
        if scalar is None:
            continue
        a=series(k)
        observables[k]=np.broadcast_to(a,time.shape).tolist()
        units[k]=scalar.get("unit","")
    if len(outputs)>80:
        warnings.append("Showing first 80 selected output/state channels.")
    if duplicate.size:
        warnings.append(f"{len(duplicate)} duplicate-time rows; no differing native shape attributes at those rows. Readouts use the latest recorded state.")
    item={"id":prefix,"title":init.get("modelName",prefix),"samples":len(time),
          "shapes":len(ids),"resolved_refs":len(refs),"duration_s":float(time[-1]-time[0]),"warnings":warnings}
    write(web/(prefix+".json"),dict(item,xml=xml,time=time.tolist(),cols={k:series(k).tolist() for k in sorted(refs)},
                                 observables=observables,units=units))
    for p in (matpath,xmlpath,initpath):
        shutil.copyfile(p,out/p.name)
    return item
paths=sorted(Path(".").glob("*_res.mat"))
assert paths,"No native MAT results"
assert {p.name[:-8] for p in paths}=={p.name[:-11] for p in Path(".").glob("*_visual.xml")},"Unpaired results and visual exports"
cases=[export(p) for p in paths]
write(web/"manifest.json",cases)
shutil.copyfile("preview-index.html",web/"index.html")
shutil.copyfile("preview-README.md",out/"README.md")
result={"status":"EXPORT_OK","scope":"native result/visual binding checks only, not a model-specific physics audit","cases":cases}
write(out/"result.json",result)
print(json.dumps(result))
