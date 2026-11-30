"""Problem-independent Rerun adapter for the already-tested shape subset."""
import json,sys,re
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
import rerun as rr
import rerun.blueprint as rrb
from rerun.dataframe import load_recording

def geometry(obj, i):
    """Map native origins/axes to existing viewer primitives; reject other kinds."""
    color=np.asarray(obj["color"][i],dtype=np.uint8)
    p=np.asarray(obj["origin"][i])
    kind=obj["kind"]
    if kind=="vector":
        assert obj["quantity"][i]==1 and not obj["head_at_origin"][i] and not obj["two_headed"][i]
        return rr.Arrows3D(origins=[p],vectors=[0.035*np.asarray(obj["world_vector"][i])],colors=[color],radii=0.018)
    axes=np.asarray(obj["axes"][i])
    L,W,H=obj["dims"][i]
    center=p+0.5*L*axes[0]
    if kind=="box":
        q=Rotation.from_matrix(axes.T).as_quat()
        return rr.Boxes3D(centers=[center],half_sizes=[[L/2,W/2,H/2]],quaternions=[q],colors=[color],fill_mode="Solid")
    if kind=="cylinder":
        assert abs(W-H)<1e-12
        q=Rotation.from_matrix(axes[[1,2,0]].T).as_quat()
        return rr.Cylinders3D(centers=[center],lengths=[L],radii=[W/2],quaternions=[q],colors=[color],fill_mode="Solid")
    if kind=="spring":
        # Schematic centerline: 10 windings in this fixture, true axial endpoints.
        # Radius convention chosen as W/2, line radius H/4; not OMEdit-equivalent.
        n=int(obj["extra"][i]); assert n>0
        u=np.linspace(0.,1.,n*20+1); angle=2*np.pi*n*u
        local=np.column_stack((L*u,(W/2)*np.sin(angle),(W/2)*np.cos(angle)))
        coil=p+local@axes
        points=np.vstack((p,coil,p+L*axes[0]))
        return rr.LineStrips3D([points],colors=[color],radii=H/4)
    raise ValueError("Unsupported shape: "+kind)

out=Path(sys.argv[1]); assert json.loads((out/"status.json").read_text())["exit_code"]==0
d=json.loads((out/"resolved_scene.json").read_text()); t=d["time"]; vals={"time_s":t,**d["observables"]}
assert "time_s" not in d["observables"]
def safe_names(names):
    m={k:re.sub(r"[^A-Za-z0-9_]","_",k) for k in names}
    assert len(set(m.values()))==len(m),m
    return m
entity_names=safe_names([o["id"] for o in d["objects"]])
signal_names=safe_names(vals)
(out/"entity-names.json").write_text(json.dumps({"objects":entity_names,"signals":signal_names},indent=2)+"\n")
# Group like units; do not put unlike or unknown units on the same axis.
groups={}
for k,u in d["observable_units"].items():
    groups.setdefault(("unit",u) if u else ("unknown",k),[]).append(k)
views=[rrb.TimeSeriesView(origin="/signals",name=(u if kind=="unit" else u+" (unit unspecified)"),
    contents=["/signals/"+signal_names[k] for k in keys]) for (kind,u),keys in groups.items()]
rr.init(d["model"],strict=True)
path=out/"recording.rrd"
rr.save(path,default_blueprint=rrb.Blueprint(rrb.Horizontal(
    rrb.Spatial3DView(origin="/world",name="Native Modelica geometry"),
    rrb.Vertical(*views,rrb.TextDocumentView(origin="/state",name="Recorded outputs")),
    column_shares=[1.3,1.0]),collapse_panels=True))
rr.log("world",rr.ViewCoordinates.RIGHT_HAND_Y_UP,static=True)
for i,ti in enumerate(t):
    rr.set_time("sample",sequence=i); rr.set_time("simulation_time",duration=float(ti))
    for o in d["objects"]: rr.log("world/"+entity_names[o["id"]],geometry(o,i))
    for k,v in vals.items(): rr.log("signals/"+signal_names[k],rr.Scalars(float(v[i])))
    lines=[d["model"],f"t={ti:.6g} s | sample={i}"]
    lines.extend(f"{k} = {vals[k][i]:.6g} {u}" for k,u in d["observable_units"].items())
    if any(o["kind"]=="vector" for o in d["objects"]):
        lines.append("Force arrow scale: 0.035 m/N; use native origins.")
    rr.log("state",rr.TextDocument("\n".join(lines)))
rr.disconnect()
rec=load_recording(path)
tab=rec.view(index="sample",contents="/signals/**").select().read_all()
assert tab.num_rows==len(t) and tab["sample"].to_pylist()==list(range(len(t)))
for k,v in vals.items():
    fields=[x for x in tab.column_names if x.startswith("/signals/"+signal_names[k]+":")]
    assert len(fields)==1 and np.array_equal(np.asarray(tab[fields[0]].to_pylist(),dtype=float).reshape(-1),v),k
geo=rec.view(index="sample",contents="/world/**").select().read_all()
assert geo.num_rows==len(t)
geometry_errors={}
def channel(fields,suffix):
    matches=[k for k in fields if k.endswith(":"+suffix)]
    assert len(matches)==1,(suffix,matches)
    return geo[matches[0]].to_pylist()
def read(fields,suffix,n): return np.asarray(channel(fields,suffix),dtype=float).reshape(len(t),n)
def err(a,b): return float(np.max(np.abs(a-b)))
for o in d["objects"]:
    fields=[k for k in geo.column_names if k.startswith("/world/"+entity_names[o["id"]]+":")]
    assert fields and all(geo[k].null_count==0 for k in fields),(o["id"],fields,{k:geo[k].null_count for k in fields},geo.column_names)
    p=np.asarray(o["origin"]); kind=o["kind"]
    if kind in ("box","cylinder"):
        axes=np.asarray(o["axes"]); dims=np.asarray(o["dims"]); L=dims[:,0]
        centers=read(fields,"centers",3); mat=Rotation.from_quat(read(fields,"quaternions",4)).as_matrix()
        axis=mat[:,:,0 if kind=="box" else 2]
        length=2*read(fields,"half_sizes",3)[:,0] if kind=="box" else read(fields,"lengths",1)[:,0]
        e=max(err(centers-.5*length[:,None]*axis,p),err(centers+.5*length[:,None]*axis,p+L[:,None]*axes[:,0]))
    elif kind=="vector":
        e=max(err(read(fields,"origins",3),p),err(read(fields,"vectors",3),.035*np.asarray(o["world_vector"])))
    elif kind=="spring":
        strips=channel(fields,"strips"); first=np.asarray([row[0][0] for row in strips]); last=np.asarray([row[0][-1] for row in strips])
        e=max(err(first,p),err(last,p+np.asarray(o["dims"])[:,0,None]*np.asarray(o["axes"])[:,0,:]))
    else: raise ValueError(kind)
    assert e<2e-6,(o["id"],e)
    geometry_errors[o["id"]]=e

result={"model":d["model"],"samples":len(t),"exact_scalar_channels":len(vals),"visual_entities":len(geometry_errors),
 "max_geometry_readback_error":max(geometry_errors.values()),"recording_bytes":path.stat().st_size,"sdk":rr.__version__,
 "automatic_chart_groups":[{"unit":u if kind=="unit" else None,"signals":keys} for (kind,u),keys in groups.items()]}
(out/"rerun-verification.json").write_text(json.dumps(result,indent=2)+"\n"); print(json.dumps(result))
