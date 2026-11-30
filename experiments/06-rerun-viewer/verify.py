"""Read back RRD through Rerun's own dataframe API; compare source scalar channels."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
import rerun as rr
from rerun.dataframe import load_recording
from record import read_scene,signals
name=sys.argv[1]; inputs=Path(sys.argv[2]); out=Path(sys.argv[3])
d=read_scene(name,inputs); vals=signals(name,d); rec=load_recording(out/(name+".rrd"))
view=rec.view(index="sample",contents="/signals/**")
tab=view.select().read_all()
assert tab.num_rows==len(d["time"]),(tab.num_rows,len(d["time"]))
assert tab["sample"].to_pylist()==list(range(len(d["time"])))
err={}
for k,v in vals.items():
    names=[n for n in tab.column_names if n.startswith("/signals/"+k+":")]
    assert len(names)==1,(k,names,tab.column_names)
    raw=tab[names[0]].to_pylist()
    actual=np.asarray(raw,dtype=float).reshape(-1)
    expected=np.asarray(v,dtype=float)
    assert np.array_equal(actual,expected),(k,actual,expected)
    err[k]=float(np.max(abs(actual-expected)))
geo=rec.view(index="sample",contents="/world/**").select().read_all()
assert geo.num_rows==len(d["time"]) and geo["sample"].to_pylist()==list(range(len(d["time"])))
# Verify that each entity has a component present at every sample.
entities={}
geometry_errors={}
def channel(fields,suffix):
    matches=[k for k in fields if k.endswith(":"+suffix)]
    assert len(matches)==1,(suffix,matches)
    return geo[matches[0]].to_pylist()
def read(fields,suffix,n):
    return np.asarray(channel(fields,suffix),dtype=float).reshape(len(d["time"]),n)
def compare(actual,expected):
    return float(np.max(abs(actual-expected)))
for o in d["objects"]:
    fields=[n for n in geo.column_names if n.startswith("/world/"+o["id"]+":")]
    assert fields,(o["id"],geo.column_names)
    counts={k:geo[k].null_count for k in fields}
    assert any(c==0 for c in counts.values()),(o["id"],counts)
    assert all(c==0 for c in counts.values())
    entities[o["id"]]=counts
    p=np.asarray(o["origin"]); kind=o["kind"]
    e={}
    if kind in ("box","cylinder"):
        axes=np.asarray(o["axes"]); dims=np.asarray(o["dims"]); L=dims[:,0]
        centers=read(fields,"centers",3)
        q=read(fields,"quaternions",4)
        mat=Rotation.from_quat(q).as_matrix()
        axis=mat[:,:,0 if kind=="box" else 2]
        length=2*read(fields,"half_sizes",3)[:,0] if kind=="box" else read(fields,"lengths",1)[:,0]
        e["origin_m"]=compare(centers-.5*length[:,None]*axis,p)
        e["end_m"]=compare(centers+.5*length[:,None]*axis,p+L[:,None]*axes[:,0])
        if kind=="box":
            e["size_m"]=compare(2*read(fields,"half_sizes",3),dims)
            e["basis"]=compare(mat,axes.transpose(0,2,1))
        else:
            e["length_m"]=compare(length,L)
            e["radius_m"]=compare(read(fields,"radii",1)[:,0],dims[:,1]/2)
            e["basis"]=compare(mat,axes[:,[1,2,0],:].transpose(0,2,1))
    elif kind=="vector":
        e["origin_m"]=compare(read(fields,"origins",3),p)
        e["scaled_vector_m"]=compare(read(fields,"vectors",3),.2*np.asarray(o["world_vector"]))
    elif kind=="spring":
        strips=channel(fields,"strips")
        first=np.asarray([row[0][0] for row in strips]); last=np.asarray([row[0][-1] for row in strips])
        L=np.asarray(o["dims"])[:,0]; axes=np.asarray(o["axes"])
        e["origin_m"]=compare(first,p); e["end_m"]=compare(last,p+L[:,None]*axes[:,0])
    # Gear is a schematic line outline; component presence was verified above.
    if e:
        assert max(e.values())<2e-6,(o["id"],e)
        geometry_errors[o["id"]]=e
temporal=rec.view(index="simulation_time",contents="/signals/time_s").select().read_all()
result={"scene":name,"sdk":rr.__version__,"sample_rows":tab.num_rows,"exact_scalar_channels":len(err),
        "scalar_max_errors":err,"geometry_entities":entities,"geometry_readback_max_errors":geometry_errors,
        "duration_timeline_unique_rows":temporal.num_rows,
        "exact_source_time_unique":len(set(d["time"])),
        "duration_timeline_rows_lost_for_unique_time_query":tab.num_rows-temporal.num_rows,
        "file_bytes":(out/(name+".rrd")).stat().st_size}
(out/(name+"-verification.json")).write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result))
