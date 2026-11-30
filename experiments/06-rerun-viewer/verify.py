"""Read back RRD through Rerun's own dataframe API; compare source scalar channels."""
import json,sys
from pathlib import Path
import numpy as np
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
for o in d["objects"]:
    fields=[n for n in geo.column_names if n.startswith("/world/"+o["id"]+":")]
    assert fields,(o["id"],geo.column_names)
    counts={k:geo[k].null_count for k in fields}
    assert any(c==0 for c in counts.values()),(o["id"],counts)
    entities[o["id"]]=counts
temporal=rec.view(index="simulation_time",contents="/signals/time_s").select().read_all()
result={"scene":name,"sdk":rr.__version__,"sample_rows":tab.num_rows,"exact_scalar_channels":len(err),
        "scalar_max_errors":err,"geometry_entities":entities,
        "duration_timeline_unique_rows":temporal.num_rows,
        "exact_source_time_unique":len(set(d["time"])),
        "duration_timeline_rows_lost_for_unique_time_query":tab.num_rows-temporal.num_rows,
        "file_bytes":(out/(name+".rrd")).stat().st_size}
(out/(name+"-verification.json")).write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result))
