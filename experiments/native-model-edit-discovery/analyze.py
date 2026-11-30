"""Independent small-amplitude linear oscillator oracle; not a production solver."""
import csv, json, math, shutil
from pathlib import Path
out=Path("results")
summary={"stages":{},"metadata":{},"scope":"native API editing; horizontal 1D mass, ideal linear springs; no visual editor"}
for name,k in [("single",10),("parallel",40),("series",7.5),("edited",20)]:
    path=Path(name+"_res.csv")
    shutil.copyfile(path,out/path.name)
    with path.open(newline="") as f:
        rows=list(csv.DictReader(f))
    assert len(rows)>=301, (name,len(rows))
    t=[float(r["time"]) for r in rows]
    x=[float(r["body.s"]) for r in rows]
    v=[float(r["body.v"]) for r in rows]
    assert all(math.isfinite(z) for z in t+x+v)
    assert abs(t[0])<1e-8 and abs(t[-1]-3)<1e-8
    assert all(b>=a for a,b in zip(t,t[1:]))
    w=math.sqrt(k/2)
    err=max(abs(a-.1*math.cos(w*b)) for a,b in zip(x,t))
    verr=max(abs(a+.1*w*math.sin(w*b)) for a,b in zip(v,t))
    energy=max(abs(0.5*2*b*b+0.5*k*a*a-0.5*k*.1**2) for a,b in zip(x,v))
    assert err<2e-6 and verr<1e-5 and energy<1e-5,(name,err,verr,energy)
    native=json.loads((out/(name+"-model.json")).read_text())
    assert isinstance(native,dict) and native, name
    summary["stages"][name]={"samples":len(rows),"effective_k_N_per_m":k,"max_position_error_m":err,"max_velocity_error_m_per_s":verr,"max_energy_error_J":energy}
for name in ["Fixed","Mass","Spring","Damper"]:
    record={}
    for kind in ["instance","annotations"]:
        p=out/(name+"-"+kind+".json")
        try:
            obj=json.loads(p.read_text())
            record[kind]={"nonempty":bool(obj),"top_level_keys":sorted(obj) if isinstance(obj,dict) else None,"bytes":p.stat().st_size}
        except (ValueError,OSError) as e:
            record[kind]={"error":str(e)}
    summary["metadata"][name]=record
(out/"result.json").write_text(json.dumps(summary,indent=2)+"\n")
print(json.dumps(summary,indent=2))
