"""Temporary Rerun adapter for verified OMC resolved-scene data. No new physics."""
import json, sys, time, zipfile
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
import rerun as rr
import rerun.blueprint as rrb

def read_scene(name, inputs):
    archive, member = {
        "pendulum": ("pendulum.zip", "resolved_scene.json"),
        "stick_slip": ("primitives.zip", "stick_slip_scene.json"),
        "gear": ("primitives.zip", "gear_scene.json"),
    }[name]
    with zipfile.ZipFile(inputs / archive) as z:
        return json.loads(z.read(member))

def geometry(obj, i):
    """Map native origins/axes to existing viewer primitives; reject other kinds."""
    color=np.asarray(obj["color"][i],dtype=np.uint8)
    p=np.asarray(obj["origin"][i])
    kind=obj["kind"]
    if kind=="vector":
        assert obj["quantity"][i]==1 and not obj["head_at_origin"][i] and not obj["two_headed"][i]
        return rr.Arrows3D(origins=[p],vectors=[0.2*np.asarray(obj["world_vector"][i])],colors=[color],radii=0.025)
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
    if kind=="gearwheel":
        # A schematic tooth outline (not involute profile or tooth contact).
        n=int(obj["extra"][i]); assert n>0 and abs(W-H)<1e-12
        u=np.arange(4*n+1)*2*np.pi/(4*n)
        radius=(W/2)*np.resize([.83,1.,1.,.83],len(u))
        local=np.column_stack((np.zeros_like(u),radius*np.cos(u),radius*np.sin(u)))
        a=p+local@axes; b=a+L*axes[0]
        strips=[a,b]+[np.stack((a[j],b[j])) for j in range(0,4*n,4)]
        strips.append(np.stack((center,center+(W/2)*axes[1])))
        return rr.LineStrips3D(strips,colors=[color],radii=0.006)
    raise ValueError("Unsupported shape: "+kind)

def signals(name,d):
    result={"time_s":d["time"],**d.get("observables",{})}
    if name=="pendulum":
        for obj in d["objects"]:
            if obj["kind"]=="box":
                p=np.asarray(obj["origin"]); a=np.asarray(obj["axes"]); L=np.asarray(obj["dims"])[:,0]
                tip=p+L[:,None]*a[:,0,:]
                for j,axis in enumerate("xyz"):
                    result[obj["id"].split(".")[0]+"_end_"+axis+"_m"]=tip[:,j].tolist()
    return result

def record(name,inputs,out):
    d=read_scene(name,inputs); t=np.array(d["time"])
    vals=signals(name,d)
    rr.init("sollab_"+name,strict=True)
    views=[rrb.Spatial3DView(origin="/world",name="Native geometry")]
    if name=="stick_slip":
        charts=rrb.Vertical(
            rrb.TimeSeriesView(origin="/signals",contents=["/signals/pullForce","/signals/frictionForce"],name="Force magnitudes (N)"),
            rrb.TimeSeriesView(origin="/signals",contents=["/signals/inputWork","/signals/mechanicalEnergy","/signals/heatEnergy"],name="Energy (J)"),
            rrb.TimeSeriesView(origin="/signals",contents=["/signals/x"],name="Position (m)"),
            rrb.TextDocumentView(origin="/state",name="Recorded sample"))
    elif name=="gear":
        charts=rrb.Vertical(rrb.TimeSeriesView(origin="/signals",contents=["/signals/phi"],name="Angle (rad)"),
                            rrb.TimeSeriesView(origin="/signals",contents=["/signals/omega"],name="Angular speed (rad/s)"),
                            rrb.TextDocumentView(origin="/state",name="Recorded sample"))
    else:
        charts=rrb.Vertical(rrb.TimeSeriesView(origin="/signals",contents=["/signals/**","- /signals/time_s"],name="Link endpoints (m)"),
                            rrb.TextDocumentView(origin="/state",name="Recorded sample"))
    rr.save(out/(name+".rrd"),default_blueprint=rrb.Blueprint(rrb.Horizontal(views[0],charts,column_shares=[1.3,1.0]),collapse_panels=True))
    rr.log("world",rr.ViewCoordinates.RIGHT_HAND_Y_UP,static=True)
    start=time.perf_counter()
    for i,ti in enumerate(t):
        rr.set_time("sample",sequence=i) # unique exact row, including duplicates
        rr.set_time("simulation_time",duration=float(ti)) # rounded to integer nanoseconds
        for o in d["objects"]:
            rr.log("world/"+o["id"],geometry(o,i))
        for k,v in vals.items():
            rr.log("signals/"+k,rr.Scalars(float(v[i])))
        body=[f"sample {i} / {len(t)-1}",f"t = {ti:.17g} s"]
        if name=="stick_slip":
            body += [f"frictionMode = {int(vals['frictionMode'][i])}",
                     f"x = {vals['x'][i]:.9g} m, v = {vals['velocity'][i]:.9g} m/s",
                     f"pull = {vals['pullForce'][i]:.9g} N",
                     f"friction magnitude = {vals['frictionForce'][i]:.9g} N",
                     "Force vectors: 0.2 m/N; displaced origins. Blue stuck / amber sliding.",
                     "Use 'sample' timeline to inspect exact rows, including event sides."]
        rr.log("state",rr.TextDocument("\n".join(body)))
    rr.disconnect()
    print(name,"wrote",len(t),"samples in",round(time.perf_counter()-start,3),"s")

if __name__=="__main__":
    record(sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3]))
