"""Convert verified OMC CSV to a schematic, synchronized Rerun recording."""
import csv, json, math, sys
from pathlib import Path
import numpy as np
import rerun as rr
import rerun.blueprint as rrb
from rerun.dataframe import load_recording

out=Path(sys.argv[1])
assert json.loads((out/"status.json").read_text())["exit_code"]==0
with (out/"trajectory.csv").open(newline="") as f:
    rows=list(csv.DictReader(f))
names=("time","q","v","a","tension","springForce","kinetic","springEnergy","gravityPotential","energy")
d={n:np.array([float(r[n]) for r in rows]) for n in names}
theta=math.pi/6
u=np.array([math.cos(theta),math.sin(theta)])
n=np.array([-math.sin(theta),math.cos(theta)])
tip=4*u; offset=.20; radius=.23
A=tip+offset*n; C=A-radius*n; B=C+np.array([radius,0])
anchor=.25*u+offset*n
# Physical xy has y upwards. Map to screen y down explicitly.
def screen(points):
    return np.asarray(points)*np.array([1.,-1.])
def line(path,points,color,radius=.018,static=False):
    rr.log("scene/"+path,rr.LineStrips2D([screen(points)],colors=[color],radii=radius),static=static)
def arrow(path,origin,vector,color):
    rr.log("scene/"+path,rr.Arrows2D(origins=[screen(origin)],vectors=[screen(vector)],colors=[color],radii=.018))
def rect(center,along,normal,hx,hy):
    return np.array([center-hx*along-hy*normal,center+hx*along-hy*normal,
        center+hx*along+hy*normal,center-hx*along+hy*normal,center-hx*along-hy*normal])
def chart(name,keys):
    return rrb.TimeSeriesView(origin="/signals",name=name,contents=["/signals/"+k for k in keys])
rr.init("SolLab wedge spring pulley",strict=True)
blueprint=rrb.Blueprint(rrb.Horizontal(
    rrb.Spatial2DView(origin="/scene",name="Wedge, spring, pulley"),
    rrb.Vertical(chart("Displacement (m)",["q"]),chart("Velocity (m/s)",["v"]),
        chart("Forces (N)",["tension","springForce"]),
        chart("Energy relative to release (J)",["kinetic","springEnergy","gravityPotential","energy"]),
        rrb.TextDocumentView(origin="/state",name="Physical state")),
    column_shares=[1.2,1.0]),collapse_panels=True)
path=out/"wedge-spring-pulley.rrd"
rr.save(path,default_blueprint=blueprint)
line("wedge",[[0,0],tip,[tip[0],0],[0,0]],[130,150,175],.025,True)
line("floor",[[-.25,0],[4.65,0]],[115,125,135],.012,True)
ang=np.linspace(0,2*math.pi,100)
line("pulley_rim",C+radius*np.column_stack((np.cos(ang),np.sin(ang))),[180,190,200],.025,True)
line("spring_anchor",[anchor-.13*n,anchor+.13*n],[170,180,190],.025,True)
arcang=np.linspace(theta+math.pi/2,0,64)
arc=C+radius*np.column_stack((np.cos(arcang),np.sin(arcang)))
rope_lengths=[]; spring_extensions=[]
for i,t in enumerate(d["time"]):
    q=d["q"][i]; v=d["v"][i]; T=d["tension"][i]; F=d["springForce"][i]
    rr.set_time("sample",sequence=i)
    rr.set_time("simulation_time",duration=float(t))
    p=(1.5+q)*u+offset*n
    back=p-.25*u; front=p+.25*u
    htop=B+np.array([0.,-.55-q]); hcenter=htop+np.array([0.,-.20])
    # All lengths of straight rope and ideal circular arc follow the taut-rope constraint.
    rope_lengths.append(np.linalg.norm(A-front)+radius*(theta+math.pi/2)+np.linalg.norm(B-htop))
    spring_extensions.append(np.linalg.norm(back-anchor)-1.)
    line("incline_block",rect(p,u,n,.25,.16),[80,160,240],.045)
    line("hanging_block",rect(hcenter,np.array([1.,0.]),np.array([0.,1.]),.18,.20),[240,125,90],.045)
    line("rope",np.vstack((front,A,arc[1:-1],B,htop)),[220,220,225],.012)
    s=np.linspace(0,1,145)
    coil=anchor+s[:,None]*(back-anchor)+(.075*np.sin(2*math.pi*12*s))[:,None]*n
    line("spring",coil,[245,190,70],.017)
    # Schematic ideal massless pulley rotates without affecting dynamics.
    phi=-q/radius
    line("pulley_marker",[C,C+.8*radius*np.array([math.cos(phi),math.sin(phi)])],[90,180,255],.018)
    arrow("tension_on_block",p+.36*n,.035*T*u,[75,220,145])
    arrow("spring_on_block",p+.52*n,-.035*F*u,[245,190,70])
    arrow("gravity_parallel",p+.68*n,-.035*2*9.81*math.sin(theta)*u,[235,90,100])
    arrow("tension_on_hanging",hcenter+np.array([.29,0]),np.array([0,.035*T]),[75,220,145])
    arrow("gravity_hanging",hcenter+np.array([.45,0]),np.array([0,-.035*1.5*9.81]),[235,90,100])
    for key,vals in d.items():
        rr.log("signals/"+key,rr.Scalars(float(vals[i])))
    rr.log("state",rr.TextDocument(
        f"Time {t:.3f} s | sample {i}\n"
        f"Incline mass 2 kg (blue); hanging mass 1.5 kg (orange)\n"
        f"q={q:.5f} m; v={v:.5f} m/s; a={d['a'][i]:.5f} m/s²\n"
        f"Spring force={F:.4f} N; tension={T:.4f} N\n"
        "Green: tension; yellow: spring; red: parallel gravity / hanging weight.\n"
        "Force arrows displaced for clarity; scale 0.035 m/N. Normal force omitted.\n"
        "Fixed frictionless incline; ideal taut rope and pulley. Schematic spring and blocks."))
rr.disconnect()
rope_error=float(np.max(np.abs(np.array(rope_lengths)-rope_lengths[0])))
extension_error=float(np.max(np.abs(np.array(spring_extensions)-d["q"])))
assert rope_error<1e-10 and extension_error<1e-10
rec=load_recording(path)
tab=rec.view(index="sample",contents="/signals/**").select().read_all()
assert tab.num_rows==len(rows) and tab["sample"].to_pylist()==list(range(len(rows)))
for k,v in d.items():
    fields=[x for x in tab.column_names if x.startswith("/signals/"+k+":")]
    assert len(fields)==1,(k,fields)
    assert np.array_equal(np.asarray(tab[fields[0]].to_pylist(),dtype=float).reshape(-1),v),k
result={"sdk":rr.__version__,"sample_rows":len(rows),"scalar_channels_exact":len(d),
        "max_rope_length_variation_m":rope_error,"max_spring_extension_mapping_error_m":extension_error,
        "recording_bytes":path.stat().st_size}
(out/"rerun-verification.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result))
