"""Native contact and rough-impact acceptance checks. Run build.py first."""
import runpy
import subprocess
import sys
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.io import loadmat
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_toolchain import environment, require_effective_overrides, require_overrides_applied
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "m3-native-analysis"))
from trajectory_checks import require_logged_coverage
from sollab_analysis import energy_ledger

root = Path(sys.argv[1]).resolve()


def run(case, tag, params=None, *, refuse=False, linear=False, step=None):
    dest = root / case
    mat = dest / (tag + ".mat")
    args = [dest / (case+".exe"), "-r="+str(mat)]
    if params:
        args.append("-override="+",".join(f"{k}={v:.17g}" for k,v in params.items()))
    if step is not None:
        args.append(f"-stepSize={step}")
    if linear:
        args.append("-l=0")
    result = subprocess.run(args, cwd=dest, env=environment(), capture_output=True, text=True, timeout=60)
    log = result.stdout+result.stderr
    require_overrides_applied(log)
    if refuse:
        assert result.returncode and "PointLinePort starts behind line" in log, log
        return
    assert result.returncode == 0 and "simulation finished successfully" in log, log
    require_effective_overrides(mat, params)
    data = loadmat(mat, chars_as_strings=False)
    names = ["".join(col).strip() for col in data["name"].T]
    index = dict(zip(names, data["dataInfo"][:2].T))
    def read(name):
        if name == "time":
            return data["data_2"][0]
        table, row = index[name]
        values = data[f"data_{table}"][abs(row)-1].astype(float)*np.sign(row)
        return values if table==2 else np.full(data["data_2"].shape[1],values[0])
    time = read("time")
    if linear:  # -l=0 requests a snapshot and exits at initialization.
        assert time.size and np.all(time == 0), f"{tag}: expected a t=0 linearization"
    else:
        require_logged_coverage(time, .2, step if step is not None else .00002, tag, log)
    return read, mat


def restitution(beta):
    # Independent reference for the clipped linear MSL law in scaled compression/time.
    def rhs(t, state):
        x, v = state
        spring = max(x, 0)
        return [v, -spring-np.clip(beta*v, -spring, spring)]
    def release(t, state):
        return state[0]
    release.direction = -1
    release.terminal = True
    sol = solve_ivp(rhs, (0,10), (0,1), events=release, rtol=1e-11, atol=1e-13)
    return -sol.y_events[0][0,1]


def bounce(case, tag, slope, k=2e5, *, offset=0., spin=0., d=None):
    nx, ny = -np.sin(slope), np.cos(slope)
    moving = case!="FixedFace"
    mass = 1/(0.5+(nx*nx/4 if moving else 0))
    damping = 0.2*np.sqrt(k*mass) if d is None else d
    params = dict(slope=slope,stiffness=k,damping=damping)
    if moving:
        params.update(tipOffset=offset,spin=spin)
    r, mat = run(case,tag,params)
    ledger = energy_ledger(mat,mat.parent/"instance.json",energy_tol=3e-4,rope_power_tol=0)
    t=r("time")
    force=r("port.normal.f")
    assert force.max()>50 and force.min()>-1e-8 and force[-1]==0
    for axis in ["fx","fy"]:
        close(r("port.point."+axis)+r("port.line."+axis),0,atol=1e-8)
    fx, fy = r("port.point.fx"), r("port.point.fy")
    dx=r("port.point.x")-r("port.line.x")
    dy=r("port.point.y")-r("port.line.y")
    close(r("port.line.t")+dx*fy-dy*fx,0,atol=1e-6)
    vx,vy = r("body.v[1]"),r("body.v[2]")
    if moving:
        close(2*vx+4*r("slide.v"),2,atol=1e-7)
    if offset:
        # Body torque equals the moment of the tip force about its instantaneous COM.
        tx,ty=r("port.point.x")-r("body.r[1]"),r("port.point.y")-r("body.r[2]")
        close(0.2*r("body.z"), -tx*fy+ty*fx,atol=1e-6)
        assert abs(r("body.w")[-1]-spin)>0.1
    else:
        e=restitution(damping/np.sqrt(k*mass))
        J=-(1+e)*mass*(nx-2*ny)
        close([vx[-1],vy[-1]], [1+J*nx/2,-2+J*ny/2], atol=2e-7)
        if moving:
            close(r("slide.v")[-1],-J*nx/4,atol=2e-7)
    active=t[force>0.01]
    print(tag, "final vx vy spin",vx[-1],vy[-1],r("body.w")[-1],"wedge",r("slide.v")[-1] if moving else 0,
          "e", -r("port.normalSpeed")[-1]/r("port.normalSpeed")[0], "depth/duration", -min(r("port.gap")),np.ptp(active),
          "heat/error", ledger.heat[-1],max(abs(ledger.residual)),flush=True)
    return np.array([np.interp(np.linspace(0,0.2,501),t,r(n)) for n in ("body.v[1]","body.v[2]","slide.v","body.w")]) if moving else None


for k in [2e4,2e5,2e6]:
    bounce("FixedFace",f"wall{k:g}",np.pi/2,k)
bounce("FixedFace","incline",0.4)
off=bounce("WithoutView","wedge",0.4)
on=bounce("WithView","wedge",0.4)
close(off,on,atol=1e-8)
bounce("WithoutView","eccentric",0.4,offset=.12,spin=.7)
run("FixedFace","reversed",{"slope":np.pi},refuse=True)
run("WithoutView","embedded",{"height":-.02},refuse=True)
print("Both initialization controls refused.")

r,_=run("RodOnCart","pre",linear=True)
model=runpy.run_path(str(root/"RodOnCart/linearized_model.py"))["linearized_model"]()
_,_,_,_,_,_,B,C,D,states,inputs,outputs=model
rows=[outputs.index(k) for k in ("vn","vt")]
cols=[inputs.index(k) for k in ("fn","ft")]
B=np.asarray(B)[:,cols]
W=np.asarray(C)[rows]@B
D=np.asarray(D)[:,cols]
close(D[rows],0,atol=1e-12)
close(W,[[.64,.48],[.48,.86]],atol=1e-10)
u=np.array([r(k)[0] for k in ("vn","vt")])
arrest=np.linalg.solve(W,-u)
S=-D[[outputs.index(k) for k in ("hingeX","hingeY","guideY")]]
print("W",W,"support columns",S)
for mu in (.6,.15,8/19):
    sign=np.sign(u[1])
    edge=np.array([1,-mu*sign])
    slide=edge*(-u[0]/(W[0]@edge))
    if abs(mu-8/19)<1e-12:
        close(slide,arrest,atol=1e-10)
    stick=abs(arrest[1])<=mu*arrest[0]+1e-12
    J=arrest if stick else slide
    q=np.array([-2,.4])+B[[states.index(k) for k in ("hinge_w","guide_v")]]@J
    post,_=run("RodOnCart",f"post{mu:g}",dict(omega=q[0],speed=q[1]))
    rates=np.array([post(k)[0] for k in ("vn","vt")])
    close(rates,u+W@J,atol=1e-10)
    assert abs(rates[0])<1e-10 and J[0]>0 and (abs(rates[1])<1e-10 if stick else rates[1]*sign>0)
    # Total linear momentum of the two bodies changes by the three support impulses.
    deltaP=np.array([sum(2*(post(f"{b}.v[{i}]")[0]-r(f"{b}.v[{i}]")[0]) for b in ("rod","cart")) for i in (1,2)])
    measured = np.array([post("hinge.w")[0], post("guide.v")[0]])
    close(measured, q, atol=1e-10)
    deltaK = .5*(measured[0]**2-4) + measured[1]**2-.4**2
    if not np.isfinite(deltaK) or deltaK > 1e-10:
        raise ValueError(f"kinematic restitution inadmissible for passive impact: dK={deltaK} J")
    print(f"RodOnCart mu={mu:g} dK={deltaK:.10g} J")
    close(deltaK, J@(u+.5*W@J), atol=1e-10)
    hx,hy,gy=S@J
    close(deltaP,[hx,hy+gy],atol=1e-10)
    print(mu,"arrest" if stick else "slide","J",J,"support",S@J,"post",q,"rates",rates)

# At plastic arrest, zero normal/tangential acceleration determines supportable contact.
rest,_ = run("RodOnCart","rest",dict(omega=0,speed=0))
bias = np.array([.8*rest("hinge.z")[0], .6*rest("hinge.z")[0]-rest("guide.a")[0]])
N,T = np.linalg.solve(W,-bias)
close([N,T],[9.25,1],atol=1e-10)
held,_ = run("RodOnCart","hold",dict(omega=0,speed=0,normalProbe=N,tangentProbe=T))
close([held("hinge.z"),held("guide.a")],0,atol=1e-9)
assert .15*N-abs(T)>0 and .08*N-abs(T)<0
print("Static force N,T",N,T,"reserves",.15*N-abs(T),.08*N-abs(T))

channel,mat = run("CartChannel","successive")
ledger=energy_ledger(mat,mat.parent/"instance.json",energy_tol=3e-4,rope_power_tol=0)
hits=[]
for name in ("port","other"):
    active=channel(name+".normal.f")>0.01
    hits.extend((t,name) for t in channel("time")[1:][active[1:] & ~active[:-1]])
assert [name for _,name in sorted(hits)][:2]==["port","other"]
close(2*channel("body.v[1]")+4*channel("slide.v"),2,atol=1e-8)
print("Successive hits",sorted(hits),"closure",max(abs(ledger.residual)))
free,mat = run("RotatingFace","spin")
close(free("time")[[0, -1]], [0, .2], atol=1e-12)
assert np.max(np.diff(free("time"))) <= 2.01e-5
ledger=energy_ledger(mat,mat.parent/"instance.json",energy_tol=3e-4,rope_power_tol=0)
dx=free("bead.r[1]")-free("plate.r[1]")
dy=free("bead.r[2]")-free("plate.r[2]")
close(.3*free("plate.z"), dx*free("port.point.fy")-dy*free("port.point.fx"), atol=2e-6)
phi, spin = free("plate.phi"), free("plate.w")
nx, ny = -np.sin(phi), np.cos(phi)
relative = nx*(free("bead.v[1]")-free("plate.v[1]")+spin*dy) + ny*(free("bead.v[2]")-free("plate.v[2]")-spin*dx)
force = free("port.normal.f")
fx, fy = free("port.point.fx"), free("port.point.fy")
close(fx+free("port.line.fx"), 0, atol=1e-10)
close(fy+free("port.line.fy"), 0, atol=1e-10)
close(free("port.normalSpeed"), relative, atol=1e-10)
frame_power = (fx*free("bead.v[1]")+fy*free("bead.v[2]")+
               free("port.line.fx")*free("plate.v[1]")+free("port.line.fy")*free("plate.v[2]")+
               free("port.line.t")*spin)
assert max(abs(force*relative)) > 1
close(frame_power + force*relative, 0, atol=1e-9)
print("RotatingFace peak contact power, max port imbalance (W)", max(abs(force*relative)), max(abs(frame_power + force*relative)))
angular=.3*free("plate.w")
for name,mass in (("bead",2),("plate",4)):
    angular += mass*(free(name+".r[1]")*free(name+".v[2]")-free(name+".r[2]")*free(name+".v[1]"))
close(angular,angular[0],atol=1e-7)
assert abs(free("plate.w")[-1]-.5)>1
print("Rotating face final spin",free("plate.w")[-1],"closure",max(abs(ledger.residual)))
# At exact touch an inverted normal reverses approach classification even though
# both initial gaps are zero. The misoriented face misses the intended strike.
wrong,_ = run("FixedFace","wrongAtTouch",dict(height=0,slope=np.pi))
assert wrong("port.normalSpeed")[0] > 0 and max(abs(wrong("port.normal.f"))) == 0
close(wrong("body.v[2]")[-1], -2)
# Refine the shortest contact's output quadrature independently of its solver tolerance.
_,fine = run("FixedFace","fineWall",dict(slope=np.pi/2,stiffness=2e6,damping=400),step=5e-6)
budget = energy_ledger(fine,fine.parent/"instance.json",energy_tol=2e-5,rope_power_tol=0)
assert max(np.diff(budget.time)) < 5.01e-6
print("Fine wall heat/closure", budget.heat[-1], max(abs(budget.residual)))