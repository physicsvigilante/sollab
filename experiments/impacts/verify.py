"""Independent mechanical balances on native CSV trajectories, including event rows."""
import math
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from native import ENV
from native_toolchain import load_mat, require_effective_overrides, require_overrides_applied
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "m3-native-analysis"))
from trajectory_checks import require_logged_coverage

OUT = Path(sys.argv[1]).resolve()


def run(case, label, stop, dt, *, event=None, **overrides):
    file = OUT / (label + ".mat")
    file.unlink(missing_ok=True)
    command = [OUT / f"ImpactTrials.{case}.exe", f"-stopTime={stop}",
               f"-stepSize={dt}", f"-r={file}", "-outputFormat=mat", "-lv=LOG_STATS"]
    if overrides:
        settings = ",".join(f"{k}={str(v).lower()}" for k, v in overrides.items())
        command.append("-override=" + settings)
    proc = subprocess.run(command, cwd=OUT, env=ENV, capture_output=True, text=True)
    log = proc.stdout + proc.stderr
    (OUT / (label+".log")).write_text(log)
    require_overrides_applied(log)
    if proc.returncode:
        raise RuntimeError(log)
    if "simulation finished successfully" not in log.lower():
        raise RuntimeError(log)
    stats = re.findall(r"(\d+)\s+(?:state events|steps taken)", log)
    print(label, "state events/steps", stats)
    require_effective_overrides(file, overrides)
    data = pd.DataFrame(load_mat(file))
    require_logged_coverage(data.time.to_numpy(), stop, dt, label, log, event=event)
    return data


def close(x, y, tol=2e-6):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def clipped_e(zeta):
    # Dimensionless, isolated MSL n=1 compression oscillator.
    def rhs(t, state):
        x, v = state
        return v, -x-np.clip(2*zeta*v, -abs(x), abs(x))
    def exit_contact(t, state):
        return state[0]
    exit_contact.direction = -1
    exit_contact.terminal = True
    sol = solve_ivp(rhs, (0, 20), (0, 1), events=exit_contact,
                    rtol=2e-11, atol=1e-12, max_step=.03)
    return -sol.y_events[0][0, 1]


def pair():
    m, u, k = 1.7, 2.7, 49
    peak = math.sqrt(2*m*u*u/(3*k))
    stop = .1+math.pi/2*math.sqrt(2*m/(3*k))
    a = run("PairEvent","pair-event",stop,.0002)
    pre = run("PairPhase","pair-before",1,.002,event="impact boundary").iloc[-1]
    close(pre.time,.1)
    # Equal masses and elastic exchange, continuous configuration.
    c = run("PairPhase","pair-after",stop-pre.time,.0002,approach=False,
            a0=pre.a,b0=pre.b,c0=pre.c,va0=pre.vb,vb0=pre.va,vc0=pre.vc)
    for d in [a,c]:
        close(d.va+d.vb+2*d.vc,u)
        close(m*(d.va**2+d.vb**2+2*d.vc**2)+k*d.compression**2,m*u*u)
        close(d.iloc[-1][["va","vb","vc","compression"]].astype(float),[0,u/3,u/3,peak])
    for stiffness in (1e4,1e5,1e6):
        d = run("PairGap","pair-gap-"+str(int(stiffness)),stop+.02,.00005,k=stiffness)
        inside = d[d["gap.element.contact"]==1]
        assert len(inside)>2
        close(m*(u-d.va),d.impulse)
        close(m*(d.vb+2*d.vc),d.impulse)
        close(m*(d.va**2+d.vb**2+2*d.vc**2)+k*d.compression**2+
              stiffness*np.maximum(0,d.a-d.b)**2+2*d.heat,m*u*u)
        print("duration, penetration, e, peak",inside.time.max()-inside.time.min(),
              (d.a-d.b).max(),(inside.iloc[-1].vb-inside.iloc[-1].va)/u,d.compression.max())


def wheel():
    R,m,mp=.23,2.5,.5
    W=2+.36/m+1/m
    closing=7.92
    e=5*W/closing-1
    z=brentq(lambda z: clipped_e(z)-e,0,1)
    d=run("WheelEvent","wheel-event",.35,.0002)
    after=d[d.vp<0].iloc[0]
    close([after.vx,after.w,after.vp],[0,.8/R,-4])
    # About the floor point directly beneath center, across strike and later slip.
    L=m*R**2*d.w-m*R*d.vx
    close(L-L.iloc[0],(R+.6*R)*mp*(6-d.vp))
    def energy(vx,w,vp):
        return (m*vx**2+m*R**2*w**2+mp*vp**2)/2
    initial=energy(1.2,-1.2/R,6)
    close(initial-energy(after.vx,after.w,after.vp),(1-e**2)*closing**2/(2*W))
    close(d.iloc[-1][["vx","slip"]].astype(float),[-.4,0])
    # Ground vertical impulse follows from zero vertical COM velocity.
    support=-(-.8)*mp*(6-after.vp)
    close(support,4)
    close(m*(after.vx-1.2),-.6*mp*(6-after.vp))
    floor_j=m*(d.iloc[-1].vx-after.vx)
    close(m*R**2*(d.iloc[-1].w-after.w),R*floor_j)
    slip_work=floor_j*(after.slip+d.iloc[-1].slip)/2
    close(energy(d.iloc[-1].vx,d.iloc[-1].w,d.iloc[-1].vp)
          -energy(after.vx,after.w,after.vp),slip_work)
    before=run("WheelPhase","wheel-before",.1,.001,event="strike boundary").iloc[-1]
    # Impulse from relative restitution, independently of the prescribed exit.
    j=(1+e)*(before.vp+.6*before.vx-R*before.w)/W
    c=run("WheelPhase","wheel-after",.335,.001,approach=False,
          vx0=before.vx-.6*j/m,rim0=before.w*R+j/m,vp0=before.vp-j/mp)
    close(c.iloc[-1][["vx","w","vp"]],d.iloc[-1][["vx","w","vp"]])
    for case in ("WheelGap","WheelLocked"):
        b=run(case,case,.045,.00002,zeta=z)
        J,F=b.impulse,b.floorImpulse
        close(m*(b.vx-1.2),-.6*J+F)
        close(m*R**2*(b.w+1.2/R),R*(J+F))
        close(mp*(6-b.vp),J)
        close(m*R**2*b.w-m*R*b.vx-L.iloc[0],1.6*R*J)
        delta=np.maximum(0,b.projectile-b.port)
        close(energy(b.vx,b.w,b.vp)+b.heat+5e5*delta**2,initial)
        mobility=W if case=="WheelGap" else 2+1.6**2/(2*m)
        # Native response to a unit port force gives the constrained mobility
        # column. These constant-geometry trials have no bias acceleration.
        probe="WheelProbe" if case=="WheelGap" else "LockedProbe"
        data=run(probe,probe,.01,.002)
        keys=["vx","w","vp"]
        column=(data.iloc[-1][keys]-data.iloc[0][keys])/.01
        measured=-.6*column.vx+R*column.w-column.vp
        close(measured,mobility)
        mapped=before[keys]+column*(1+e)*closing/measured
        close(mapped,b.iloc[-1][keys])
        if case=="WheelLocked":
            coast=run(probe,"locked-restart",.03,.001,drive=0,
                      vx0=mapped.vx,rim0=R*mapped.w,vp0=mapped.vp)
            close(coast.iloc[-1][keys],mapped)
        close(J.iloc[-1],(1+e)*closing/mobility)
        close(b.heat.iloc[-1],(1-e**2)*closing**2/(2*mobility))
        print("wheel e,z,J,floor J,x/w",e,z,J.iloc[-1],F.iloc[-1],b.vx.iloc[-1],b.w.iloc[-1])


def floor():
    h,g,m,e=1.37,9.81,1.65,.63
    u=math.sqrt(2*g*h)
    tinf=u/g*(1+e)/(1-e)
    a=run("FloorEvent","floor-event",tinf+.15,.0002)
    indices=np.flatnonzero(a.hits.diff().fillna(0)>0)
    total=0
    elapsed=0
    v0=0
    distance=h
    for n,i in enumerate(indices):
        pre,post=a.iloc[i-1],a.iloc[i]
        speed=u*e**n
        close(pre.v,-speed)
        last=n==len(indices)-1
        rebound=0 if last else e*speed
        close(post.v,rebound)
        j=m*(post.v-pre.v)
        total+=j
        close(j,m*(speed+rebound))
        close(m*(pre.v**2-post.v**2)/2,m*(speed**2-rebound**2)/2)
        b=run("FloorPhase",f"flight-{n}",1.3,.001,event="impact boundary",h=h if n==0 else 0,v0=v0)
        stop=b.iloc[-1]
        elapsed+=stop.time
        close([elapsed,stop.v,stop.y],[post.time,-speed,0])
        v0=-e*stop.v
        if not last:
            distance+=rebound**2/g
    tail=tinf-elapsed
    close(tail,2*v0/(g*(1-e)))
    close(m*u*(1+e)/(1-e)-total,m*g*tail)
    close(h*(1+e**2)/(1-e**2)-distance,v0**2/(g*(1-e**2)))
    print("cutoff events,time,tail,distance,impulse",len(indices),elapsed,tail,distance,total)
    z=brentq(lambda z: clipped_e(z)-e,0,1)
    for k in (1e4,1e5,1e6):
        d=run("FloorGap","floor-gap-"+str(int(k)),tinf+1,.0001,k=k,zeta=z)
        close(m*d.v,d.impulse-m*g*d.time,1e-5)
        close(m*(d.v**2/2+g*d.y)+k*np.minimum(0,d.y)**2/2+d.heat,m*g*h,1e-5)
        edges=d["gap.element.contact"].diff().fillna(0)
        entries=d[edges==1]; exits=d[edges==-1]
        for (_,entry),(_,exit_row) in zip(entries.iterrows(),exits.iterrows()):
            duration=exit_row.time-entry.time
            close(exit_row.impulse-entry.impulse-m*g*duration,m*(exit_row.v-entry.v))
            actual_e=-exit_row.v/entry.v
            close(exit_row.heat-entry.heat,m*entry.v**2*(1-actual_e**2)/2)
        close(d.y.iloc[-1],-m*g/k,1e-6)
        print("floor k,z,entries,exits,first e,duration,penetration,final y",
              k,z,len(entries),len(exits),exits.v.iloc[0]/u,
              exits.time.iloc[0]-entries.time.iloc[0],-d.y.min(),d.y.iloc[-1])


def calibration():
    for m in (1.7,6.8):
        z=.2*math.sqrt(1.7/m)  # keep the dimensional damper coefficient fixed
        d=run("PairGap",f"isolated-{m}",.2,.0001,m=m,zeta=z,k=1e5,springK=0)
        measured=(d.vb.iloc[-1]-d.va.iloc[-1])/2.7
        close(measured,clipped_e(z))
        close(m*(2.7-d.va),d.impulse)
        close(m*d.vb,d.impulse)
        close(m*(d.va**2+d.vb**2)/2+d.heat+5e4*np.maximum(d.a-d.b,0)**2,m*2.7**2/2)
        print("fixed linear damper: m,z,e",m,z,measured)
    for m,k,speed in [(1.4,4e4,2.3),(5.6,4e4,2.3),(1.4,4e5,2.3),(1.4,4e4,4.6)]:
        d=run("PowerContact",f"power-{m}-{k}-{speed}",1,.0001,event="separated",m=m,k=k,speed=speed)
        e=-d.v.iloc[-1]/speed
        beta=.16*speed
        close(math.log((1+beta)/(1-beta*e)),beta*(1+e))
        close(m*d.v**2/2+k*np.maximum(d.x,0)**2.5/2.5+d.heat,m*speed**2/2)
        close(m*(speed-d.v.iloc[-1]),np.trapz(d.force,d.time),2e-4)
        print("power m,k,speed,e,duration",m,k,speed,e,d.time.iloc[-1])


if __name__=="__main__":
    for test in sys.argv[2:] or ("pair","wheel","floor","calibration"):
        {"pair":pair,"wheel":wheel,"floor":floor,"calibration":calibration}[test]()
