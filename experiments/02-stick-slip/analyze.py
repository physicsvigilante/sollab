"""Independent piecewise exact Coulomb solution; event and thermal checks."""
import csv
import json
import math
import shutil
from pathlib import Path

import numpy as np

OUT=Path("results")
M,K,FK,CTH,T0=1.,4.,2.,5.,293.15
OMEGA=math.sqrt(K/M)
HORIZON=19.

def reference(t,V,peak):
    """One-dimensional ideal dry friction with constant positive drive velocity."""
    FS=peak*FK
    delta=(FS-FK)/K
    first=FS/(K*V)
    slip=(2*math.pi-2*math.atan(delta*OMEGA/V))/OMEGA
    stick=2*delta/V
    period=slip+stick
    displacement=V*period
    elapsed=np.maximum(t-first,0)
    cycle=np.floor(elapsed/period)
    tau=elapsed-cycle*period
    during_slip=tau<slip
    x0=cycle*displacement
    z=np.minimum(tau,slip)
    x=x0+V*z+delta*(1-np.cos(OMEGA*z))-(V/OMEGA)*np.sin(OMEGA*z)
    v=np.where(during_slip,V*(1-np.cos(OMEGA*z))+delta*OMEGA*np.sin(OMEGA*z),0)
    x=np.where(t<first,0,x)
    v=np.where(t<first,0,v)
    mode=np.where((t>=first)&during_slip,1,0)
    onsets=np.arange(first,HORIZON,period)
    stops=onsets+slip
    stops=stops[stops<HORIZON]
    return x,v,mode,first,slip,stick,period,onsets,stops

def run_case(name,V,peak):
    path=Path(name+"_res.csv")
    with path.open(newline="") as f:
        rows=list(csv.DictReader(f))
    def col(k):
        return np.array([float(r[k]) for r in rows])
    t,x,v,pull,fric,mode,T,W,E,Q=(col(k) for k in
        ("time","x","velocity","pullForce","frictionForce","frictionMode",
         "temperature","inputWork","mechanicalEnergy","heatEnergy"))
    assert len(t)>=1901 and np.isfinite([t,x,v,pull,fric,mode,T,W,E,Q]).all()
    assert abs(t[0])<1e-10 and abs(t[-1]-HORIZON)<1e-9 and (np.diff(t)>=0).all()
    xr,vr,mr,first,slip,stick,period,onsets,stops=reference(t,V,peak)
    ex=float(np.max(np.abs(x-xr)))
    ev=float(np.max(np.abs(v-vr)))
    et=float(np.max(np.abs(T-(T0+FK*xr/CTH))))
    ebal=float(np.max(np.abs(W-E-Q)))
    eind=float(np.max(np.abs(E-(M*v*v/2+K*(V*t-x)**2/2))))
    qerr=float(np.max(np.abs(Q-FK*x)))
    assert ex<5e-5 and ev<5e-5 and et<5e-5,(name,ex,ev,et)
    assert ebal<1e-5 and eind<1e-8 and qerr<1e-5,(name,ebal,eind,qerr)
    assert v.min()>-5e-5
    # Force and discrete-mode tests exclude tiny neighborhoods of switching points.
    events=np.sort(np.concatenate([onsets,stops]))
    margin=np.min(abs(t[:,None]-events[None,:]),axis=1)>1e-4
    expected_fric=np.where(mr==1,FK,K*(V*t-xr))
    ef=float(np.max(np.abs(fric[margin]-expected_fric[margin])))
    assert ef<3e-4,(name,ef)
    mismatch=int(np.count_nonzero(mode[margin]!=mr[margin]))
    assert mismatch==0,(name,mismatch,np.unique(mode))
    assert np.max(np.abs(pull-K*(V*t-x)))<1e-8

    # Keep final post-event sample at each repeated time, then read discrete transitions.
    keep=np.r_[t[:-1]!=t[1:],True]
    tt,mm=t[keep],mode[keep]
    changes=np.flatnonzero(mm[1:]!=mm[:-1])+1
    observed_on=tt[changes[mm[changes]==1]]
    observed_off=tt[changes[mm[changes]==0]]
    event_error=None
    if peak>1:
        assert len(observed_on)==len(onsets) and len(observed_off)==len(stops),(name,observed_on,observed_off,onsets,stops)
        event_error=float(max(np.max(abs(observed_on-onsets)),np.max(abs(observed_off-stops))))
        # Even if the exporter omits exact event points, a 0.01 s grid locates them.
        assert event_error<0.01001,(name,event_error)
    # Finite stuck intervals after first release vanish for peak=1.
    # The comparison above excludes the isolated zero-velocity tangencies.
    late_stuck_samples=int(np.count_nonzero((tt>first+1e-4)&(mm==0)))
    if peak==1:
        assert late_stuck_samples<=len(stops)*3,(name,late_stuck_samples)
    shutil.copyfile(path,OUT/(name+"_trajectory.csv"))
    # Explicit plot samples read from actual CSV, not reconstructed.
    plot=[]
    if name=="baseline":
        for target in np.arange(0,19.01,.25):
            j=int(np.argmin(abs(t-target)))
            plot.append([float(t[j]),float(x[j]),float(v[j]),float(pull[j]),float(T[j])])
    return {"case":name,"speed_m_per_s":V,"static_limit_N":peak*FK,
        "samples":len(t),"analytic_first_release_s":first,
        "analytic_slip_duration_s":slip,"analytic_stick_duration_s":stick,
        "analytic_cycle_period_s":period,"analytic_onsets_s":onsets.tolist(),
        "analytic_stops_s":stops.tolist(),"observed_onsets_s":observed_on.tolist(),
        "observed_stops_s":observed_off.tolist(),"max_event_time_error_s":event_error,
        "max_position_error_m":ex,"max_velocity_error_m_per_s":ev,
        "max_temperature_error_K":et,"max_friction_force_error_N_away_from_events":ef,
        "mode_mismatches_away_from_events":mismatch,"max_energy_residual_J":ebal,
        "max_heat_vs_displacement_error_J":qerr,
        "final_displacement_m":float(x[-1]),"final_temperature_K":float(T[-1]),
        "max_sampled_velocity_m_per_s":float(v.max()),
        "late_stuck_samples":late_stuck_samples,"plot_samples":plot}

cases=[run_case("baseline",.25,1.5),run_case("fast",.5,1.5),run_case("equal",.25,1)]
result={"status":"PASS","cases":cases}
(OUT/"result.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result))
