"""Independent impulse, kinematics and energy reference; no custom friction solver."""
import csv
import json
import math
import shutil
from pathlib import Path

import numpy as np

OUT=Path("results")
m,M,R,J,V,F,L=2.,2.,1.,1.,10.,2.,40.
a=F/m
b=F/M
alpha=F*R/J
rate=a+b+R*alpha
tr=V/rate
dr=V*tr-.5*(a+b)*tr**2
speed_after=V-(a+b)*tr

def check(name,offset):
    p=Path(name+"_res.csv")
    with p.open(newline="") as f:
        rows=list(csv.DictReader(f))
    def col(key):
        return np.array([float(row[key]) for row in rows])
    t,xc,xp,vc,vp,w,slip,ds,rel,force,mode,ke,heat=(col(key) for key in (
        "time","cylinderX","plankX","cylinderV","plankV","omega","slipSpeed",
        "slipRate","positionOnPlank","frictionForce","frictionMode","kinetic","heat"))
    remaining=L-offset
    if remaining>dr:
        te=tr+(remaining-dr)/speed_after
    else:
        te=2*remaining/(V+math.sqrt(V**2-2*(a+b)*remaining))
    assert len(t)>100 and np.isfinite([t,xc,xp,vc,vp,w,slip,ds,rel,force,mode,ke,heat]).all()
    assert abs(t[0])<1e-10 and np.all(np.diff(t)>=0)
    assert abs(t[-1]-te)<1e-5,(name,"edge time",t[-1],te)
    assert abs(rel[-1]-L)<1e-5,(name,"edge geometry",rel[-1])
    z=np.minimum(t,tr)
    after=np.maximum(t-tr,0)
    ref_vc=-a*z
    ref_vp=-V+b*z
    ref_w=alpha*z
    ref_xc=-.5*a*z*z-a*tr*after
    ref_xp=-V*z+.5*b*z*z+(-V+b*tr)*after
    ref_slip=V-rate*z
    ref_heat=F*(V*z-.5*rate*z*z)
    maxerr={k:float(np.max(np.abs(x-y))) for k,x,y in (
        ("cylinder_x_m",xc,ref_xc),("plank_x_m",xp,ref_xp),
        ("cylinder_v_m_s",vc,ref_vc),("plank_v_m_s",vp,ref_vp),
        ("omega_rad_s",w,ref_w),("slip_m_s",slip,ref_slip),("heat_J",heat,ref_heat))}
    assert max(maxerr.values())<5e-5,(name,maxerr)
    before=t<tr-1e-4
    later=t>tr+1e-4
    assert np.all(mode[before]==1),(name,"forward mode",np.unique(mode[before]))
    assert np.max(np.abs(force[before]-F))<1e-6
    assert np.max(np.abs(ds[before]+rate))<1e-6
    if np.any(later):
        assert np.all(mode[later]==0),(name,"stuck relative contact",np.unique(mode[later]))
        assert np.max(np.abs(force[later]))<1e-6
        assert np.max(np.abs(slip[later]))<5e-5
    p_err=float(np.max(np.abs(m*vc+M*vp+M*V)))
    e_err=float(np.max(np.abs(ke+heat-.5*M*V*V)))
    k_err=float(np.max(np.abs(ke-(.5*m*vc*vc+.5*M*vp*vp+.5*J*w*w))))
    assert p_err<1e-6 and e_err<5e-5 and k_err<1e-8,(name,p_err,e_err,k_err)
    keep=np.r_[t[:-1]!=t[1:],True]
    tt,mm=t[keep],mode[keep]
    transitions=np.flatnonzero((mm[:-1]==1)&(mm[1:]==0))+1
    roll_time=None
    if te>tr:
        assert len(transitions)==1,(name,tt[transitions])
        roll_time=float(tt[transitions[0]])
        assert abs(roll_time-tr)<1e-5
    else:
        assert len(transitions)==0
    shutil.copyfile(p,OUT/(name+"_trajectory.csv"))
    targets=np.unique(np.r_[np.arange(0,te,.25),min(tr,te),te])
    samples=[]
    for q in targets:
        k=int(np.argmin(np.abs(t-q)))
        samples.append([float(arr[k]) for arr in (t,rel,vc,vp,w,slip,heat)])
    return {"case":name,"initial_contact_offset_m":offset,"samples":len(t),
      "initial_relative_contact_acceleration_m_s2":float(ds[0]),
      "analytic_roll_time_s":tr if te>tr else None,"observed_roll_time_s":roll_time,
      "analytic_edge_time_s":te,"observed_edge_time_s":float(t[-1]),
      "final_relative_position_m":float(rel[-1]),"final_cylinder_v_m_s":float(vc[-1]),
      "final_plank_v_m_s":float(vp[-1]),"final_omega_rad_s":float(w[-1]),
      "final_slip_m_s":float(slip[-1]),"final_heat_J":float(heat[-1]),
      "max_errors":maxerr,"max_momentum_residual_kg_m_s":p_err,
      "max_energy_residual_J":e_err,"max_kinetic_observable_error_J":k_err,
      "plot_samples_t_rel_vc_vp_w_slip_heat":samples if name=="edge" else []}

result={"status":"PASS","cases":[check("edge",0),check("mid",20),check("early",30)]}
(OUT/"result.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result))
