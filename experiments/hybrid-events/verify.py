"""Verify native hybrid trials. Pass the scratch directory used by build.py."""
from pathlib import Path
import re
import subprocess
import sys
from unittest.mock import patch

import numpy as np
from scipy.io import loadmat
from scipy.integrate import quad, solve_ivp, trapezoid
from scipy.optimize import brentq

from build import environment
from native_toolchain import require_effective_overrides, require_overrides_applied
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "m3-native-analysis"))
from trajectory_checks import require_logged_coverage
from sollab_analysis import energy_ledger, phase_transfer

out = Path(sys.argv[1]).resolve()


def run(case, stop, step, message="simulation finished successfully", tag="trial", **params):
    dest = out/case
    mat = dest/(tag+".mat")
    mat.unlink(missing_ok=True)
    args = [dest/("Hybrid."+case+".exe"), "-r="+str(mat), "-lv=LOG_STATS",
            "-stopTime="+str(stop), "-stepSize="+str(step)]
    if params:
        args.append("-override="+",".join(
            f"{k}={'true' if v is True else 'false' if v is False else f'{v:.17g}'}"
            for k, v in params.items()))
    p = subprocess.run(args, cwd=dest, env=environment(), capture_output=True, text=True)
    log = p.stdout+p.stderr
    mat.with_suffix(".log").write_text(log)
    assert p.returncode == 0 and message in log, log
    require_overrides_applied(log)
    require_effective_overrides(mat, params)
    data = loadmat(mat, chars_as_strings=False)
    names = ["".join(row).strip() for row in data["name"].T]
    table = {}
    for name, (i,j) in zip(names,data["dataInfo"][:2].T):
        if i == 0 and name == "time":
            table[name] = data["data_2"][0].astype(float)
            continue
        values = data["data_"+str(i)][abs(j)-1].astype(float)*np.sign(j)
        table[name] = values if i==2 else np.repeat(values[0],data["data_2"].shape[1])
    event = None if message == "simulation finished successfully" else message
    require_logged_coverage(table["time"], stop, step, case, log, event=event)
    print(case, tag, "event/steps", re.findall(r"(\d+) (?:state events|steps taken)",log),
          "end",table["time"][-1])
    return table


def close(a,b,tol=2e-6):
    np.testing.assert_allclose(a,b,atol=tol,rtol=0)


def row(data, names, i):
    return np.array([data[name][i] for name in names])


def restart(case, stop, step, message, bindings, **options):
    """Experiment-local transport. Caller owns the terminal event and physical map."""
    return phase_transfer(lambda **overrides: run(case, stop, step, message, **overrides, **options),
                          {parameter: (observable, value) for parameter, observable, value in bindings},
                          atol=2e-6)


def release(moving):
    prefix = "Moving" if moving else ""
    d = run(prefix+"Supported",3,.002,"release boundary")
    keys = ["bead.r[1]","bead.r[2]","bead.v[1]","bead.v[2]","bead.phi","bead.w"]
    params = ["x0","y0","vx0","vy0","phi0","w0"]
    if moving:
        keys += ["X","U"]
        params += ["X0","U0"]
    s = row(d,keys,-1)
    flight = restart(prefix+"Flight",1,.001,"landing plane",list(zip(params,keys,s,strict=True)))
    # Horizontal momentum and total energy eliminate support velocity.
    R,g,seed = 1.37,9.81,.035
    f = .5 if moving else 0
    def speed2(c):
        return 2*g*R*(np.cos(seed)-c)/(1-f*c*c)
    c = brentq(lambda c: speed2(c)-g*R*c,0,np.cos(seed))
    theta = np.arccos(c)
    t = quad(lambda a:R/np.sqrt(speed2(np.cos(a))),seed,theta)[0]
    v = np.sqrt(speed2(c))
    X,U = -f*R*(np.sin(theta)-np.sin(seed)),-f*v*c
    ref = [X+R*np.sin(theta),R*c,U+v*c,-v*np.sin(theta),0,0]
    close(s,ref+([X,U] if moving else []))
    close(d["time"][-1],t)
    close(d["N"][-1],0)
    earlier = np.flatnonzero(d["time"] < t-.0001)[-1]
    assert d["N"][earlier] > d["N"][-1] and d["N"][0] > 0
    accelerations = ["bead.a[1]","bead.a[2]"]
    close(row(d,accelerations,-1),row(flight,accelerations,0))
    x,y,vx,vy = ref[:4]
    dt = (vy+np.sqrt(vy**2+2*g*y))/g
    close(flight["time"][-1],dt)
    landing = x+vx*dt
    close(flight[keys[0]][-1],landing)
    close(flight["X"][-1],X+U*dt)
    # At release r dot v_rel = 0 and |v_rel|^2 = g*y. The remaining
    # terms in |r(t)|^2-R^2 are strictly positive for t>0 when vy<0.
    close((x-X)*(vx-U)+y*vy,0)
    close((vx-U)**2+vy**2-g*y,0)
    assert vy < 0 and min(d["N"]) >= -2e-6
    tau = flight["time"]
    clearance2 = (flight[keys[0]]-flight["X"])**2+flight[keys[1]]**2-R**2
    close(clearance2,-g*vy*tau**3+.25*g*g*tau**4)
    close([t,landing],[1.02887491,.81657387] if moving else [1.45291249,1.54042031])
    latch = run("MovingLatch" if moving else "RadialLatch",3,.001,"landing plane")
    first = np.flatnonzero(latch["released"])[0]
    assert first > 0 and np.all(latch["latch.locked"][:first-1])
    close(latch["time"][first],t)
    close(row(latch,keys,first),s)
    close(latch[keys[0]][-1],landing)
    close(latch["time"][-1],t+dt)
    print("release",s,"landing",landing)
    gap = run("MovingGap" if moving else "RadialGap",3,.001,"landing plane")
    print("radial gap landing",gap[keys[0]][-1])
    close(gap[keys[0]][-1],landing,.001)


def impact():
    p = run("Pair",.55,.0001)
    i = np.flatnonzero(p["a.v"] < 1)[0]
    close(row(p,["time","a.v","b.v","rear.v"],i),[.1,0,2.7,0])
    close(np.max(-p["spring.s_rel"]),2.7*np.sqrt(2*1.7/(3*49)))
    probe = run("WheelProbe",.1,.002)
    keys = ["wheel.v","spin.w","shot.v"]
    column = (row(probe,keys,-1)-row(probe,keys,0))/.1
    H = np.array([-.6,.23,-1])
    W = H@column
    close(column,[-.32,.32/.23,-2],5e-6)
    close(W,2.512,5e-6)
    before = run("WheelApproach",.1,.001,"strike boundary")
    keys_pos = ["wheel.s","shot.s"]
    q = row(before,keys_pos,-1)
    close(q,[1.2,-1.92]*np.array(.08/7.92))
    e = 5*2.544/7.92-1
    vi = row(before,keys,-1)
    J = -(1+e)*(H@vi)/W
    post = vi+column*J
    close(J,5.063694)
    close(post, [1.2-.32*J,-(1.2-.32*J)/.23,6-2*J],1e-5)
    bindings = [("x0","wheel.s",q[0]),("p0","shot.s",q[1]),
                ("v0","wheel.v",post[0]),("u0","shot.v",post[2])]
    coast = restart("WheelProbe",.04,.001,"simulation finished successfully",bindings,tag="restart",drive=0)
    for i in [0,-1]:
        close(row(coast,keys,i),post,1e-5)
    reset = run("WheelReset",.04,.0001)
    i = np.flatnonzero(reset["shot.v"]<0)[0]
    close(reset["time"][i],.08/7.92)
    close(row(reset,keys,i),post,1e-5)
    close(reset["wheel.v"]+.23*reset["spin.w"],0)
    # Calibrate the prior clipped Kelvin-Voigt law at the same restitution.
    def separation(t,state):
        return state[0]
    separation.terminal,separation.direction = True,-1
    def restitution(z):
        def rhs(t,state):
            x,v = state
            return v,-x-np.clip(2*z*v,-abs(x),abs(x))
        sol = solve_ivp(rhs,(0,20),(0,1),events=separation,max_step=.03,rtol=1e-10,atol=1e-12)
        return -sol.y_events[0][0,1]
    z = brentq(lambda z: restitution(z)-e,0,1)
    gap = run("WheelGap",.04,.000002,zeta=z)
    close(row(gap,keys,-1),post,1e-5)
    floor_impulse = trapezoid(-gap["rolling.flangeT.f"],gap["time"])
    close(floor_impulse,-1.012739,2e-5)
    close(trapezoid(-gap["gap.f"],gap["time"]),J,2e-5)
    close(trapezoid(gap["gap.lossPower"],gap["time"]),7.899363,1e-4)
    close(H@row(reset,keys,i),-e*(H@vi))
    assert J > 0 and H@vi < 0 and H@post > 0
    print("mobility, impulse, floor impulse, post",W,J,floor_impulse,post)


def floor():
    data = run("Floor",3.4,.000025)
    i = np.flatnonzero(np.diff(data["gap.contact"])>0)
    close(data["time"][i[0]],np.sqrt(2*1.37/9.81))
    close(data["ball.s"][-1],-1.65*9.81/1e5,1e-7)
    assert len(i)>2
    audit = ("Hybrid.Floor Equation: gravity.f = -1.65*9.81;\nconnect(gravity.flange, ball.flange_b);"
             "\nconnect(ball.flange_a, gap.flange_b);\nconnect(gap.flange_a, floor.flange);",)
    def ledger(tol, items, tag="trial"):
        return energy_ledger(out/"Floor"/(tag+".mat"),out/"Floor/instance.json",
                             energy_tol=tol,rope_power_tol=0,audited_equations=items)
    result = ledger(.001,audit)
    print("floor episodes, heat, closure",len(i),result.heat[-1],max(abs(result.residual)))
    nonlinear = run("Floor",.67,.00001,tag="nonlinear",
                    **{"gap.n":1.5,"gap.s_ref":.2,"referenceForce":30000})
    power = ledger(.001,audit,"nonlinear")
    compression = np.maximum(0,-nonlinear["ball.s"])
    close(power.elastic,30000*compression**2.5/(2.5*.2**1.5))
    assert np.max(power.elastic)>1
    # Preserve the native artifact. Suppress just the heat channel in a copy.
    damaged = loadmat(out/"Floor/trial.mat",chars_as_strings=False)
    names = ["".join(column).strip() for column in damaged["name"].T]
    block,j = damaged["dataInfo"][:2,names.index("gap.lossPower")]
    assert block == 2
    damaged["data_2"][abs(j)-1] = 0
    try:
        with patch("scipy.io.loadmat",return_value=damaged):
            ledger(.001,audit)
    except ValueError as error:
        assert "Energy closure" in str(error),error
    else:
        raise AssertionError("Missing contact heat passed the ledger")
    for tol,items,expected in [(0,audit,"Energy closure"),(.001,(),"audit mismatch")]:
        try:
            ledger(tol,items)
        except ValueError as error:
            assert expected in str(error),error
        else:
            raise AssertionError("negative control accepted")


def tether():
    dest = out / "TetherLatch"
    exe = dest / "Hybrid.TetherLatch.exe"

    def run_raw(stop, step, tag, **params):
        mat = dest / (tag + ".mat")
        mat.unlink(missing_ok=True)
        args = [str(exe), "-r=" + str(mat), "-stopTime=" + str(stop),
                "-stepSize=" + str(step), "-tolerance=1e-11"]
        if params:
            args.append("-override=" + ",".join(
                f"{k}={'true' if v is True else 'false' if v is False else f'{v:.17g}'}"
                for k, v in params.items()))
        p = subprocess.run(args, cwd=dest, env=environment(), capture_output=True, text=True)
        log = p.stdout + p.stderr
        mat.with_suffix(".log").write_text(log, encoding="utf8")
        require_overrides_applied(log)
        return p.returncode, mat, log

    # 1. Positive control: exact 5gL with releaseTol=0 stays taut across the apex.
    ok = run("TetherLatch", 1.0, .0001, tag="5gL_taut", v0SqOverGL=5.0, releaseTol=0.0, guardTether=True)
    assert not np.any(ok["released"] > 0.5)
    close(ok["radial.s"], 1.0, 1e-9)

    # 2. Unguarded escape witness: near-apex grazing trip escapes past r = L without refusal.
    esc = run("TetherLatch", 1.0, .0001, tag="5gL_unguarded_escape",
              v0SqOverGL=5.0, releaseTol=1e-5, guardTether=False)
    assert esc["released"][-1] > 0.5 and esc["radial.s"][-1] > 1.17
    close(esc["tRelease"][-1], 0.644324, 5e-5)

    # 3. Guarded negative controls: both grazing escape and 3gL post-re-extension escape must fail closed.
    for tag, stop, step, params in [
        ("5gL_guarded_refuse", 1.0, .0001, dict(v0SqOverGL=5.0, releaseTol=1e-5, guardTether=True)),
        ("5m1e6_guarded_refuse", 1.0, .0001, dict(v0SqOverGL=5.0 - 1e-6, releaseTol=0.0, guardTether=True)),
        ("3gL_guarded_refuse", 1.5, .001, dict(v0SqOverGL=3.0, releaseTol=0.0, guardTether=True)),
    ]:
        rc, _, log = run_raw(stop, step, tag, **params)
        assert rc != 0 and "escaped past r = L" in log, f"{tag} did not fail closed:\n{log}"
    print("tether latch controls passed (exact 5gL taut; 3gL and grazing escapes refused fail-closed)")


if __name__ == "__main__":
    for case in sys.argv[2:] or ["fixed","moving","tether","impact","floor"]:
        {"fixed":lambda:release(False),"moving":lambda:release(True),"tether":tether,"impact":impact,"floor":floor}[case]()
