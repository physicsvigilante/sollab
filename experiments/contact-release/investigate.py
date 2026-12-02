"""Build native phases and compare against energy/momentum quadrature. Pass a scratch directory."""
from pathlib import Path
import re
import subprocess
import sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_toolchain import OM, environment, load_mat, require_effective_overrides, require_overrides_applied
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "m3-native-analysis"))
from trajectory_checks import require_logged_coverage

out = Path(sys.argv[1]).resolve()
out.mkdir(exist_ok=True, parents=True)
env = environment()
source = (HERE / "CircularRelease.mo").as_posix()
R, g, m = 1.37, 9.81, .83
states = "x y vx vy X U".split()


def build(model, moving=False):
    name = model + ("Moving" if moving else "Fixed")
    variant = out / (name + ".mo")
    modifier = "(moving=true)" if moving else ""
    variant.write_text(f"model {name} extends CircularRelease.{model}{modifier}; end {name};")
    script = out / (name + ".mos")
    script.write_text(f'loadFile("{source}"); loadFile("{variant.as_posix()}");\n'
                      f'buildModel({name},stopTime=6,tolerance=1e-11,outputFormat="csv"); getErrorString();')
    (out/(name+".exe")).unlink(missing_ok=True)
    p = subprocess.run([OM/"bin/omc.exe",script],cwd=out,env=env,capture_output=True,text=True)
    (out/(name+".log")).write_text(p.stdout+p.stderr)
    if p.returncode or (model != "Switched" and not (out/(name+".exe")).is_file()):
        raise RuntimeError(p.stdout+p.stderr)
    return name


def run(name, tag, params, message):
    file = out / (name+tag+".mat")
    file.unlink(missing_ok=True)
    args = [out/(name+".exe"), "-r="+str(file), "-outputFormat=mat", "-lv=LOG_STATS", "-stepSize=0.002"]
    if params:
        args.append("-override="+",".join(f"{k}={v:.16g}" for k,v in params.items()))
    p = subprocess.run(args,cwd=out,env=env,capture_output=True,text=True)
    log = p.stdout+p.stderr
    file.with_suffix(".log").write_text(log)
    require_overrides_applied(log)
    assert message in log and not p.returncode, log
    require_effective_overrides(file, params)
    rows = load_mat(file)
    data = np.rec.fromrecords([tuple(row.values()) for row in rows], names=list(rows[0]))
    require_logged_coverage(data["time"], 6, .002, name+tag, log, event=message)
    steps = int(re.search(r"(\d+) steps taken",log).group(1))
    return data, steps


def reference(seed, moving):
    # Horizontal momentum eliminates carrier speed from kinetic energy.
    f = .5 if moving else 0
    def speed2(c):
        return 2*g*R*(np.cos(seed)-c)/(1-f*c*c)
    c = brentq(lambda c: speed2(c)-g*R*c,0,np.cos(seed))
    theta = np.arccos(c)
    t = quad(lambda a: R/np.sqrt(speed2(np.cos(a))),seed,theta)[0]
    v = np.sqrt(speed2(c))
    X = -f*R*(np.sin(theta)-np.sin(seed))
    U = -f*v*c
    state = np.array([X+R*np.sin(theta),R*c,U+v*c,-v*np.sin(theta),X,U])
    x,y,vx,vy = state[:4]
    dt = (vy+np.sqrt(vy**2+2*g*y))/g
    return theta,t,state,dt,x+vx*dt


def energy(s):
    return .5*m*(s[2]**2+s[3]**2+s[5]**2)+m*g*s[1]


def investigate(moving,flight):
    constrained = build("Supported",moving)
    penalty = build("Penalty",moving)
    reduced = build("Reduced",moving)
    for seed in (.07,.035,.0175):
        theta,t,expected,dt,landing = reference(seed,moving)
        path,steps = run(constrained,str(seed),dict(seed=seed),"smooth release")
        last = path[-1]
        hand = np.array([last[k] for k in states])
        np.testing.assert_allclose(hand,expected,rtol=0,atol=2e-7)
        assert abs(last["N"])<1e-7 and abs(last["time"]-t)<2e-7
        # Transfer only the six lab-frame observables, using local time in flight.
        params = dict(zip((k+"0" for k in states),hand))
        air,air_steps = run(flight,constrained+str(seed),params,"landing plane")
        first = np.array([air[0][k] for k in states])
        np.testing.assert_allclose(first,hand,rtol=0,atol=1e-12)
        assert abs(energy(first)-energy(hand))<1e-12
        np.testing.assert_allclose([air[-1]["time"],air[-1]["x"],air[-1]["X"]],
                                   [dt,landing,hand[4]+hand[5]*dt],atol=2e-7,rtol=0)
        np.testing.assert_allclose([air[-1]["vx"],air[-1]["vy"],air[-1]["U"]],
                                   [expected[2],expected[3]-g*dt,expected[5]],rtol=0,atol=2e-7)
        assert min(np.hypot(air["x"]-air["X"],air["y"])-R)>-1e-9
        assert min(path["N"])>-1e-7 and path[0]["N"]>0
        for phase in (path,air):
            s = [phase[k] for k in states]
            assert max(abs(energy(s)-m*g*R*np.cos(seed)))<2e-7
            if moving:
                assert max(abs(m*(s[2]+s[5])))<1e-8
        print(constrained,seed,last["theta"],last["time"],air[-1]["x"],steps+air_steps,flush=True)
        if seed==.035:
            single,count = run(reduced,"release",dict(seed=seed),"landing plane")
            active = single["supported"]==1
            i = np.flatnonzero(~active)[0]
            error = max(abs(single["r"][active]-R))
            np.testing.assert_allclose([single[i]["time"], single[-1]["x"]],
                                       [t, landing], atol=2e-7, rtol=0)
            assert error<2e-7 and np.all(~active[i:])
            print(reduced,count,error,single[i]["time"]-t,single[-1]["x"]-landing,flush=True)
            previous = np.full(3,np.inf)
            for k in (1e4,1e5,1e6):
                a,n = run(penalty,str(k),dict(k=k,seed=seed),"landing plane")
                end = a[-1]
                assert end["releaseTime"]>0
                errors = np.abs([end["angle"]-theta,end["releaseTime"]-t,end["x"]-landing])
                assert np.all(errors<previous) and end["clearanceTime"]>end["releaseTime"]
                assert min(a["N"])>=0
                previous = errors
                print(penalty,k,end["angle"]-theta,end["releaseTime"]-t,
                      end["x"]-landing,max(R-a["r"]),n,end["clearanceTime"]-end["releaseTime"],flush=True)


if __name__=="__main__":
    flight = build("Flight")
    for moving in (False,True):
        investigate(moving,flight)
    for moving in (False,True):
        name = build("Switched",moving)
        if (out/(name+".exe")).is_file():
            try:
                probe,steps = run(name,"probe",{},"landing plane")
                np.testing.assert_allclose(probe[-1]["x"],reference(.035,moving)[-1],atol=2e-7)
                print(name,"landed",steps)
            except AssertionError:
                log = (out/(name+"probe.log")).read_text()
                if "division by zero at time 0" not in log:
                    raise
                print(name,"failed flight check; inspect probe log and trajectory")
        else:
            print(name,"build failed; inspect compiler log")
