"""Independent temperature-coordinate integration. CoolProp is test-only."""
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from saved import here, read


import CoolProp
from CoolProp.CoolProp import PropsSI

def sat(T):
    def val(key,x):
        return PropsSI(key,"T",T,"Q",x,"IF97::Water")
    p = val("P",0)
    f,g = 1/val("D",0),1/val("D",1)
    h = val("H",0)
    b = (val("H",1)-h)/(g-f)
    return p,b-p,h-b*f,f,g

def compare(path, count):
    t,y = read(path)
    example = path.parent.name == "packets"
    gas,mass = ("water.","piston.") if example else ("gas.","mass.")
    def par(k):
        return y(k)[0]
    T0,x0,V0,A = (par(gas+k) for k in ("T0","x0","V0","A"))
    G,delta = par("G"),par("delta")
    if example:
        I,k,c,bias,v0,C = 100.,20000.,1800.,0.,0.,10000.
    else:
        I,k,c,bias,v0 = map(par,("inertia","k","damping","bias","kick"))
        C = 1000.
    p0,_,_,vf,vg = sat(T0)
    M = V0/((1-x0)*vf+x0*vg)
    T = y(gas+"T")
    knots = np.linspace(min(T)-.2,max(T)+.2,count)
    curve = CubicSpline(knots,[sat(w) for w in knots],extrapolate=False)
    # At saturation the lever rule gives U = B(T)V + D(T)M.
    def rhs(_,state):
        z,v,w,bath = state
        p,B = curve(w)[:2]
        dB,dD = curve(w,1)[1:3]
        q = G*(bath-w)
        cap = dB*(V0+A*z)+dD*M
        assert cap > 0
        return v,(A*(p-p0-bias)-k*z-c*v)/I,(q-(p+B)*A*v)/cap,-q/C
    sol = solve_ivp(rhs,(0,t[-1]),[0,v0,T0,T0+delta],method="DOP853",
                    first_step=.0001,max_step=.003,rtol=2e-12,atol=[1e-14,1e-13,1e-10,1e-10],dense_output=True)
    assert sol.success
    z,v,w,bath = sol.sol(t)
    p,_,_,f,g = curve(w).T
    x = ((V0+A*z)/M-f)/(g-f)
    fields = [mass+"s",mass+"v",gas+"T","bath.T",gas+"p",gas+"x"]
    ref = np.array([z,v,w,bath,p,x])
    return ref,np.max(abs(ref-np.array([y(k) for k in fields])),axis=1)

def verify(build):
    from scipy.optimize import brentq
    # Fixed volume with a heat source gives a scalar root at each time.
    t,y = read(build/"tight/locked.mat")
    p0,B,D,f,g = sat(550.)
    M = .02/(f+g)
    U0 = .01*B+M*D
    def energy(T):
        _,B,D,_,_ = sat(T)
        return .01*B+M*D
    for i in range(0,len(t),50):
        w = brentq(lambda T: energy(T)-U0-1000*t[i],549.,555.)
        assert abs(w-y("gas.T")[i]) < 1e-6
        assert abs(sat(w)[0]-y("gas.p")[i]) < .1
    stats = {}
    for folder in ("tight","packets"):
        for tag,m in json.loads((build/folder/"metrics.json").read_text()).items():
            if "rows" not in m or tag=="locked":
                continue
            path = build/folder/(tag+".mat")
            a,_ = compare(path,65)
            b,d = compare(path,129)
            stats[tag] = dict(error=d.tolist(),refine=np.max(abs(a-b),axis=1).tolist())
    assert len(stats)==28
    limits = np.array([5e-8,1e-7,1e-6,1e-6,.1,5e-8])
    for key in ("error","refine"):
        mx = np.max([v[key] for v in stats.values()],axis=0)
        print(key,mx)
        assert np.all(mx < limits)
    return dict(version=CoolProp.__version__,columns=["m","m/s","K","bath K","Pa","quality"],cases=stats)

def check_baseline(result):
    assert result == json.loads((here/"reference.json").read_text()), "Reference baseline mismatch"

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Assertions required")
    assert sys.argv[1].isalnum()
    result = verify(here/"results"/sys.argv[1])
    if "--record" in sys.argv:
        with (here/"reference.json").open("x") as f:
            json.dump(result,f,indent=2,allow_nan=False)
    check_baseline(result)
