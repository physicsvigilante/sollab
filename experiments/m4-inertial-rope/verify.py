"""Check native trajectories against independent scalar Newton-Euler reductions."""
import subprocess
import numpy as np
from scipy.io import loadmat
from audited_equations import AUDITED_EQUATIONS
from run import OUT, NAMES, environment
from native_toolchain import require_effective_overrides, require_overrides_applied
from sollab_analysis import energy_ledger


def verify(case):
    dest=OUT/case
    file=dest/f"Cases.{case}_res.mat"
    mat=loadmat(file,chars_as_strings=False)
    idx=dict(zip(("".join(s).strip() for s in mat["name"].T),mat["dataInfo"][:2].T))
    def get(name):
        block,row=idx[name]
        raw=mat[f"data_{block}"][abs(row)-1].astype(float)*np.sign(row)
        return raw[0] if block==1 else raw

    def check(key,target,tol=1e-5):
        error=np.max(np.abs(get(key)-target))
        if not np.isfinite(error) or error>tol:
            raise AssertionError((case,key,error,get(key),target))

    t=mat["data_2"][0].astype(float)
    assert abs(t[-1]-0.3)<1e-7
    if case in ("Atwood","Reference","Bearing","DryBearing","HeldBearing"):
        m,n,r,J,g=[get(key) for key in ("massA","massB","radius","J","g")]
        inertia=m+n+J/r**2
        a=(m-n)*g/inertia*np.exp(-get("drag")*t/(inertia*r**2))
        if case=="DryBearing":
            a=((m-n)*g-1/r)/inertia
        if case=="HeldBearing":
            a=0
        check("a.a",a)
        check("Ta",m*(g-a))
        check("Tb",n*(g+a))
        if case=="Reference":
            check("shaft.a",-20/7)
            check("Ta",160/7)
            check("Tb",180/7)
    elif case=="PullCylinder":
        a=8/3
        check("roll.a",a)
        check("friction",2*a-4)
        check("pull.s",2*get("roll.s"))
    elif case=="Oblique":
        D=2-get("a.s")
        angle=np.arctan2(2,D)+np.arcsin(0.25/np.hypot(2,D))
        c=np.cos(angle)
        bias=-np.sin(angle)**2*get("a.v")**2/np.sqrt(4+D**2-0.25**2)
        a=c*(2*9.81-4*bias)/(4+4*c*c)
        b=c*a+bias
        check("a.a",a)
        check("b.a",b)
        check("Tleft",4*a/c)
        check("Tright",2*(9.81-b))
        check("hub.frame.t",0)
    elif case=="SplitSheave":
        D=2-get("a.s")
        H=2+get("b.s")
        beta=np.arctan2(2,D)+np.arcsin(0.25/np.hypot(2,D))
        gamma=np.arctan2(-H,2)-np.arcsin(0.25/np.hypot(H,2))
        ca=np.cos(beta)
        cb=-np.sin(gamma)
        ba=-(1-ca**2)*get("a.v")**2/np.sqrt(D**2+4-0.25**2)
        bb=(1-cb**2)*get("b.v")**2/np.sqrt(H**2+4-0.25**2)
        feed=(2*9.81/cb+4*ba/ca**2+2*bb/cb**2)/(2+4/ca**2+2/cb**2)
        aa=(feed-ba)/ca
        ab=(feed-bb)/cb
        check("a.a",aa)
        check("b.a",ab)
        check("incoming.T",4*aa/ca)
        check("outgoing.T",2*(9.81-ab)/cb)
        check("physicalWrap",beta-gamma)
        ta=4*aa/ca
        tb=2*(9.81-ab)/cb
        check("hub.frame.t",0)
        check("hub.frame.fx",-ta*ca+tb*np.cos(gamma))
        check("hub.frame.fy",-ta*np.sin(beta)+tb*np.sin(gamma)-4*9.81)
    elif case=="Hoist":
        a=(8/0.25-2*9.81)/4
        check("lift.a",a)
        check("tension",2*(9.81+a))
    elif case=="Yoyo":
        a=9.81/(1+0.0625/(2*0.25**2))
        check("drop.a",a)
        check("rope.T",2*(9.81-a))
        check("shaft.w",-get("drop.v")/0.25)
        check("rail.frame.t",0)
        check("woundLength",get("woundLength")[0]+0.25*get("shaft.phi"))
    else:
        D=4-get("roll.s")
        H=get("guideHeight")
        length=np.hypot(D,H)
        c=D/length
        h=c+0.5
        bias=-H**2*get("roll.v")**2/length**3
        a=h*(9.81-bias)/(3+h*h)
        b=h*a+bias
        tension=9.81-b
        check("roll.a",a)
        check("drop.a",b)
        check("rope.T",tension)
        check("friction",2*a-c*tension)
        check("normal",2*9.81-tension*H/length)
        delta_angle=np.arctan2(H,D)-np.arctan2(H,4)
        check("woundLength",get("woundLength")[0]+0.25*(get("spool.phi")-delta_angle))
    ledger = energy_ledger(file, dest/"instance.json", energy_tol=2e-5,
                           rope_power_tol=1e-7, audited_equations=AUDITED_EQUATIONS[case])
    report = f"{case:15} peak closure {max(abs(ledger.residual)):.3g} J"
    if case in ("SplitSheave", "Oblique", "Yoyo", "Hoist", "Spool", "ElevatedSpool"):
        power = np.max(np.abs(get("ropePower")))
        assert power < 1e-7, (case, power)
        report += f", peak physical rope power {power:.3g} W"
    print(report)


def refusal(case,override,message):
    dest=OUT/case
    mat = dest / "refusal.mat"
    mat.unlink(missing_ok=True)
    cmd=[dest/f"Cases.{case}.exe",f"-override={override}","-r=refusal.mat"]
    result=subprocess.run(cmd,cwd=dest,env=environment(),capture_output=True)
    log=result.stdout+result.stderr
    (dest/"refusal.log").write_bytes(log)
    require_overrides_applied(log.decode(errors="replace"))
    assert result.returncode and message.encode() in log,(result.returncode,log)
    require_effective_overrides(mat, override)
    print(case,override,message,"refused")


if __name__=="__main__":
    for name in NAMES:
        verify(name)
    refusal("Atwood","mu=0.01","sheave slip")
    refusal("Hoist","torque=-8","slack at hoist")
