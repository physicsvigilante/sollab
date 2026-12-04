"""Sampled physical branch witnesses for the qualified level guide."""
import json

import numpy as np
from scipy.io import loadmat

from followup_native import REGIME_SOURCES, output_directory, require_sources
from attribute import Refusal, graph, node_at, owner, cross

PM="PlanarMechanics."
BODY=PM+"Parts.Body"
RIGID=PM+"Parts.FixedTranslation"
GUIDE="Sollab.Mechanics.GuideFriction"
FORCE=PM+"Sources.WorldForce"
SPRING=PM+"Parts.Spring"
V_TOL=1e-7
F_TOL=3e-6
A_TOL=3e-6
N_TOL=1e-6
CASES=("Stock","NearStick","Breakaway","Retuned","Pushed","Smooth")


def model(name):
    j=json.loads((OUT/f"{name}.instance.json").read_bytes())
    kinds,edges=graph(j)
    m=loadmat(OUT/f"{name}_res.mat",chars_as_strings=False)
    ids={"".join(c).strip(" \0"):i for i,c in enumerate(m["name"].T)}
    t=m["data_2"][0]
    def get(k):
        d,r=m["dataInfo"][:2,ids[k]]
        a=np.sign(r)*m[f"data_{d}"][abs(r)-1]
        return np.full(t.shape,a[0]) if d==1 else a
    return kinds,edges,t,get


def world_load(get, port):
    """The external load is the negative native world-frame source cut."""
    return -np.array([get(port+".fx"), get(port+".fy")]), -get(port+".t")


def audit(name):
    kinds,edges,t,get=model(name)

    def scope(ok, reason):
        if not ok:
            raise Refusal(f"{name}: outside the horizontal-pair regime oracle: {reason}")

    def one(candidates, role):
        candidates = list(candidates)
        scope(len(candidates) == 1, f"expected one {role}, found {candidates}")
        return candidates[0]

    scope(t[-1] == 3.1, "requires a 3.1 s trace")
    guide = one((n for n,c in kinds.items() if c==GUIDE), "rider guide")
    world = one((n for n,c in kinds.items() if c==PM+"PlanarWorld"), "planar world")
    def kind(p):return kinds[owner(p)]
    def opposite(p):
        return owner(p)+(".frame_a" if p.endswith(".frame_b") else ".frame_b")
    rider_port = one((p for p in node_at(guide+".frame_b",edges) if kind(p)==BODY), "rider")
    deck = one((p for p in node_at(guide+".frame_a",edges) if kind(p)==RIGID), "rigid deck")
    cart_port = one((p for p in node_at(opposite(deck),edges) if kind(p)==BODY), "cart")
    rider,cart=map(owner,(rider_port,cart_port))
    cart_peers=node_at(cart_port,edges)
    rider_peers=node_at(rider_port,edges)
    push_ports=[p for p in rider_peers if kind(p)==FORCE]
    scope(set(rider_peers) == {guide+".frame_b", *push_ports} and len(push_ports)<=1,
          f"unsupported rider cuts {rider_peers}")
    mount,spring=one(((p,s) for p in cart_peers if kind(p)==RIGID
                     for s in node_at(opposite(p),edges) if kind(s)==SPRING), "rigid spring mount")
    track = one((p for p in cart_peers if kind(p)==PM+"Joints.Prismatic"
                 and p.endswith(".frame_b")), "cart prismatic guide")
    expected_cart = {opposite(deck), mount, track}
    scope(set(cart_peers) == expected_cart,
          f"additional or different cart cuts {sorted(set(cart_peers) - expected_cart)}")
    scope(not node_at(owner(track)+".flange_a", edges), "cart guide has an axial drive")
    scope(np.allclose([get(owner(track)+".e0[1]"), get(owner(track)+".e0[2]")],
                      [[1],[0]], atol=1e-10), "cart guide must be horizontal")
    scope(set(node_at(opposite(mount), edges)) == {spring} and
          set(node_at(deck, edges)) == {guide+".frame_a"},
          "spring mount or guide deck has additional loads")
    def coord(p):
        return np.array([get(p+".x"),get(p+".y")])
    def f(p):
        return np.array([get(p+".fx"),get(p+".fy")])
    def a(b):
        return np.array([get(b+".a[1]"),get(b+".a[2]")])
    vt=np.array([get(guide+".e0[1]"),get(guide+".e0[2]")])
    vn=np.array([get(guide+".n0[1]"),get(guide+".n0[2]")])
    scope(np.allclose(vt, [[1],[0]], atol=1e-10) and np.allclose(vn, [[0],[1]], atol=1e-10),
          "guide axes must be horizontal and vertical")
    gravity=np.array([get(world+".g[1]"),get(world+".g[2]")])
    m,M=get(rider+".m"),get(cart+".m")
    N,fr,v,mode,locked=(get(guide+"."+k) for k in ("N","f_friction","v","mode","locked"))
    rough=get(guide+".isRough") if np.any(get(guide+".useRoughSwitch")) else np.ones_like(t)
    ks,kk=get(guide+".mu_s"),get(guide+".mu_k")
    S=-f(spring)[0]
    P=sum(world_load(get, p)[0][0] for p in push_ports) if push_ports else np.zeros_like(t)
    ar,ac=a(rider)[0],a(cart)[0]
    x=get("extension")
    k=get(owner(spring)+".c_x")
    req=(m*S-M*P)/(M+m)
    reserve=ks*N-abs(req)
    normal=m*(-gravity[1])
    tol=get(guide+".normalTol")
    contact=N-tol>N_TOL
    errs={}
    def check(key,u):
        err=float(np.max(np.abs(u)))
        if not err < 3e-6:
            raise Refusal(f"{name}: horizontal-pair check {key} failed with residual {err:g}")
        errs[key]=err
    check("spring force from relative extension",S+k*x)
    check("guide world cut split",-f(guide+".frame_b")-vt*fr-vn*N)
    check("contact action/reaction",f(guide+".frame_a")+f(guide+".frame_b"))
    check("rigid spring mount transfer",f(mount)-f(spring))
    check("rider independent normal",N-normal)
    check("rider horizontal force balance",m*ar-P-fr)
    check("cart horizontal force balance",M*ac-S+fr)
    check("relative acceleration",get(guide+".a")-ar+ac)
    check("friction power",get(guide+".lossPower")+fr*v)
    if push_ports:
        check("declared world force input",P-get("riderPush"))
    for p,peers,mass in ((rider_port,rider_peers,m),(cart_port,cart_peers,M)):
        b=owner(p)
        check(b+" actual connection force balance",-sum(f(q) for q in peers)+mass*gravity-mass*a(b))
        # Move each source wrench from its native frame to the receiving body's COM.
        net_m=sum(-get(q+".t")+cross(coord(q)-coord(p),-f(q)) for q in peers)
        check(b+" moment balance at COM",net_m-get(b+".I")*get(b+".z"))

    static=contact&(rough>.5)&(abs(v)<=V_TOL)&(reserve>=-F_TOL)&(abs(fr-req)<=F_TOL)&(abs(ar-ac)<=A_TOL)
    sliding=contact&(rough>.5)&(abs(v)>V_TOL)&(abs(fr+kk*N*np.sign(v))<=F_TOL)
    smooth=contact&(rough<.5)&(abs(fr)<=F_TOL)&(mode==2)
    boundary=contact&(rough>.5)&(abs(v)<=V_TOL)&(reserve<-F_TOL)&(abs(ar-ac)>A_TOL)
    boundary &= abs(fr+kk*N*np.sign(ar-ac))<=F_TOL
    scope(all(contact) and not np.any(get(guide+".refusedLiftOff")), "unilateral contact guard failed")
    labels={"static_witness":static,"sliding_witness":sliding,
            "zero_speed_breakaway_witness":boundary,"smooth_contact_witness":smooth}
    supported=np.logical_or.reduce(list(labels.values()))
    clear_slip=abs(v)>V_TOL
    # An unresolved event-side mode is recorded instead of forcing a textbook sign.
    inconsistent=np.where(~supported)[0]
    def point(i):
        return dict(t=float(t[i]),mode=int(mode[i]),locked=bool(locked[i]),v_rel=float(v[i]),
                    a_rel=float((ar-ac)[i]),normal=float(N[i]),friction=float(fr[i]),
                    required_static=float(req[i]),static_margin=float(reserve[i]),
                    spring_force=float(S[i]),external_rider_force=float(P[i]),
                    witnesses=[n for n,flag in labels.items() if flag[i]])
    indices={0,1,len(t)-1,int(np.argmin(abs(t-.5)))}
    event=np.flatnonzero(np.diff(mode))
    for i in event:
        indices.update((i,i+1))
    if name in ("Stock","NearStick"):
        expected=x[0]*np.cos(np.sqrt(k[0]/(M[0]+m[0]))*t)
        check("independent sticking oscillator",x-expected)
        scope(all(static), "sticking control lacks a static witness")
    if name in ("Breakaway","Retuned","Pushed"):
        scope(boundary[0] and reserve[0]<0, "breakaway control lacks a release witness")
        start_direction=-np.sign(req[0])
        kinetic=-kk[0]*normal[0]*start_direction
        # Independent early sliding solution with constant kinetic force and a spring cart.
        early=t<=.01
        omega=np.sqrt(k[0]/M[0])
        equilibrium=-kinetic/k[0]
        expected=equilibrium+(x[0]-equilibrium)*np.cos(omega*t[early])
        check("independent early slipping cart",x[early]-expected)
        check("independent early slipping rider acceleration",ar[early]-(P[0]+kinetic)/m[0])
        scope(np.any(sliding[early]), "early kinetic branch lacks a sliding witness")
    if name=="Smooth":
        scope(all(smooth), "smooth control lacks a smooth-contact witness")
        check("independent smooth cart oscillator",x-x[0]*np.cos(np.sqrt(k[0]/M[0])*t))
        check("independent smooth rider horizontal acceleration",ar)
    return dict(sources=dict(spring=spring,rider_guide=guide,external_rider_ports=push_ports,
                            rider=rider_port,cart=cart_port),
                witnesses={k:int(sum(vv)) for k,vv in labels.items()},
                mode_counts={str(int(k)):int(sum(mode==k)) for k in np.unique(mode)},
                unresolved=int(sum(~supported)),unresolved_samples=[point(i) for i in inconsistent[:6]],
                mode_zero_with_breakaway=int(sum((mode==0)&boundary)),
                nonzero_velocity_without_sliding_witness=int(sum(clear_slip&~sliding&~smooth)),
                maximum_positive_release_stretch=float(((M+m)*ks*normal-M*P)[0]/(m*k)[0]),
                minimum_normal=float(min(N)),minimum_static_margin=float(min(reserve)),
                samples=[point(i) for i in sorted(indices)],checks=errs)


def lift():
    k,e,t,g=model("LiftOffIndicatorGF")
    guide,=[n for n,c in k.items() if c==GUIDE]
    block,=[n for n,c in k.items() if c==BODY]
    load,=[n for n,c in k.items() if c==FORCE]
    N,mode,fr=(g(guide+"."+s) for s in ("N","mode","f_friction"))
    native=g(guide+".t_liftOff")[-1]
    expected=g(block+".m")[0]*9.81/g("liftRate")[0]
    if not (abs(native-expected)<2e-6 and t[-1]==.6):
        raise Refusal("Lift-off indicator scope: expected threshold time and a 0.6 s trace")
    if not (np.max(abs(N-(g(block+".m")*9.81+g(load+".frame_b.fy"))))<3e-6):
        raise Refusal("Lift-off indicator scope: normal reaction residual")
    invalid=N < -N_TOL
    if not (np.all(mode[invalid]==2) and np.max(abs(fr[invalid]))<F_TOL):
        raise Refusal("Lift-off indicator scope: expected free mode and zero friction after invalid contact")
    if not (np.max(abs(g(block+".a[2]")))<A_TOL):
        raise Refusal("Lift-off indicator scope: expected bilateral vertical constraint")
    return dict(native_lift_time=float(native),oracle_time=float(expected),
        event_rows=[dict(t=float(t[i]),N=float(N[i]),mode=int(mode[i]),friction=float(fr[i]))
                    for i in np.flatnonzero(abs(t-native)<.001)],
        invalid_free_samples=int(sum(invalid)),final_normal=float(N[-1]),final_vertical_acceleration=float(g(block+".a[2]")[-1]))


if __name__=="__main__":
    OUT = output_directory()
    require_sources(OUT, REGIME_SOURCES)
    report={}
    for n in CASES:
        report[n]=r=audit(n)
        print(n,r["witnesses"],"mode zero breakaway",r["mode_zero_with_breakaway"],
              "unresolved",r["unresolved"],"release",r["samples"][0],flush=True)
    report["LiftOffIndicatorGF"]=lift()
    print(report["LiftOffIndicatorGF"],flush=True)
    (OUT/"regime-results.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
