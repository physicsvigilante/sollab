"""Attribute indexed PlanarRope ports on verified body/fixed/rail nodes."""
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from attribute import cross, node_at, owner, require_close

OUT=Path(__file__).resolve().parent/"routed-rope"
ROPE="Sollab.Ropes.PlanarRope"
BODY="PlanarMechanics.Parts.Body"
FIXED="PlanarMechanics.Parts.Fixed"
RAIL="PlanarMechanics.Joints.Prismatic"
CASES={"TwoPulleyOblique":2, "ThreeMovablePulley":.25, "TwoPulleyRenamed":2}


def endpoint(ref):
    return ".".join(p["name"]+("["+",".join(map(str,p["subscripts"]))+"]"
                              if p.get("subscripts") else "") for p in ref["parts"])


def receiving_node(port, edges, kinds):
    peers=node_at(port,edges)
    receivers=[p for p in peers if kinds[owner(p)] in (BODY,FIXED)]
    if len(receivers)!=1 or any(kinds[owner(p)] not in (BODY,FIXED,RAIL,ROPE) for p in peers):
        raise ValueError(f"Ambiguous receiver for {port}: {peers}")
    return receivers[0],peers


def audit(name, stop):
    instance=json.loads((OUT/f"{name}.instance.json").read_bytes())
    kinds={}
    for e in instance["elements"]:
        if e["$kind"]!="component" or e.get("condition") in (False,{"binding":False}):
            continue
        c=e["type"]
        kinds[e["name"]]=c if isinstance(c,str) else c["name"]
    edges=[tuple(endpoint(c[side]) for side in ("lhs","rhs")) for c in instance["connections"]
           if all(owner(endpoint(c[side])) in kinds for side in ("lhs","rhs"))]
    r,=[n for n,c in kinds.items() if c==ROPE]
    mat=loadmat(OUT/f"{name}_res.mat",chars_as_strings=False)
    indices={"".join(col).strip(" \0"):i for i,col in enumerate(mat["name"].T)}
    t=mat["data_2"][0]
    assert t[-1]==stop and all(np.isfinite(t))
    sample=int(np.argmin(abs(t-stop/2)))
    zero=np.zeros_like(t)
    zv=np.array([zero,zero])
    checks={}

    def get(k):
        d,j=mat["dataInfo"][:2,indices[k]]
        a=np.sign(j)*mat[f"data_{d}"][abs(j)-1]
        return np.full(t.shape,a[0]) if d==1 else a

    def rg(k): return get(r+"."+k)
    def xy(p): return np.array([get(p+".x"),get(p+".y")])
    def force(p): return np.array([get(p+".fx"),get(p+".fy")])
    def velocity(p):
        b=owner(p)
        return np.array([get(b+".v[1]"),get(b+".v[2]")]) if kinds[b]==BODY else zv
    def check(k,a,b):
        checks[k]=require_close(a,b,k)
    def point(k,i): return np.array([rg(f"{k}[{i},{j}]") for j in (1,2)])
    def val(x): return x[...,sample].tolist()
    def norm(x): return np.linalg.norm(x,axis=0)

    n=int(rg("nPulleys")[0])
    ports=[r+".frame_start"]+[f"{r}.frame_pulley[{i}]" for i in range(1,n+1)]+[r+".frame_end"]
    attached=[receiving_node(p,edges,kinds) for p in ports]
    nodes=[xy(p) for p in ports]
    vs=[velocity(receiver) for receiver,_ in attached]
    contribution=[[] for _ in ports]
    tension=rg("T")
    radii=[rg(f"R[{i}]") for i in range(1,n+1)]
    planes=[int(rg(f"pulleyPlane[{i}]")[0]) for i in range(1,n+1)]
    start_mount,end_mount=(int(rg(k)[0]) for k in ("startMountPulley","endMountPulley"))
    length_rate=zero.copy()
    segments=[]
    disk_margins=[]
    span_margins=[]
    exemptions=[]
    for i in range(n):
        for j in range(i+1,n):
            if planes[i]==planes[j]:
                disk_margins.append(float(min(norm(nodes[i+1]-nodes[j+1])-radii[i]-radii[j])))
    for i in range(1,n+2):
        a,b,u=point("Ta",i),point("Tb",i),point("u",i)
        leg=rg(f"L_seg[{i}]")
        F=tension*u
        check(f"span {i} unit tangent",norm(u),1)
        check(f"span {i} geometry",b-a,leg*u)
        check(f"span {i} reciprocal moment",cross(a,F)+cross(b,-F),zero)
        for index,p,f in ((i-1,a,F),(i,b,-F)):
            distance=radii[index-1] if 0<index<=n else zero
            check(f"span {i} radial seat at node {index}",norm(p-nodes[index]),distance)
            check(f"span {i} tangential force at node {index}",np.sum((p-nodes[index])*u,axis=0),zero)
            contribution[index].append((i,p,f))
        length_rate+=np.sum(u*(vs[i]-vs[i-1]),axis=0)
        segments.append(dict(span=i,tangent=val(u),length=val(leg),Ta=val(a),Tb=val(b),
                             from_port=ports[i-1],to_port=ports[i],tension=val(tension)))
        adjacent=[j for j in (i-1,i) if 1<=j<=n]
        for j in range(1,n+1):
            if j in adjacent or not any(planes[j-1]==planes[k-1] for k in adjacent):
                continue
            if (i==1 and j==start_mount) or (i==n+1 and j==end_mount):
                exemptions.append([i,j])
                continue
            delta=nodes[j]-a
            projection=np.clip(np.sum(delta*u,axis=0),0,leg)
            span_margins.append(float(min(norm(delta-u*projection)-radii[j-1])))

    wraps=[rg(f"wrap[{i}]") for i in range(1,n+1)]
    lengths=[rg(f"L_seg[{i}]") for i in range(1,n+2)]
    check("straight lengths plus arcs",sum(lengths)+sum(R*w for R,w in zip(radii,wraps)),rg("L_total"))
    check("fixed length",rg("L_total"),rg("L0"))
    check("length Jacobian times node velocity",length_rate,zero)
    tol=rg("clearanceTol")[0]
    margins=dict(minimum_tension=float(min(tension)),
                 leg_above_limit=float(min(min(L) for L in lengths)-rg("minLegLength")[0]),
                 wrap_angle_above_limit=float(min(min(min(w),min(2*np.pi-w)) for w in wraps)-rg("minWrap")[0]),
                 disk_gap_above_guard=min(disk_margins)+tol if disk_margins else None,
                 nonincident_span_gap_above_guard=min(span_margins)+tol if span_margins else None)
    assert all(v is None or v>0 for v in margins.values()),margins

    net_force=zv.copy()
    net_moment=zero.copy()
    power=zero.copy()
    rows=[]
    for j,(p,(receiver,peers)) in enumerate(zip(ports,attached)):
        f=sum(q[2] for q in contribution[j])
        tau=sum(cross(pt-nodes[j],F) for _,pt,F in contribution[j])
        check(p+" signed force",f,-force(p))
        check(p+" centre moment",tau,-get(p+".t"))
        check(p+" connection force sum",sum(force(q) for q in [p]+peers),zv)
        check(p+" connection couple sum",sum(get(q+".t") for q in [p]+peers),zero)
        for q in peers:
            check(p+" coincident with "+q,nodes[j],xy(q))
        net_force+=f
        net_moment+=tau+cross(nodes[j],f)
        power+=np.sum(f*vs[j],axis=0)
        rows.append(dict(source=r,source_port=p,receiver=receiver,reference=val(nodes[j]),
                         force=val(f),moment_about_reference=val(tau),recipient_power=val(np.sum(f*vs[j],axis=0)),
                         contributions=[dict(span=i,point=val(pt),force=val(F),moment=val(cross(pt-nodes[j],F)))
                                        for i,pt,F in contribution[j]]))
    check("net rope force",net_force,zv)
    check("net rope moment about world origin",net_moment,zero)
    check("rope power versus native",power,rg("totalPower"))
    check("rope power versus length rate",power,-tension*length_rate)
    check("zero ideal rope power",power,zero)

    world,=[x for x,c in kinds.items() if c=="PlanarMechanics.PlanarWorld"]
    g=np.array([get(world+".g[1]"),get(world+".g[2]")])
    balances=[]
    for receiver in dict.fromkeys(receiver for receiver,_ in attached):
        b=owner(receiver)
        if kinds[b]!=BODY:
            continue
        peers=node_at(receiver,edges)
        rail_ports=[p for p in peers if kinds[owner(p)]==RAIL]
        if any(kinds[owner(p)] not in (RAIL,ROPE) for p in peers):
            raise ValueError(f"Unattributed force on {receiver}")
        rope_ports=[p for p in peers if p in ports]
        mass=get(b+".m")
        gravity=mass*g
        F=gravity-sum(force(p) for p in peers)
        M=-sum(get(p+".t") for p in peers)
        check(b+" Newton balance",F,mass*np.array([get(b+".a[1]"),get(b+".a[2]")]))
        check(b+" Euler balance",M,get(b+".I")*get(b+".z"))
        balances.append(dict(body=b,rope_ports=rope_ports,rail_ports=rail_ports,
                             constraint_force=val(-sum(force(p) for p in rail_ports)),
                             gravity=val(gravity),acceleration_force=val(F),moment_at_com=val(M)))
    record=dict(time=float(t[sample]),axes="world x/y; CCW moments about stated reference",
                L0=val(rg("L0")),ports=rows,spans=segments,bodies=balances,
                minimum_margins=margins,declared_span_pulley_exemptions=exemptions,checks=checks)
    return record, np.array([t,tension,rg("L_total"),*nodes[0],*nodes[-2]])


if __name__=="__main__":
    audited={name:audit(name,t) for name,t in CASES.items()}
    rename_error=require_close(audited["TwoPulleyOblique"][1],audited["TwoPulleyRenamed"][1],"renamed trajectory")
    # Two bodies on the same rope node; a port resultant cannot allocate their shares.
    try:
        receiving_node("route.frame_start",[("route.frame_start","a.frame_a"),("a.frame_a","b.frame_a")],
                       {"route":ROPE,"a":BODY,"b":BODY})
    except ValueError as error:
        refusal=str(error)
    else:
        raise AssertionError("Ambiguity control failed")
    evidence={n:v[0] for n,v in audited.items()}
    evidence["controls"]=dict(rename_error=rename_error,synthetic_multi_receiver_refusal=refusal)
    (OUT/"rope-attribution.json").write_text(json.dumps(evidence,indent=2)+"\n")
    for n,(row,_) in audited.items():
        print(n,"t",row["time"],"L0",row["L0"],"margins",row["minimum_margins"])
        print("max residual",max(row["checks"].values()),"mount exemptions",row["declared_span_pulley_exemptions"])
    print("rename residual:",rename_error,"refusal:",refusal)
