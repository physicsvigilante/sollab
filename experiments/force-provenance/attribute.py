"""Bounded attribution probe for the checked component types, with no equation parsing."""
import json

import numpy as np

from verify import HERE, result

PM = "PlanarMechanics."
TR = "Modelica.Mechanics.Translational.Components."
BODY = PM+"Parts.Body"
RIGID = {PM+"Parts.FixedTranslation", PM+"Parts.FixedRotation"}
RAIL = PM+"Joints.Prismatic"
HINGE = PM+"Joints.Revolute"
GUIDE = "Sollab.Mechanics.GuideFriction"
SPRING, DAMPER = TR+"Spring", TR+"Damper"


class Refusal(ValueError):
    pass


def instance(name):
    return json.loads((HERE/f"{name}.instance.json").read_bytes())


def graph(node):
    kinds, edges = {}, []
    for e in node["elements"]:
        if e["$kind"] == "extends":
            inherited, connections = graph(e["baseClass"])
            kinds.update(inherited)
            edges.extend(connections)
        if e["$kind"] == "component":
            condition = e.get("condition", True)
            if isinstance(condition, dict):
                condition = condition.get("binding")
            if type(condition) is not bool:
                raise Refusal(f"Unresolved activation: {e['name']}")
            kind = e["type"]
            if "dimensions" in e:
                raise Refusal(f"Array component: {e['name']}")
            if condition:
                kinds[e["name"]] = kind if isinstance(kind, str) else kind["name"]
    for c in node.get("connections", []):
        a, b = (".".join(p["name"] for p in c[side]["parts"]) for side in ("lhs","rhs"))
        if all(owner(port) in kinds for port in (a,b)):
            edges.append((a,b))
    return kinds, edges


def owner(port):
    return port.split(".")[0]


def node_at(port, edges):
    found = {port}
    while True:
        more = found | {b for a,b in edges if a in found} | {a for a,b in edges if b in found}
        if more == found:
            return sorted(found-{port})
        found = more


def cross(p, f):
    return p[0]*f[1]-p[1]*f[0]


def require_close(a, b, context):
    error = float(np.max(np.abs(a-b)))
    if error > 1e-7:
        raise Refusal(f"{context}: residual {error:g}")
    return error


def attribute(name, model):
    t, get = result(name)
    kinds, edges = graph(model)
    zero = np.zeros_like(t)
    bodies = [n for n,c in kinds.items() if c in (BODY, TR+"Mass")]
    rows, checks = [], []
    reads = set()
    world = next((n for n,c in kinds.items() if c==PM+"PlanarWorld"), None)

    def channel(*keys):
        reads.update(keys)
        return get(*keys)

    def xy(port, suffix=("x","y")):
        return channel(*(f"{port}.{k}" for k in suffix))

    def wrench(port):
        return xy(port,("fx","fy")), channel(port+".t"), xy(port)

    def check(a,b,label):
        checks.append((label,require_close(a,b,label)))

    def vec(x):
        return np.array([x,zero])

    def add(body, source, port, relation, f, tau, point, ref, witnesses):
        rows.append(dict(body=body,source=source,port=port,relation=relation,force=f,
                         couple=tau,point=point,lever=point-ref,
                         moment=tau+cross(point-ref,f),witnesses=witnesses))

    def planar_neighbor(body, endpoint, ref):
        source = owner(endpoint)
        kind = kinds[source]
        f,tau,point = wrench(endpoint)
        if kind in RIGID:
            far = source+(".frame_b" if endpoint.endswith(".frame_a") else ".frame_a")
            peers = node_at(far,edges)
            if len(peers)!=1 or kinds[owner(peers[0])] not in RIGID|{HINGE,GUIDE,RAIL}:
                raise Refusal(f"Ambiguous rigid transfer at {far}: {peers}")
            direct = peers[0]
            f_far,tau_far,p_far = wrench(direct)
            check(-f,-f_far,source+" rigid force")
            check(-tau+cross(point-ref,-f),-tau_far+cross(p_far-ref,-f_far),
                  source+" rigid moment transport")
            planar_neighbor(body,direct,ref)
            return
        if kind == GUIDE and endpoint.endswith(".frame_b"):
            axis = channel(source+".e0[1]",source+".e0[2]")
            normal = channel(source+".n0[1]",source+".n0[2]")
            n,friction = channel(source+".N",source+".f_friction")
            check(-f,normal*n+axis*friction,source+" local force split")
            add(body,source+".normal",endpoint,"GuideFriction.N along n0",normal*n,zero,point,ref,[source+".N",source+".n0"])
            add(body,source+".friction",endpoint,"GuideFriction.f_friction along e0",axis*friction,zero,point,ref,[source+".f_friction",source+".e0",source+".mode"])
            if np.max(abs(tau))>1e-9:
                add(body,source+".guide_couple",endpoint,"orientation constraint couple",vec(zero),-tau,point,ref,[endpoint+".t"])
            return
        if kind == RAIL and endpoint.endswith(".frame_b"):
            axis=channel(source+".e0[1]",source+".e0[2]")
            peers=node_at(source+".flange_a",edges)
            axial=vec(zero)
            for p in peers:
                if kinds[owner(p)] not in (SPRING,DAMPER):
                    raise Refusal(f"Unknown rail drive at {p}")
                drive=-channel(p+".f")*axis
                axial+=drive
                add(body,owner(p),p,"MSL constitutive flow through prismatic axis",
                    drive,zero,point,ref,[p+".f",source+".e0"])
            check(np.sum((-f-axial)*axis,axis=0),zero,source+" separated rail reaction")
            add(body,source,endpoint,"remaining transverse rail reaction and guide couple",
                -f-axial,-tau,point,ref,[endpoint+".fx",endpoint+".fy",endpoint+".t"])
            return
        if kind not in (HINGE,GUIDE,RAIL):
            raise Refusal(f"No attribution semantics for {endpoint} ({kind})")
        add(body,source,endpoint,"joint cut reaction; aggregate at this boundary",
            -f,-tau,point,ref,[endpoint+".fx",endpoint+".fy",endpoint+".t"])

    for body in bodies:
        first=len(rows)
        if kinds[body]==TR+"Mass":
            ref=vec(channel(body+".s"))
            for port in (body+".flange_a",body+".flange_b"):
                for p in node_at(port,edges):
                    if kinds[owner(p)] not in (SPRING,DAMPER):
                        raise Refusal(f"Cannot allocate force at {port}: {p}")
                    f=vec(-channel(p+".f"))
                    point=vec(channel(p+".s"))
                    add(body,owner(p),p,"MSL spring or damper endpoint law",f,zero,point,ref,[p+".f",p+".s"])
                    check(channel(owner(p)+".flange_a.f")+channel(owner(p)+".flange_b.f"),zero,p+" reciprocal pair")
            target_f=vec(channel(body+".m")*channel(body+".a"))
            target_t=zero
        else:
            port=body+".frame_a"
            ref=xy(port)
            for p in node_at(port,edges):
                planar_neighbor(body,p,ref)
            mass=channel(body+".m")
            gravity=mass*channel(world+".g[1]",world+".g[2]")
            add(body,world,world,"uniform gravity through the COM",gravity,zero,ref,ref,
                [world+".g",body+".m"])
            target_f=mass*channel(body+".a[1]",body+".a[2]")
            target_t=channel(body+".I")*channel(body+".z")
        check(sum(r["force"] for r in rows[first:]),target_f,body+" Newton")
        check(sum(r["moment"] for r in rows[first:]),target_t,body+" Euler about COM")

    subsystem, contact_modes = [], {}
    i=int(np.argmin(abs(t-.5)))
    if world:
        # One fixed boundary frame in these four assemblies. This aggregate includes actuation.
        supports = [n+".frame" for n,c in kinds.items() if c==PM+"Parts.Fixed"]
        if len(supports)!=1:
            raise Refusal("Subsystem support cut is not unique")
        support=supports[0]
        f,tau,p=wrench(support)
        fs,ms=-f,-tau+cross(p,-f)
        subsystem.append(dict(source=support,kind="external aggregate support cut",
                              point=p[:,i].tolist(),force=(-f[:,i]).tolist(),
                              moment_about_world_origin=float(ms[i])))
        for body in bodies:
            pos=xy(body+".frame_a")
            m=channel(body+".m")
            grav=m*channel(world+".g[1]",world+".g[2]")
            subsystem.append(dict(source=world,body=body,kind="external gravity",
                                  point=pos[:,i].tolist(),force=grav[:,i].tolist(),
                                  moment_about_world_origin=float(cross(pos,grav)[i])))
            fs+=grav-m*channel(body+".a[1]",body+".a[2]")
            ms+=cross(pos,grav-m*channel(body+".a[1]",body+".a[2]"))-channel(body+".I")*channel(body+".z")
        check(fs,vec(zero),"subsystem force about fixed world")
        check(ms,zero,"subsystem moment about fixed world origin")
        for n,c in kinds.items():
            if c in RIGID|{HINGE,RAIL,GUIDE}:
                fa,ta,pa=wrench(n+".frame_a")
                fb,tb,pb=wrench(n+".frame_b")
                check(fa+fb,vec(zero),n+" reciprocal port forces")
                check(ta+tb+cross(pb-pa,fb),zero,n+" reciprocal port wrenches")
                if c==HINGE:
                    check(pb,pa,n+" common pivot point")
                    check(tb,zero,n+" unactuated hinge torque")
                if c in (RAIL,GUIDE):
                    e=channel(n+".e0[1]",n+".e0[2]")
                    check(pb-pa,e*channel(n+".s"),n+" translating guide constraint")

            if c==GUIDE:
                mode=channel(n+".mode")
                contact_modes[n]={"mode_at_sample":int(mode[i]),"mode_at_release":int(mode[0]),
                                  "normal_at_sample":float(channel(n+".N")[i]),
                                  "minimum_normal":float(min(channel(n+".N"))),
                                  "refused_lift_off":bool(np.any(channel(n+".refusedLiftOff")))}
    numeric={"force","couple","point","lever","moment"}
    record=[{k:(v[...,i].tolist() if k in numeric else v) for k,v in r.items()} for r in rows]
    return dict(sample_s=float(t[i]),frame="world x/y, CCW moments; COM reference",
                rows=record,subsystem=subsystem,contact=contact_modes,
                checks=dict(checks),native_channels=sorted(reads))


if __name__=="__main__":
    cases=("SpringMass","CartPendulum","SpringCartPendulum","MovingWedgeGF","HeldOut")
    outputs={name:attribute(name,instance(name)) for name in cases}
    try:
        attribute("SharedNode",instance("SharedNode"))
    except Refusal as error:
        outputs["ambiguity_control"]={"kind":"simulated model with two bodies on one rigid node",
                                      "refusal":str(error)}
    else:
        raise AssertionError("Ambiguous graph was silently attributed")
    (HERE/"attribution-samples.json").write_text(json.dumps(outputs,indent=2)+"\n")
    for name in cases:
        run=outputs[name]
        print(name,len(run["rows"]),"contributions",max(run["checks"].values()),"peak residual")
    print(outputs["ambiguity_control"])
