"""Bounded attribution probe for the checked component types, with no equation parsing."""
import json

import numpy as np

from verify import HERE, result
from experiment_native import RIGID, graph, owner, rigid_groups

PM = "PlanarMechanics."
TR = "Modelica.Mechanics.Translational.Components."
BODY = PM+"Parts.Body"
RAIL = PM+"Joints.Prismatic"
HINGE = PM+"Joints.Revolute"
GUIDE = "Sollab.Mechanics.GuideFriction"
SPRING, DAMPER = TR+"Spring", TR+"Damper"


class Refusal(ValueError):
    pass


def instance(name):
    return json.loads((HERE/f"{name}.instance.json").read_bytes())


def node_at(port, nodes):
    return sorted(nodes.get(port, set()) - {port})


def cross(p, f):
    return p[0]*f[1]-p[1]*f[0]


def require_close(a, b, context):
    error = float(np.max(np.abs(a-b)))
    if not np.isfinite(error) or error > 1e-7:
        raise Refusal(f"{context}: residual {error:g}")
    return error


def attribute(name, model, out=HERE):
    from followup_native import ROPE_SOURCES, REGIME_SOURCES, require_sources
    from regime_audit import FORCE, SPRING as PLANAR_SPRING, world_load
    from rope_attribute import FIXED, ROPE, ideal_rope, receiving_node, rope_ports, span_load

    t, get = result(name, out)
    kinds, nodes = graph(model)
    rigid = rigid_groups(kinds, nodes)
    extended = any(kind in (ROPE, FORCE) for kind in kinds.values())
    balances, unknowns, cuts, references, rope_evidence = [], [], {}, {}, {}
    i = int(np.argmin(abs(t-.5)))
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
        references[body] = ref[:, i].tolist()
        rows.append(dict(body=body,source=source,port=port,relation=relation,force=f,
                         couple=tau,point=point,lever=point-ref,
                         moment=tau+cross(point-ref,f),witnesses=witnesses))

    def unknown(body, port, reason):
        unknowns.append(dict(receiver=body, source=owner(port), port=port,
                             reason=str(reason)))

    def native_cut(port):
        f, tau, point = wrench(port)
        cuts[port] = dict(force=f[:, i].tolist(), couple=float(tau[i]),
                          point=point[:, i].tolist())
        return f, tau, point

    def rope_neighbor(body, port, ref):
        source = owner(port)
        require_sources(out, ROPE_SOURCES)
        ideal_rope(kinds)
        ports = rope_ports(source, channel)
        index = ports.index(port)
        receiver, peers = receiving_node(port, nodes, kinds, rigid)
        if owner(receiver) != body:
            raise Refusal(f"{port} is owned by {receiver}, outside {body}'s cut")
        f, tau, center = native_cut(port)
        tension = channel(source + ".T")
        n = len(ports) - 2
        margins = {
            "tension": np.min(tension),
            "leg_above_limit": min(np.min(channel(f"{source}.L_seg[{j}]"))
                                   for j in range(1, n+2)) - channel(source+".minLegLength")[0],
        }
        if n:
            wraps = [channel(f"{source}.wrap[{j}]") for j in range(1, n+1)]
            margins["wrap_above_limit"] = min(np.min(np.minimum(w, 2*np.pi-w)) for w in wraps) - channel(source+".minWrap")[0]
        if any(not np.isfinite(margin) or margin <= 0 for margin in margins.values()):
            raise Refusal(f"{source} outside taut, nondegenerate scope: {margins}")
        terms = []
        for span in range(max(1, index), min(n+1, index+1)+1):
            a, b, u, load = span_load(source, span, channel)
            point, force = (a, load) if span == index+1 else (b, -load)
            check(np.linalg.norm(u, axis=0), 1, f"{source} span {span} unit tangent")
            check(b-a, channel(f"{source}.L_seg[{span}]")*u, f"{source} span {span} geometry")
            terms.append((span, point, force))
        check(sum(force for _, _, force in terms), -f, port+" signed force")
        check(sum(cross(point-center, force) for _, point, force in terms), -tau, port+" center moment")
        for peer in peers:
            native_cut(peer)
        check(sum(xy(p, ("fx","fy")) for p in [port]+peers), vec(zero), port+" node force")
        check(sum(channel(p+".t") for p in [port]+peers), zero, port+" node couple")
        guards = {key: bool(channel(source+"."+key)[0])
                  for key in ("checkTaut", "allowZeroTension", "stopAtDomainBoundary")}
        rope_evidence[source] = dict(sample_tension=float(tension[i]), guards=guards,
                                     release_tension=float(tension[0]),
                                     minimum_margins={k: float(v) for k,v in margins.items()})
        for span, point, force in terms:
            add(body, source, port, f"PlanarRope tangent at span {span}", force, zero, point, ref,
                [source+".T", f"{source}.u[{span},:]", f"{source}.Ta[{span},:]", f"{source}.Tb[{span},:]"])

    def planar_node(body, endpoint, ref, visited):
        for peer in node_at(endpoint, nodes):
            if peer in visited:
                continue
            visited.add(peer)
            try:
                planar_neighbor(body, peer, ref, visited)
            except (ValueError, KeyError) as error:
                unknown(body, peer, error)

    def planar_neighbor(body, endpoint, ref, visited):
        source = owner(endpoint)
        kind = kinds[source]
        f,tau,point = native_cut(endpoint)
        if kind == ROPE:
            rope_neighbor(body, endpoint, ref)
            return
        if kind == FORCE:
            require_sources(out, {FORCE: REGIME_SOURCES[FORCE]})
            load, couple = world_load(channel, endpoint)
            add(body,source,endpoint,"external world-frame cut",load,couple,point,ref,
                [endpoint+".fx",endpoint+".fy",endpoint+".t"])
            return
        if kind == PLANAR_SPRING:
            add(body,source,endpoint,"planar spring cut",-f,-tau,point,ref,
                [endpoint+".fx",endpoint+".fy",endpoint+".t"])
            return
        if kind in RIGID:
            far = source+(".frame_b" if endpoint.endswith(".frame_a") else ".frame_a")
            if far in visited:
                return
            visited.add(far)
            peers = node_at(far,nodes)
            if len(peers) == 1:
                f_far,tau_far,p_far = wrench(peers[0])
                check(-f,-f_far,source+" rigid force")
                check(-tau+cross(point-ref,-f),-tau_far+cross(p_far-ref,-f_far),
                      source+" rigid moment transport")
            planar_node(body,far,ref,visited)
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
            peers=node_at(source+".flange_a",nodes)
            axial=vec(zero)
            for p in peers:
                if kinds[owner(p)] not in (SPRING,DAMPER):
                    unknown(body, p, f"Unknown rail drive through {endpoint}")
                    continue
                drive=-channel(p+".f")*axis
                axial+=drive
                add(body,owner(p),p,"MSL constitutive flow through prismatic axis",
                    drive,zero,point,ref,[p+".f",source+".e0"])
            if any(kinds[owner(p)] not in (SPRING,DAMPER) for p in peers):
                return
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
        first_unknown=len(unknowns)
        if kinds[body]==TR+"Mass":
            ref=vec(channel(body+".s"))
            for port in (body+".flange_a",body+".flange_b"):
                for p in node_at(port,nodes):
                    if kinds[owner(p)] == TR+"Mass":
                        raise Refusal(f"Cannot allocate force at {port}: {p}")
                    if kinds[owner(p)] not in (SPRING,DAMPER):
                        unknown(body, p, f"No flange attribution semantics at {port}")
                        continue
                    f=vec(-channel(p+".f"))
                    point=vec(channel(p+".s"))
                    add(body,owner(p),p,"MSL spring or damper endpoint law",f,zero,point,ref,[p+".f",p+".s"])
                    check(channel(owner(p)+".flange_a.f")+channel(owner(p)+".flange_b.f"),zero,p+" reciprocal pair")
            target_f=vec(channel(body+".m")*channel(body+".a"))
            target_t=zero
        else:
            port=body+".frame_a"
            ref=xy(port)
            other_bodies = sorted(p for p in rigid.get(port, {port}) - {port}
                                  if kinds[owner(p)] == BODY)
            if other_bodies:
                if not extended:
                    raise Refusal(f"No attribution semantics for {other_bodies[0]} ({BODY})")
                for peer in sorted(rigid[port] - {port}):
                    if kinds[owner(peer)] not in RIGID:
                        unknown(body, peer, f"Ambiguous inertial ownership with {other_bodies}")
                native_cut(port)
            else:
                if extended:
                    native_cut(port)
                planar_node(body,port,ref,{port})
            mass=channel(body+".m")
            gravity=mass*channel(world+".g[1]",world+".g[2]")
            add(body,world,world,"uniform gravity through the COM",gravity,zero,ref,ref,
                [world+".g",body+".m"])
            target_f=mass*channel(body+".a[1]",body+".a[2]")
            target_t=channel(body+".I")*channel(body+".z")
        if len(unknowns) == first_unknown:
            try:
                check(sum(r["force"] for r in rows[first:]),target_f,body+" Newton")
                check(sum(r["moment"] for r in rows[first:]),target_t,body+" Euler about COM")
            except Refusal as error:
                unknown(body, port, error)
        missing = unknowns[first_unknown:]
        balances.append(dict(body=body, status="incomplete" if missing else "verified complete",
                             unknowns=missing))

    for source, kind in kinds.items():
        if kind != ROPE:
            continue
        try:
            ports = rope_ports(source, channel)
        except (ValueError, KeyError) as error:
            unknown(None, source, error)
            continue
        for port in ports:
            support = None
            try:
                receiver, _ = receiving_node(port, nodes, kinds, rigid)
                if kinds[owner(receiver)] == FIXED:
                    support = owner(receiver)
                    ref = xy(receiver)
                    references[support] = ref[:, i].tolist()
                    native_cut(port)
                    rope_neighbor(support, port, ref)
            except (ValueError, KeyError) as error:
                if not any(entry["port"] == port for entry in unknowns):
                    unknown(support, port, error)

    subsystem, contact_modes = [], {}
    if world and not (extended or unknowns):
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

    if world:
        for n,c in kinds.items():
            if c==GUIDE:
                mode=channel(n+".mode")
                contact_modes[n]={"mode_at_sample":int(mode[i]),"mode_at_release":int(mode[0]),
                                  "normal_at_sample":float(channel(n+".N")[i]),
                                  "minimum_normal":float(min(channel(n+".N"))),
                                  "refused_lift_off":bool(np.any(channel(n+".refusedLiftOff")))}
    numeric={"force","couple","point","lever","moment"}
    record=[{k:(v[...,i].tolist() if k in numeric else v) for k,v in r.items()} for r in rows]
    report = dict(sample_s=float(t[i]),frame="world x/y, CCW moments; COM reference",
                rows=record,subsystem=subsystem,contact=contact_modes,
                checks=dict(checks),native_channels=sorted(reads))
    if extended or unknowns:
        for row in record:
            row["receiver"] = row["body"]
            row["moment_reference"] = references[row["body"]]
        for entry in unknowns:
            entry["point"] = cuts.get(entry["port"], {}).get("point")
            entry["moment_reference"] = references.get(entry["receiver"])
        for n, mode in contact_modes.items():
            mode["normal_above_limit"] = float(np.min(channel(n+".N")-channel(n+".normalTol")))
            mode["event_side"] = "sampled native mode and friction; event-side law unresolved"
        report.update(balances=balances, unknowns=unknowns, native_cuts=cuts, ropes=rope_evidence,
                      subsystem_status="out of scope for the single-support aggregate check",
                      native_channels=sorted(reads))
    return report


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
