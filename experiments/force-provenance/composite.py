"""Audit exact cuts, rigid boundaries and the shared-node refusals."""
import argparse
import json
from pathlib import Path

import numpy as np

from attribute import BODY, RIGID, TR, Refusal, cross
from composite_oracle import predict
from experiment_native import HERE, graph, owner, read_instance, rigid_groups, simulate_cases
from native_toolchain import load_mat

RTOL = 1e-9
ATOL = 1e-10


def chronological_error(expected, actual):
    expected, actual = np.asarray(expected), np.asarray(actual)
    np.testing.assert_allclose(actual, expected, rtol=RTOL, atol=ATOL)
    return float(np.max(np.abs(actual - expected)) / max(ATOL, np.max(np.abs(expected))))


def single_receiver(node, kinds, receiver_type):
    receivers = sorted(p for p in node if kinds[owner(p)] == receiver_type)
    if len(receivers) != 1:
        raise Refusal(f"Ambiguous source allocation: {receivers}")
    return receivers[0]


def expect_refusal(node, kinds, receiver_type):
    try:
        single_receiver(node, kinds, receiver_type)
    except Refusal as exc:
        return str(exc)
    raise AssertionError("Ambiguous source allocation was accepted")


def vector(s, p, suffix):
    return np.array([s[f"{p}.{field}"] for field in suffix])


def pendulum(instance, samples):
    kinds, nodes = graph(instance)
    frames = {p for p in nodes if p.split(".", 1)[1].split("[", 1)[0]
              in ("frame_a", "frame_b", "frame", "frame_start", "frame_end", "frame_pulley")}
    def scope(ok, reason):
        if not ok:
            raise Refusal(f"Outside the CompositeBody pendulum oracle: {reason}")

    scope(all(nodes[p] <= frames for p in frames), "non-frame member on a planar cut")
    rigid_membership = rigid_groups(kinds, nodes)
    cluster = {p for p in rigid_membership.get("A.frame_a", ()) if kinds[owner(p)] in RIGID | {BODY}}
    bodies = sorted(owner(p) for p in cluster if kinds[owner(p)] == BODY)
    scope(bodies == list("ABC"), f"requires the A/B/C rigid cluster, found {bodies}")
    scope(nodes.get("toD.frame_b", set()) & {"D.frame_a"},
          "requires the D pendulum boundary")
    scope(single_receiver(nodes["toD.frame_b"], kinds, BODY) == "D.frame_a",
          "requires D as unique receiver")
    scope("D.frame_a" not in rigid_membership["A.frame_a"], "D must move independently of A/B/C")
    refusal = expect_refusal(nodes["A.frame_a"], kinds, BODY)

    # Pure connection sets define cuts. Rigid unions are used only for membership.
    boundary_peers = set.union(*(nodes[p] for p in cluster)) - cluster
    external = {peer: nodes[peer] & cluster for peer in boundary_peers}
    scope(set(external) == {"pivot.frame_b", "push.frame_b", "hinge.frame_a"},
          f"requires the pivot, push and hinge cuts, found {sorted(external)}")
    scope(all(len(ports) == 1 for ports in external.values()), "each boundary needs one attachment")
    geometry, rotation, d_motion, closure, hinge_pair = [], [], [], [], []
    native, attributed, oracle, records = [], [], [], []
    for s in samples:
        cut = {p: vector(s, p, ("fx", "fy", "t")) for p in sorted(frames)}
        pos = {p: vector(s, p, ("x", "y")) for p in frames}
        phi = s["A.frame_a.phi"]
        c, sn = np.cos(phi), np.sin(phi)
        to_local = np.array([[c, sn], [-sn, c]])
        ref = pos["pivot.frame_b"]
        for node in {frozenset(group) for p, group in nodes.items() if p in frames}:
            closure.append(sum(cut[p] for p in node))
        offsets = {name: pos[name + ".frame_a"] - ref for name in bodies}
        geometry.append([(to_local @ (offsets[name] - offsets["A"])) for name in "BC"])
        rotation.append([s[name + ".frame_a.phi"] - phi for name in "BC"])
        d_motion.append([*(to_local @ (pos["D.frame_a"] - pos["A.frame_a"])),
                         s["D.frame_a.phi"] - phi])
        masses = {name: s[name + ".m"] for name in bodies}
        mass = sum(masses.values())
        cm = sum(masses[name] * offsets[name] for name in bodies) / mass
        io = sum(s[name + ".I"] + masses[name] * (offsets[name] @ offsets[name])
                 for name in bodies)
        g = np.array([s["g[1]"], s["g[2]"]])
        loads = {}
        for peer, ports in sorted(external.items()):
            port, = ports
            loads[peer] = (pos[port], -cut[peer])
        for name in bodies:
            loads[f"gravity:{name}"] = (pos[name + ".frame_a"], np.r_[masses[name] * g, 0])
        moment = sum(cross(point - ref, wrench[:2]) + wrench[2]
                     for point, wrench in loads.values())
        hinge_pair.append(cut["hinge.frame_a"] + cut["hinge.frame_b"])
        closure.append(np.r_[pos["hinge.frame_a"] - pos["hinge.frame_b"], cut["hinge.frame_a"][2]])
        native.append(dict(alpha=s["pivot.z"], pivot=cut["toP.frame_a"][:2],
                           hinge=cut["toHinge.frame_b"][:2], push=cut["toLoad.frame_b"][:2]))
        attributed.append(dict(alpha=moment / io, pivot=loads["pivot.frame_b"][1][:2],
                               hinge=loads["hinge.frame_a"][1][:2], push=loads["push.frame_b"][1][:2],
                               mass=mass, cm=cm, inertia=io))
        oracle.append(predict(s))
        records.append(dict(cuts=cut, pivot_position=ref,
                            loads={name: dict(point=point, lever=point - ref, wrench=wrench,
                                              moment=cross(point - ref, wrench[:2]) + wrench[2])
                                   for name, (point, wrench) in loads.items()},
                            hinge_on_D=-cut["hinge.frame_b"]))
    for key in ("alpha", "pivot", "hinge", "push"):
        chronological_error([o[key] for o in native], [a[key] for a in attributed])
    errors = {key: {label: chronological_error([o[key] for o in oracle], [a[key] for a in rows])
                    for label, rows in (("native", native), ("attributed", attributed)) if key in rows[0]}
              for key in oracle[0]}
    chronological_error(np.broadcast_to(geometry[0], np.shape(geometry)), geometry)
    position_error = float(np.max(np.abs(geometry - np.asarray(geometry[0]))))
    angle_error = float(np.max(np.abs(rotation)))
    scope(angle_error < ATOL and np.max(np.ptp(d_motion, axis=0)) > 0.1,
          "sampled rigid rotation or independent D motion failed")
    chronological_error(np.zeros_like(closure), closure)
    chronological_error(np.zeros_like(hinge_pair), hinge_pair)
    i = min(range(len(samples)), key=lambda j: abs(samples[j]["time"] - 0.5))
    return dict(samples=len(samples), time=samples[i]["time"],
                native=native[i], attributed=attributed[i], oracle=oracle[i],
                sample=records[i], errors=errors, cluster=bodies, refusal=refusal,
                local_offsets=geometry[0], relative_position_error=position_error,
                relative_angle_error=angle_error, d_motion_range=np.ptp(d_motion, axis=0),
                max_node_residual=np.max(np.abs(closure)))


def shared_flange(instance, samples):
    kinds, nodes = graph(instance)
    node = nodes.get("first.flange_a", set())
    if not {"first.flange_a", "second.flange_a"} <= node:
        raise Refusal("Outside the CompositeBody shared flange oracle: first and second must share flange_a")
    refusal = expect_refusal(node, kinds, TR + "Mass")
    receivers = {p for p in node if kinds[owner(p)] == TR + "Mass"}
    sources = node - receivers
    if sources != {"spring.flange_b", "damper.flange_b"}:
        raise Refusal(f"Outside the CompositeBody shared flange oracle: unexpected sources {sorted(sources)}")
    native, boundary, components = [], [], []
    for s in samples:
        native.append(sum(s[p + ".f"] for p in receivers))
        components.append({p: -s[p + ".f"] for p in sorted(sources)})
        boundary.append(sum(components[-1].values()))
        for name in ("first", "second"):
            if s[name + ".flange_b.f"] != 0:
                raise Refusal(f"CompositeBody shared flange scope: {name}.flange_b carries a load")
    error = chronological_error(native, boundary)
    i = min(range(len(samples)), key=lambda j: abs(samples[j]["time"] - 0.5))
    return dict(samples=len(samples), time=samples[i]["time"], boundary=boundary[i], sources=components[i],
                cuts={p: samples[i][p + ".f"] for p in sorted(node | {
                    "first.flange_b", "second.flange_b", "wall.flange",
                    "spring.flange_a", "damper.flange_a",
                })},
                peak_relative_error=error, refusal=refusal)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    out = args.out.resolve()
    if not args.verify_only:
        simulate_cases(out, [(HERE / "CompositeBody.mo", f"CompositeBody.{name}", 2, 200)
                             for name in ("Pendulum", "SharedFlange")])
    report = {}
    for name, verify in (("Pendulum", pendulum), ("SharedFlange", shared_flange)):
        samples = load_mat(out / f"{name}_res.mat")
        if len(samples) < 201 or samples[-1]["time"] != 2:
            raise Refusal(f"CompositeBody {name} scope: requires a complete 2 s trace")
        report[name] = verify(read_instance(out, name), samples)
    encoded = json.dumps(report, indent=2, default=lambda a: a.tolist(), allow_nan=False)
    (out / "composite-report.json").write_text(encoded + "\n", encoding="utf-8")
    print(encoded)
