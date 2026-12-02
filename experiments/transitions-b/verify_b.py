
"""Native phase histories and independent checks for the topology-change recipes."""
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from verify_b0 import load_mat_vars, simulate
from sollab_analysis import open_model, operating_point, phase_transfer

HERE = Path(__file__).resolve().parent
X = ("r[1]", "r[2]", "v[1]", "v[2]", "phi", "w")
START = ("x0", "y0", "vx0", "vy0", "phi0", "w0")
G = 9.81


def close(actual, expected, tol=2e-7):
    np.testing.assert_allclose(actual, expected, atol=tol, rtol=0)


def row(data, names, index=-1):
    return np.array([data[name][index] for name in names])


def body(name):
    return [f"{name}.{key}" for key in X]


def observation(data, names):
    return np.array([data[name] for name in names]).T


def run(root, case, names, stop, event=None, *, step=.001, tag="", **params):
    sources = [HERE / (case.split(".")[0] + ".mo")]
    label = case.split(".")[-1] + tag
    with open_model(case, sources, root) as model:
        mat, log = simulate(model, case, root / (label + ".mat"), stop_time=stop,
                            step_size=step, tolerance=1e-10, params=params, expect_message=event)
    assert "not possible to override" not in log.lower(), log
    assert "cannot override" not in log.lower(), log
    data = load_mat_vars(mat, names)
    time = data["time"]
    assert 0 == time[0] < time[-1] and np.all(np.diff(time) >= 0)
    assert all(np.isfinite(v).all() for v in data.values())
    if event:
        assert time[-1] < stop, log
    else:
        close(time[-1], stop, 1e-10)
    return data


def restart(root, case, names, stop, bindings, event=None, **options):
    """Transport declared starts and verify their observable initial values."""
    return phase_transfer(lambda **params: run(root, case, names, stop, event, **options, **params),
                          bindings, atol=2e-7)


def wall(root):
    mA, mB, k, length, compression = 2, 3, 50, 1, .4
    before = run(root, "LiftOff.WallTwoPhase_P1", ["N_wall", "xA", "vA", "b.s", "b.v"], 1, "wall lift-off")
    impact_time = np.pi / (2*np.sqrt(k/mB))
    close(before["time"][-1], impact_time)
    close(before["N_wall"], k*compression*np.cos(np.sqrt(k/mB)*before["time"]))
    assert min(before["N_wall"]) >= -2e-7
    names = ["a.s", "a.v", "b.s", "b.v"]
    state = row(before, ["xA", "vA", "b.s", "b.v"])
    speed = compression*np.sqrt(k/mB)
    close(state, [0, 0, length, speed])
    close(mB*state[3]**2/2, k*compression**2/2)
    bindings = dict(zip(["xA0", "vA0", "xB0", "vB0"], zip(names, state), strict=True))
    after = restart(root, "LiftOff.WallTwoPhase_P2", names, .2, bindings)
    time = after["time"]
    omega = np.sqrt(k*(1/mA + 1/mB))
    rel = length + speed/omega*np.sin(omega*time)
    cm = mB/(mA+mB)*(length + speed*time)
    close(after["b.s"]-after["a.s"], rel)
    close((mA*after["a.s"] + mB*after["b.s"])/(mA+mB), cm)

    errors = []
    for stiffness in [1e5, 1e6]:
        gap = run(root, "LiftOff.WallElastoGap", [*names, "gap.contact"], impact_time+.2,
                  step=.00025, tag=str(stiffness), wallStiffness=stiffness)
        i = np.flatnonzero(gap["gap.contact"] == 0)[0]
        assert i > 0 and not gap["gap.contact"][i:].any()
        energy = (mA*gap["a.v"]**2 + mB*gap["b.v"]**2
                  + k*(gap["b.s"]-gap["a.s"]-length)**2
                  + stiffness*np.minimum(gap["a.s"], 0)**2)/2
        close(energy, (k*compression**2+(k*compression)**2/stiffness)/2, 8e-6)
        errors.append(abs(gap["a.s"][-1]-after["a.s"][-1]))
        close(gap["time"][i], impact_time, .007)
    assert errors[1] < errors[0] < .002
    print(f"wall release {impact_time:.8f} s, compliant final-position errors {errors}")


def ledge(root):
    names = body("slider")
    slide = run(root, "LiftOff.LedgeSlide", names, 1.5, "ledge exit")
    x0, height, speed0, mu = 1.5, 2, 3, .15
    speed = np.sqrt(speed0**2-2*mu*G*x0)
    close(slide["time"][-1], (speed0-speed)/(mu*G))
    state = row(slide, names)
    close(state, [x0, height, speed, 0, 0, 0])
    flight = restart(root, "LiftOff.LedgeFlight", names, 1,
                     dict(zip(START, zip(names, state), strict=True)), "ground impact")
    t = flight["time"]
    close(flight[names[0]], x0+speed*t)
    close(flight[names[1]], height-G*t*t/2)
    close(t[-1], np.sqrt(2*height/G))
    print(f"ledge: launch {speed:.8f} m/s, landing x={flight[names[0]][-1]:.8f} m")


def merge(root, ballistic):
    if ballistic:
        pre, post, event = "BallisticPhase1", "BallisticPhase2", "bullet capture"
        weights, distance, inertia, speed, runway = [.05, 1.95], [1.5, 1.5], .02, 100, 2
    else:
        pre, post, event = "RodCapturePhase1", "RodCapturePhase2Composite", "sticking capture"
        weights, distance, inertia, speed, runway = [1, 3], [.9, .6], .36, 6, 1.2
    m, d = np.array(weights), np.array(distance)
    names = ["hinge.phi", "hinge.w", "rail.s", "rail.v"]
    source = run(root, f"StickingMerge.{pre}", names, .6, event)
    phi, w, gap, incoming = row(source, names)
    close([source["time"][-1], phi, w, gap, incoming], [runway/speed, 0, 0, 0, speed])

    cm = m@d/m.sum()
    jcm = inertia + m @ (d-cm)**2
    pivot = jcm + m.sum()*cm**2
    angular_momentum = m[0]*d[0]*incoming + (inertia+m[1]*d[1]**2)*w
    spin = angular_momentum / pivot
    keys = ["composite.m", "composite.I", "armCM.r[2]", "hinge.phi", "hinge.w",
            "composite.r[1]", "composite.r[2]", "composite.v[1]", "composite.v[2]"]
    # The signed offset is observable via the CM position; r_CM itself is positive.
    bindings = dict(zip(["M_comp", "I_CM_comp", "r_CM", "phi0", "w0"],
                        zip([*keys[:2], "r_CM", *keys[3:5]], [m.sum(), jcm, cm, phi, spin]),
                        strict=True))
    merged = restart(root, f"StickingMerge.{post}", [*keys, "r_CM"], .7, bindings,
                     "peak height" if ballistic else None)
    a = merged["hinge.phi"]
    w_out = merged["hinge.w"]
    j_native = merged["composite.I"][0]+merged["composite.m"][0]*merged["r_CM"][0]**2
    close(j_native*w_out[0], angular_momentum)
    initial_energy = m[0]*incoming**2/2 + (inertia+m[1]*d[1]**2)*w**2/2
    final_energy = j_native*w_out[0]**2/2
    loss = initial_energy-final_energy
    residual = m[0]*(incoming-spin*d[0])**2/2 + (inertia+m[1]*d[1]**2)*(w-spin)**2/2
    close(loss, residual)
    assert loss > 0
    close(merged["composite.r[1]"], cm*np.sin(a))
    close(merged["composite.r[2]"], -cm*np.cos(a))
    close(merged["composite.v[1]"], cm*np.cos(a)*w_out)
    close(merged["composite.v[2]"], cm*np.sin(a)*w_out)
    close(.5*j_native*w_out**2 + m.sum()*G*cm*(1-np.cos(a)), final_energy)
    if ballistic:
        close(cm*(1-np.cos(a[-1])), final_energy/(m.sum()*G))
        close(w_out[-1], 0)
    else:
        bolted = run(root, "StickingMerge.RodCapturePhase2Bolted", keys[3:5], .7, phi0=phi, w0=spin)
        close(bolted["time"], merged["time"])
        close(bolted["hinge.phi"], a)
        close(bolted["hinge.w"], w_out)
    print(f"{pre}: M={m.sum():g} I_CM={jcm:g} r_CM={cm:g}, spin={spin:.8f}, KE loss={loss:.8f} J")


def explosion(root):
    names = body("parent")
    parent = run(root, "ExplosionSplit.ParentFlight", ["parent.m", *names], 2, "explosion split")
    x, y, vx, vy, phi, w = row(parent, names)
    close([parent["time"][-1], x, y, vx, vy, phi, w], [1, 12, 16-G/2, 12, 16-G, 0, 0])
    m = np.arange(1., 4.)
    offsets = np.array([[3, 1], [-1, 2], [-1/3, -5/3]])
    energy = 24
    offsets *= np.sqrt(2*energy / (m @ np.sum(offsets**2, axis=1)))
    velocities = [vx, vy] + offsets
    keys = [body(f"fragments[{i}]") for i in range(1, 4)]
    masses = [f"fragments[{i}].m" for i in range(1, 4)]
    bindings = {"xe": (keys[0][0], x), "ye": (keys[0][1], y)}
    for i, (key, vel) in enumerate(zip(keys, velocities, strict=True), 1):
        bindings[f"vx[{i}]"] = key[2], vel[0]
        bindings[f"vy[{i}]"] = key[3], vel[1]
    events = restart(root, "ExplosionSplit.FragmentFlight", [*sum(keys, []), *masses], .6, bindings)
    mass = row(events, masses, 0)
    pos = np.array([observation(events, key[:2]) for key in keys])
    speeds = np.array([observation(events, key[2:4]) for key in keys])
    t = events["time"]
    M = parent["parent.m"][-1]
    close(mass.sum(), M)
    close(pos[:, 0], np.broadcast_to([x, y], pos[:, 0].shape))
    close(mass @ speeds[:, 0], M*np.array([vx, vy]))
    close(.5*mass @ np.sum(speeds[:, 0]**2, axis=1) - .5*M*(vx*vx+vy*vy), energy)
    close(speeds, velocities[:, None, :] + t[None, :, None]*[0, -G])
    close(np.average(pos, weights=mass, axis=0),
          [x, y] + t[:, None]*[vx, vy] + t[:, None]**2*[0,-G/2])
    print(f"explosion: {len(mass)} fragments, momentum conserved, KE gain {energy:g} J")


def retension(root):
    names = body("bob")
    before = run(root, "RopeCaptureB0.VerticalPendulumSlackStop", [*names, "rope.T"], 2,
                 "rope slackened / compressive tension")
    state = row(before, names)
    x, y = np.sqrt(8)/3, 1/3
    vx, vy = np.sqrt(G/3)*np.array([-y,x])
    close(state, [x, y, vx, vy, 0, 0])
    close(before["rope.T"][-1], 0, 2e-8)
    flight = restart(root, "Transitions.CircleFlight", [*names, "distance", "radialSpeed", "armed"],
                     1, dict(zip(START[:4], zip(names[:4], state[:4]), strict=True)),
                     "outward full extension")
    t = flight["time"]
    close(t[-1], 4*vy/G)
    close(flight["distance"]**2-1, -G*vy*t**3+.25*G**2*t**4)
    assert flight["armed"][-1] == 1
    point, incoming = row(flight, names)[:2], row(flight, names)[2:4]
    outward = point@incoming
    impulse = outward  # m = 1 kg, fixed pivot, tensile and directed inward
    assert impulse > 0
    close(impulse, .5*G**2*t[-1]**3-G*vy*1.5*t[-1]**2)
    tangent = incoming-impulse*point
    caught = restart(root, "Transitions.CircleCaught", [*names, "rope.T", "rope.L_rate", "rope.L_total"],
                     1, {"x0": (names[0], point[0]), "y0": (names[1], point[1]),
                         "vx0": (names[2], tangent[0])})
    close(row(caught, names, 0), [*point, *tangent, 0, 0])
    close(.5*(incoming@incoming-tangent@tangent), .5*impulse**2)
    close(caught["rope.L_rate"], 0)
    close(caught["rope.L_total"], 1)
    speed2 = caught[names[2]]**2+caught[names[3]]**2
    close(caught["rope.T"], speed2-G*caught[names[1]])
    close(speed2/2+G*caught[names[1]], tangent@tangent/2+G*point[1])
    # Even at its turning point the caught bob is below the pivot.
    max_height = (tangent@tangent+2*G*point[1])/(2*G)
    assert max_height < 0
    assert min(caught["rope.T"]) >= -G*max_height - 2e-7
    print(f"string: flight {t[-1]:.8f} s, re-tension impulse {impulse:.8f} N.s, KE loss {impulse**2/2:.8f} J")


def pendulums(root):
    case = "Transitions.PendulumStrike"
    names = ["a.phi", "b.phi", "a.w", "b.w", "rate", "distance", "tensionA", "tensionB"]
    source = run(root, case, names, .3, "pendulum strike")
    qA, qB, wA, wB, rate, distance, *_ = row(source, names)
    L, mA, mB, e = 1.2, 1, 2, .6
    omega = np.sqrt(4 + 2*G/L*(1-np.cos(.2)))
    close([qA, qB, wA, wB, distance, rate], [0, 0, omega, 0, .25, -L*omega])
    with open_model(case, [HERE / "Transitions.mo"], root) as model:
        op = operating_point(model, dict(qA=qA, qB=qB, wA=wA, wB=wB, detect=False), ["rate", "push"])
    i, r = op.inputs.index("push"), op.outputs.index("rate")
    column = op.B[:, i]
    W = op.C[r] @ column
    close([W, op.D[r, i], op.row["rate"], op.row["push"]], [1/mA+1/mB, 0, rate, 0])
    J = -(1+e)*rate/W
    assert J > 0
    updated = dict(zip(op.states, op.x0 + column*J, strict=True))
    close([updated[name] for name in names[:4]], [qA, qB, wA-J/(mA*L), wB+J/(mB*L)])
    bindings = dict(zip(["qA", "qB", "wA", "wB"],
                        [(name, updated[name]) for name in names[:4]], strict=True))
    after = restart(root, case, names, .25, bindings, tag="post", detect=True)
    close(row(after, ["rate", "distance"], 0), [-e*rate, .25])
    assert np.all(after["distance"][1:] > .25)
    for joint, tension, mass in [("a", "tensionA", mA), ("b", "tensionB", mB)]:
        angle, speed = after[joint+".phi"], after[joint+".w"]
        total = .5*mass*(L*speed)**2 + mass*G*L*(1-np.cos(angle))
        close(total, total[0])
        close(after[tension], mass*(L*speed**2+G*np.cos(angle)))
        assert min(after[tension]) > 0
    loss = .5*L**2*(mA*(wA**2-after["a.w"][0]**2)+mB*(wB**2-after["b.w"][0]**2))
    close(loss, .5*(1-e*e)*rate*rate/W)
    print(f"pendulums: W={W:g} 1/kg, J={J:.8f} N.s, KE loss={loss:.8f} J")


def chain(root):
    names = ["moving."+field for field in ["m", "s", "v", "p", "E_int", "energyResidual", "momentumResidual"]]
    data = run(root, "Transitions.ChainPickup", names, 5, "pickup inventory exhausted")
    m, s, v, p, mixing, energy_res, impulse_res = observation(data, names).T
    t = data["time"]
    m0, lam, p0 = 1.2, .8, 3
    expected_s = 2*p0*t/(m0+np.sqrt(m0*m0+2*lam*p0*t))
    close(s, expected_s)
    close(m, m0+lam*s)
    close(p, p0)
    close(v, p0/m)
    close(mixing, .5*p0*p0*(1/m-1/m0))
    close([energy_res, impulse_res], 0)
    close([s[-1], t[-1]], [4, (m0*4+lam*4**2/2)/p0])
    print(f"chain: pickup ends at {t[-1]:.8f} s, mixing heat {-mixing[-1]:.8f} J")


if __name__ == "__main__":
    cases = dict(wall=wall, ledge=ledge, rod=lambda root: merge(root, False),
                 ballistic=lambda root: merge(root, True), explosion=explosion,
                 retension=retension, pendulums=pendulums, chain=chain)
    with TemporaryDirectory(prefix="tb-") as path:
        for name in sys.argv[1:] or cases:
            cases[name](Path(path))
