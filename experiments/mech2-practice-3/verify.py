"""Native qualification of seven component-composed investigations."""
import argparse
from contextlib import contextmanager
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))

from event_balance import Body, check_event_balance
from native_toolchain import environment, require_effective_overrides, require_overrides_applied
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "m3-native-analysis"))
from trajectory_checks import require_logged_coverage
from sollab_analysis import energy_ledger, export_energy_instance, open_model, phase_transfer

AUDITS = json.loads((HERE / "expected_audits.json").read_text(encoding="utf8"))
G = 9.81
STEP = 0.0005
ATOL = 3e-7
BODY_FIELDS = ("r[1]", "r[2]", "v[1]", "v[2]", "phi", "w")
BODY_START = ("x0", "y0", "vx0", "vy0", "phi0", "w0")
JUMP_TOL = dict(mass=ATOL, linear=ATOL, angular=ATOL, kinetic=ATOL)


def close(actual, expected, atol=ATOL, *, message=""):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=atol, err_msg=message)


def rejected(action, exception, diagnostic):
    try:
        action()
    except exception as exc:
        assert diagnostic in str(exc), str(exc)
    else:
        raise AssertionError(f"Expected rejection containing {diagnostic!r}")


def read_columns(path, keys):
    mat = loadmat(path, chars_as_strings=False)
    assert "".join(mat["Aclass"][-1]).strip() == "binTrans"
    names = ["".join(chars).strip() for chars in mat["name"].T]
    indices = dict(zip(names, mat["dataInfo"][:2].T, strict=True))
    time = mat["data_2"][0].astype(float)
    data = {"time": time}
    for key in keys:
        table, signed_row = indices[key]
        assert table in (1, 2) and signed_row
        values = mat[f"data_{table}"][abs(signed_row) - 1] * np.sign(signed_row)
        data[key] = np.broadcast_to(values[0], time.shape) if table == 1 else values
    assert all(values.shape == time.shape and np.isfinite(values).all() for values in data.values())
    return data


@contextmanager
def phase(root, case):
    package, _ = case.split(".")
    print(f"  build {case}", flush=True)
    with open_model(case, [HERE / f"{package}.mo"], root) as model:
        build = Path(model.getWorkDirectory())
        instance = export_energy_instance(model, case, build / "instance.json")
        count = 0

        def run(keys, stop, event, *, ledger=True, **params):
            nonlocal count
            count += 1
            path = build / f"run-{count}.mat"
            args = [str(build / f"{case}.exe"), f"-r={path.as_posix()}",
                    f"-stopTime={stop}", f"-stepSize={STEP}", "-tolerance=1e-11"]
            if params:
                overrides = [f"{key}={str(value).lower()}" for key, value in params.items()]
                args.append("-override=" + ",".join(overrides))
            process = subprocess.run(args, cwd=build, env=environment(), capture_output=True,
                                     text=True, timeout=120)
            log = process.stdout + process.stderr
            path.with_suffix(".log").write_text(log, encoding="utf8")
            require_overrides_applied(log)
            if process.returncode != 0:
                raise RuntimeError(log)
            assert "simulation finished successfully" in log and path.is_file(), log
            require_effective_overrides(path, params)
            assert event in log, f"Missing termination {event!r}:\n{log}"
            data = read_columns(path, keys)
            time = data["time"]
            require_logged_coverage(time, stop, STEP, case, log, event=event)
            if ledger:
                options = dict(energy_tol=2e-5, rope_power_tol=1e-9)
                items = AUDITS[case]

                def audit(statements):
                    return energy_ledger(path, instance, audited_equations=statements, **options)

                if ledger == "unsupported":
                    rejected(lambda: audit(items), ValueError,
                             "Unsupported component push (PlanarMechanics.Sources.WorldForce)")
                else:
                    result = audit(items)
                    data["heat"] = result.heat
                    print(f"    {case} #{count} ledger {np.max(np.abs(result.residual)):.3g} J")
                if count == 1:
                    rejected(lambda: audit(items[:-1]), ValueError, "Equation audit mismatch")
            return data

        yield run


def columns(data, names):
    return np.column_stack([data[key] for key in names])


def body(name):
    return tuple(f"{name}.{field}" for field in BODY_FIELDS)


def restart(run, keys, stop, event, parameters, fields, values, **options):
    bindings = dict(zip(parameters, zip(fields, values, strict=True), strict=True))
    return phase_transfer(lambda **initial: run(keys, stop, event, **options, **initial),
                          bindings, atol=ATOL)


def oracle(rhs, initial, limit, boundary, time):
    boundary.terminal = True
    solution = solve_ivp(rhs, (0, limit), initial, events=boundary, dense_output=True,
                         rtol=2e-12, atol=2e-13)
    assert solution.success and len(solution.t_events[0]) == 1
    close(time[-1], solution.t[-1])
    return solution.sol(time)


def ridge(root):
    a, b, m, u = .42, .57, 2.8, 3.6
    inertia = m*(a*a+b*b)/3
    keys = body("payload")
    with phase(root, "Captures.RidgeApproach") as run:
        before = run((*keys, "cornerX"), .4, "ridge impact")
        t = before["time"]
        close(before["cornerX"], -.48+u*t)
        close(t[-1], .48/u)
        close(columns(before, keys)[-1], [-a, b, u, 0, 0, 0])
        rejected(lambda: run(keys, .4, "ridge impact", ledger=False, u0=-u),
                 RuntimeError, "Ridge requires an approaching corner")

    # At the corner capture, the support impulse leaves angular momentum about
    # the corner invariant. The broad support has separated.
    x, y, vx, vy, q0, w0 = columns(before, keys)[-1]
    moment = inertia + m*(x*x+y*y)
    angular_momentum = inertia*w0 + m*(x*vy-y*vx)
    spin = angular_momentum/moment
    names = (*keys, "hinge.phi", "hinge.w", "payload.f[1]", "payload.f[2]")
    with phase(root, "Captures.RidgePivot") as run:
        after = restart(run, names, .3, "ridge pivot checkpoint",
                        ("q0", "w0"), ("hinge.phi", "hinge.w"), (q0, spin))
        close(columns(after, keys)[0], [x, y, -y*spin, x*spin, q0, spin])
        close(after["hinge.w"][0], -3*b*u/(4*(a*a+b*b)))
        rejected(lambda: run(names, .3, "ridge pivot checkpoint", ledger=False, w0=-spin),
                 RuntimeError, "Ridge pivot requires outgoing clockwise spin")
        rejected(lambda: run(names, .3, "ridge pivot checkpoint", ledger=False, w0=-3.92),
                 RuntimeError, "Ridge pivot would pull on support at entry")

    expected_spin = -3*b*u/(4*(a*a+b*b))
    impulse = m*np.array([-b*expected_spin-u, -a*expected_spin])
    loss = .5*m*u*u-.5*moment*expected_spin**2
    assert impulse[0] < 0 < impulse[1] and loss > 0
    pre = Body(m, [x, y], [vx, vy], inertia, w0)
    actual = columns(after, keys)[0]
    post = Body(m, actual[:2], actual[2:4], inertia, actual[-1])
    declaration = dict(tolerances=JUMP_TOL, mass_transfer=0, reference=[x, y],
                       couple_impulse=0, energy_transfers={"capture loss": -loss})
    check_event_balance([pre], [post], impulses=[([0, 0], impulse)], **declaration)
    rejected(lambda: check_event_balance([pre], [post], impulses=[([0, 0], -impulse)], **declaration),
             ValueError, "linear residual")
    print("  mis-signed support impulse refused")
    t = after["time"]
    q, w = oracle(lambda _, s: (s[1], m*G*(a*np.cos(s[0])+b*np.sin(s[0]))/moment),
                  (q0, spin), .3, lambda _, s: s[0]+.18, t)
    close(after["hinge.phi"], q)
    close(after["hinge.w"], w)
    assert np.all(-2*a*np.sin(q[1:]) > 0)
    rx, ry = -a*np.cos(q)-b*np.sin(q), -a*np.sin(q)+b*np.cos(q)
    alpha = -m*G*rx/moment
    close(after["payload.f[1]"], m*(-alpha*ry-w*w*rx))
    close(after["payload.f[2]"], m*(G+alpha*rx-w*w*ry))
    assert min(after["payload.f[2]"]) > 0
    print(f"  impact {before['time'][-1]:.6f} s, spin {spin:.6f} rad/s, loss {loss:.6f} J")


def opposed(root):
    masses = np.array([3.2, .65, 1.1])
    bar_I = masses[0]*1.7**2/12
    inertias = np.array([bar_I, .02, .02])
    names = tuple(key for name in ("bar", "left", "right") for key in body(name))
    with phase(root, "Captures.OpposedApproach") as run:
        before = run(names, .4, "opposed capture")
        t = before["time"]
        close(t[-1], .21)
        states = columns(before, names).reshape(-1, 3, 6)
        close(states[:, 0], np.zeros((len(t), 6)))
        close(states[:, 1, 1], 2.3*(t-.21))
        close(states[:, 2, 1], -1.6*(t-.21))
        rejected(lambda: run(names, .4, "opposed capture", ledger=False, delayB=.27),
                 RuntimeError, "Opposed arrivals are asynchronous")

    points = states[-1, :, :2]
    velocities = states[-1, :, 2:4]
    mass = masses.sum()
    cm = masses @ points / mass
    speed = masses @ velocities / mass
    offsets = points - cm
    # Rigid composite CM inertia includes each body's intrinsic inertia plus parallel-axis term.
    inertia = float(inertias.sum() + masses @ np.sum(offsets**2, axis=1))
    omitted_intrinsic_I = float(bar_I + masses @ np.sum(offsets**2, axis=1))
    angular = masses @ (offsets[:, 0]*velocities[:, 1]-offsets[:, 1]*velocities[:, 0])
    incoming = [Body(m, r, v, I, w) for m, r, v, I, w in
                zip(masses, points, velocities, inertias, states[-1, :, 5], strict=True)]
    expected_inertia = float(inertias.sum() + masses @ points[:, 0]**2 - mass*cm[0]**2)
    loss = .5*(masses @ np.sum(velocities**2, axis=1) - mass*(speed @ speed)
               - angular**2/expected_inertia)

    # Independent rigid-assembly mass-property check: 1 N.m couple on the three bodies on FixedTranslation mounts.
    with phase(root, "Captures.OpposedRigidProbe") as run:
        probe = run(("bar.z",), .05, "rigid probe checkpoint", ledger=False)
        alpha = float(probe["bar.z"][0])
        close(alpha, 1.0/expected_inertia, 1e-10)
        close(1.0/alpha, expected_inertia, 1e-10)
        print(f"  rigid-assembly couple probe: alpha={alpha:.12f} rad/s^2, I_eff={1.0/alpha:.12f} kg*m^2")

    after_keys = (*body("merged"), "left[1]", "left[2]", "right[1]", "right[2]", "merged.I", "merged.m")
    with phase(root, "Captures.OpposedComposite") as run:
        after = restart(run, after_keys, .8, "composite rotation checkpoint",
                        BODY_START, body("merged"), (*cm, *speed, 0, angular/inertia),
                        m=mass, I=inertia, armA=offsets[1, 0], armB=offsets[2, 0])
        wrong = restart(run, after_keys, .8, "composite rotation checkpoint",
                        BODY_START, body("merged"), (*cm, *speed, 0, angular/inertia),
                        m=mass, I=omitted_intrinsic_I, armA=offsets[1, 0], armB=offsets[2, 0])
    def audit(result):
        first = columns(result, body("merged"))[0]
        composite = Body(result["merged.m"][0], first[:2], first[2:4], result["merged.I"][0], first[-1])
        return check_event_balance(incoming, [composite], tolerances=JUMP_TOL, mass_transfer=0,
                                   impulses=(), reference=[0, 0], couple_impulse=0,
                                   energy_transfers={"capture loss": -loss})

    audit(after)
    rejected(lambda: audit(wrong), ValueError, "angular residual")
    print("  omitted intrinsic attachment inertias refused")

    t = after["time"]
    x, y, vx, vy, phi, spin = columns(after, body("merged")).T
    close([x, y], cm[:, None]+speed[:, None]*t)
    close([mass*vx, mass*vy], np.broadcast_to((masses @ velocities)[:, None], (2, len(t))))
    # Independent identity uses the original positions and eliminates the CM shift algebraically.
    initial_x = np.array([0, -.51, .32])
    expected_I = float(inertias.sum() + masses @ initial_x**2 - mass*cm[0]**2)
    angular_lab = masses @ (initial_x*velocities[:, 1])
    close(after["merged.I"], expected_I)
    close(expected_I*spin + mass*(x*vy-y*vx), angular_lab)
    close(phi, t*(angular_lab-mass*cm[0]*speed[1])/expected_I)
    heading = np.column_stack([np.cos(phi), np.sin(phi)])
    for index, label in ((1, "left"), (2, "right")):
        marker = columns(after, (f"{label}[1]", f"{label}[2]"))
        close(marker[0], points[index])
        close(marker-np.column_stack([x,y]), (initial_x[index]-cm[0])*heading)

    rot_energy = 0.5*expected_I*spin[0]**2
    assert loss > 0 and abs(speed[1]) > .01
    print(f"  I_CM {expected_I:.12f} kg*m^2, CM speed {speed[1]:.6f} m/s, "
          f"spin {spin[0]:.12f} rad/s, K_rot {rot_energy:.12f} J, loss {loss:.12f} J")


def cascade(root):
    masses = [1.3, .8, 1.55, 2.35, 3.05]
    targets = [.1, .39, .77, 1.18]
    x, speed = -.2, 5.2
    mass = masses[0]
    momentum = mass*speed
    initial_energy = .5*mass*speed**2
    total_time = total_loss = 0
    keys = ("incoming.s", "incoming.v", "target.s", "target.v", "incoming.m", "target.m")

    def audit(pre, loss, post):
        check_event_balance(pre, [post], tolerances=JUMP_TOL, mass_transfer=0, impulses=(),
                            reference=0, couple_impulse=0, energy_transfers={"capture loss": -loss})

    pending = None
    with phase(root, "Captures.CascadeApproach") as run:
        for index, (target_mass, position) in enumerate(zip(masses[1:], targets, strict=True)):
            data = restart(run, keys, 1, "cascade contact", ("x0", "v0"), keys[:2], (x, speed),
                           m=mass, targetMass=target_mass, targetX=position)
            if pending is not None:
                audit(*pending, Body(data["incoming.m"][0], data["incoming.s"][0], data["incoming.v"][0]))
            t = data["time"]
            close(data["incoming.s"], x+speed*t)
            close(data["target.s"], position)
            close(data["incoming.v"], momentum/sum(masses[:index+1]))
            close(data["target.v"], 0)
            close(t[-1], (position-x)*sum(masses[:index+1])/momentum)
            close(data["incoming.s"][-1], data["target.s"][-1])
            incoming = data["incoming.v"][-1]
            joined_speed = mass*incoming/(mass+target_mass)
            loss = .5*mass*target_mass/(mass+target_mass)*incoming**2
            pending = ([Body(data[f"{name}.m"][-1], data[f"{name}.s"][-1], data[f"{name}.v"][-1])
                        for name in ("incoming", "target")], loss)
            assert loss > 0
            total_time += t[-1]
            total_loss += loss
            x, speed, mass = data["incoming.s"][-1], joined_speed, mass+target_mass
        rejected(lambda: run(keys, 1, "cascade contact", ledger=False, targetX=-.3),
                 RuntimeError, "Cascade requires separated, closing masses")

    keys = ("joined.s", "joined.v")
    with phase(root, "Captures.CascadeCoast") as run:
        data = restart(run, (*keys, "joined.m"), 1, "cascade coast checkpoint",
                       ("x0", "v0"), keys, (x, speed), m=mass)
        wrong = run((*keys, "joined.m"), 1, "cascade coast checkpoint", m=mass-masses[-1], x0=x, v0=speed)
        audit(*pending, Body(data["joined.m"][0], data["joined.s"][0], data["joined.v"][0]))
        rejected(lambda: audit(*pending, Body(wrong["joined.m"][0], wrong["joined.s"][0], wrong["joined.v"][0])),
                 ValueError, "mass residual")
        print("  missing aggregate mass refused")
    t = data["time"]
    close(data["joined.v"], momentum/sum(masses))
    close(data["joined.s"], targets[-1]+momentum/sum(masses)*t)
    close(total_loss, initial_energy*(1-masses[0]/sum(masses)))
    print(f"  four captures by {total_time:.6f} s, final speed {speed:.6f} m/s, loss {total_loss:.6f} J")


def slack(root):
    length, mass, q0, w0 = 1.35, 1.7, .35, 4
    q_release = np.arccos((2*G*np.cos(q0)-length*w0*w0)/(3*G))
    w_release = np.sqrt(-G*np.cos(q_release)/length)
    keys = (*body("bob"), "swing.phi", "swing.w", "tension")

    def swing_rhs(_, s):
        return s[1], -G*np.sin(s[0])/length

    with phase(root, "Tracks.TautSwing") as swing:
        before = swing(keys, 1, "tether slack")
        t = before["time"]
        q, w = oracle(swing_rhs, (q0, w0), 1, lambda _, s: s[0]-q_release, t)
        close(before["swing.phi"], q)
        close(before["swing.w"], w)
        close(before["tension"], mass*(length*w*w+G*np.cos(q)))
        close([q[-1], w[-1], before["tension"][-1]], [q_release, w_release, 0])
        assert min(before["tension"][:-1]) >= -ATOL

        start = columns(before, body("bob"))[-1]
        position, velocity = start[:2], start[2:4]
        close(position, length*np.array([np.sin(q_release), -np.cos(q_release)]))
        close(velocity, length*w_release*np.array([np.cos(q_release), np.sin(q_release)]))
        flight_keys = (*body("bob"), "radius", "radialRate", "armed")
        with phase(root, "Tracks.SlackFlight") as flight:
            free = restart(flight, flight_keys, .8, "tether full extension", BODY_START, body("bob"), start)
            wrong = dict(zip(BODY_START, start, strict=True))
            wrong["vx0"] += .1
            rejected(lambda: flight(flight_keys, .8, "tether full extension", ledger=False, **wrong),
                     RuntimeError, "Slack flight requires a tangent upward departure")

        t = free["time"]
        state = columns(free, body("bob"))
        gravity = np.array([0, -G])
        close(state[:, :2], position + t[:, None]*velocity + .5*t[:, None]**2*gravity)
        close(state[:, 2:4], velocity+t[:, None]*gravity)
        close(state[:, 4:], np.zeros((len(t), 2)))
        close(t[-1], 4*velocity[1]/G)
        apex_time = velocity[1]/G
        close(np.max(state[:, 1]), position[1]+velocity[1]**2/(2*G), 1e-6)
        assert 0 < apex_time < t[-1]
        armed = free["armed"].astype(bool)
        first_arm = np.flatnonzero(armed)[0]
        assert first_arm > 0 and armed[first_arm:].all()
        assert min(free["radius"]) < length-.01 and max(free["radius"]) <= length+ATOL

        x, v = state[-1, :2], state[-1, 2:4]
        normal = x/length
        tangent = np.array([-normal[1], normal[0]])
        radial = normal @ v
        assert radial > .1
        close(free["radialRate"][-1], radial)
        close(free["radius"][-1], length)
        outgoing = v-radial*normal
        q_entry, w_entry = np.arctan2(x[0], -x[1]), (tangent @ outgoing)/length
        after = restart(swing, keys, .2, "taut successor checkpoint",
                        ("q0", "w0"), ("swing.phi", "swing.w"), (q_entry, w_entry), capture=True)

    close(columns(after, body("bob"))[0, :4], [*x, *outgoing])
    v_after = columns(after, body("bob"))[0, 2:4]
    close(normal @ v_after, 0)
    close(tangent @ v_after, tangent @ v)
    loss = .5*mass*radial**2
    impulse = -mass*radial*normal
    assert impulse @ normal < 0
    check_event_balance([Body(mass, x, v)], [Body(mass, columns(after, body("bob"))[0, :2], v_after)],
                        tolerances=JUMP_TOL, mass_transfer=0, impulses=[(x, impulse)],
                        reference=[0, 0], couple_impulse=0, energy_transfers={"radial loss": -loss})
    t = after["time"]
    close(t[-1], .12)
    solution = solve_ivp(swing_rhs, (0, t[-1]), [q_entry, w_entry], dense_output=True, rtol=2e-12, atol=2e-13)
    assert solution.success
    q, w = solution.sol(t)
    close(after["swing.phi"], q)
    close(after["swing.w"], w)
    close(after["tension"], mass*(length*w*w+G*np.cos(q)))
    assert min(after["tension"]) > 0
    print(f"  slack {before['time'][-1]:.6f} s, flight {free['time'][-1]:.6f} s, capture loss {loss:.6f} J")


def rough(root):
    length, mass, mu, mu_flat = 1.82, 1.15, .17, .24
    names = (*body("bead"), "orbit.phi", "orbit.w", "normal", "brake.lossPower")
    with phase(root, "Tracks.RoughArc") as arc:
        before = arc(names, 1.5, "arc tangent exit")
        rejected(lambda: arc(names, 1.5, "arc tangent exit", ledger=False, q0=.2),
                 RuntimeError, "Arc requires forward loaded entry")

    def rhs(_, state):
        q, w = state
        return w, (-G*np.sin(q)-mu*(length*w*w+G*np.cos(q)))/length

    t = before["time"]
    q, w = oracle(rhs, (-1.19, .55), 1.5, lambda _, s: s[0], t)
    close(before["orbit.phi"], q)
    close(before["orbit.w"], w)
    normal = mass*(length*w*w+G*np.cos(q))
    close(before["normal"], normal)
    close(before["brake.lossPower"], mu*normal*length*w, 1e-6)
    assert min(w) > 0 and min(normal) > 0
    x, y, vx, vy = columns(before, body("bead"))[-1, :4]
    close([x, y, vy], 0)
    arc_heat = before["heat"][-1]
    no_friction_speed_squared = (length*.55)**2+2*G*length*(1-np.cos(-1.19))
    close(arc_heat, .5*mass*(no_friction_speed_squared-vx*vx), 2e-5)
    assert arc_heat > 1

    keys = (*body("bead")[:4], "rail.s", "rail.v", "friction.locked", "friction.lossPower")
    with phase(root, "Tracks.RoughFlat") as flat:
        after = restart(flat, keys, 3, "flat dwell checkpoint", ("x0", "u0"), ("rail.s", "rail.v"), (x, vx))
        rejected(lambda: flat(keys, 3, "flat dwell checkpoint", ledger=False, u0=-vx),
                 RuntimeError, "Flat requires forward entry and positive friction")
    close(columns(after, body("bead")[:4])[0], [x, y, vx, vy])

    t = after["time"]
    close(t[-1], 2.5)
    decel = mu_flat*G
    slip_time = np.minimum(t, vx/decel)
    close(after["rail.s"], x+vx*slip_time-.5*decel*slip_time**2)
    close(after["rail.v"], vx-decel*slip_time)
    close(after["friction.lossPower"], mu_flat*mass*G*after["rail.v"], 2e-6)
    lock = after["friction.locked"].astype(bool)
    idx = np.flatnonzero(lock)[0]
    assert idx > 0 and lock[idx:].all() and t[-1]-t[idx] > .2
    close(t[idx], vx/decel)
    close(after["heat"][-1], .5*mass*vx*vx, 2e-5)
    print(f"  arc exit {before['time'][-1]:.6f} s at {vx:.6f} m/s, flat stop {vx*vx/(2*decel):.6f} m")


def sprung(root):
    arm, tip, h, rest, m, k = .22, .89, .55, .49, 2.4, 58
    inertia = m*1.34**2/12 + m*arm**2
    keys = ("pivot.phi", "pivot.w", "spring.s_rel", "spring.f", "normal")

    def loads(q):
        x, y = tip*np.cos(q), tip*np.sin(q)
        dx, dy = x-tip, y+h
        length = np.hypot(dx, dy)
        fx, fy = -k*(length-rest)*np.array([dx, dy])/length
        alpha = (x*fy-y*fx-m*G*arm*np.cos(q))/inertia
        return alpha, fy, length

    def rhs(_, state):
        return state[1], loads(state[0])[0]

    with phase(root, "Supports.SprungRod") as run:
        data = run(keys, .5, "sprung rod checkpoint")
        rejected(lambda: run(keys, .5, "sprung rod checkpoint", ledger=False, q0=.5, w0=22),
                 RuntimeError, "Sprung rod requires compressive support")

    q, w = oracle(rhs, (0, 0), .5, lambda _, s: s[0]+.12, data["time"])
    alpha, fy, length = loads(q)
    close(data["pivot.phi"], q)
    close(data["pivot.w"], w)
    close(data["spring.s_rel"], length)
    close(data["spring.f"], k*(length-rest))
    close(data["normal"], m*(G+arm*(np.cos(q)*alpha-np.sin(q)*w*w))-fy, 1e-6)
    assert min(data["normal"]) > 0 and data["spring.f"][0] > 0 > data["spring.f"][-1]
    holding_tie = (m*G*arm+k*(h-rest)*tip)/(1.34/2-arm)
    supported_load = m*G+k*(h-rest)+holding_tie
    assert supported_load > data["normal"][0]
    print(f"  support {supported_load:.6f} N held, {data['normal'][0]:.6f} N just after cut")


def driven(root):
    a, b, m, slope, mu = .38, .67, 3.1, 32, 1.1
    threshold = a*m*G/(2*b)
    threshold_time = (threshold-2)/slope
    names = (*body("box"), "pressureCenter", "normal", "tangent", "reserve", "applied")
    with phase(root, "Supports.Footprint") as run:
        before = run(names, .5, "pressure reaches edge", ledger="unsupported")
        slip = run(names, .5, "footprint slips first", ledger=False, mu=.15)
    t = before["time"]
    close(t[-1], threshold_time)
    close(before["pressureCenter"], (2+slope*t)*(2*b)/(m*G))
    close(before["normal"], m*G)
    close(before["tangent"], -(2+slope*t))
    assert min(before["reserve"]) > 0
    close(slip["applied"][-1], .15*m*G)
    assert slip["time"][-1] < threshold_time and slip["pressureCenter"][-1] < a

    names = (*body("box"), "pivot.phi", "pivot.w", "normal", "tangent", "reserve", "applied")
    with phase(root, "Supports.DrivenPivot") as run:
        angle, spin = columns(before, body("box"))[-1, 4:]
        after = restart(run, names, .6, "driven pivot checkpoint",
                        ("q0", "w0", "F0"), ("pivot.phi", "pivot.w", "applied"),
                        (angle, spin, before["applied"][-1]), ledger="unsupported")
        rejected(lambda: run(names, .6, "driven pivot checkpoint", ledger=False, mu=.15),
                 RuntimeError, "Driven pivot requires compressive no-slip contact")

    # The pivot origin is the old support's right edge, so CM lab x is shifted by a.
    close(columns(after, body("box"))[0], columns(before, body("box"))[-1]-[a, 0, 0, 0, 0, 0])
    inertia = (4/3)*m*(a*a+b*b)

    def acceleration(t, q):
        x = -a*np.cos(q)-b*np.sin(q)
        top_y = -a*np.sin(q)+2*b*np.cos(q)
        return (-m*G*x-(threshold+slope*t)*top_y)/inertia

    t = after["time"]
    q, w = oracle(lambda t, s: (s[1], acceleration(t, s[0])), (0, 0), .6, lambda _, s: s[0]+.16, t)
    close(after["pivot.phi"], q)
    close(after["pivot.w"], w)
    close(after["applied"], 2+slope*(threshold_time+t))
    x, y = -a*np.cos(q)-b*np.sin(q), -a*np.sin(q)+b*np.cos(q)
    alpha = acceleration(t, q)
    close(after["normal"], m*(G+alpha*x-w*w*y), 1e-6)
    close(after["tangent"], m*(-alpha*y-w*w*x)-after["applied"], 1e-6)
    close(after["reserve"], mu*after["normal"]-np.abs(after["tangent"]))
    assert min(after["normal"]) > 0 and min(after["reserve"]) > 0 and min(q) < -.15
    assert np.min(-2*a*np.sin(q)) >= -ATOL
    top_y = -a*np.sin(q)+2*b*np.cos(q)
    work = cumulative_trapezoid(-(threshold+slope*t)*w*top_y, t, initial=0)
    energy = .5*inertia*w*w+m*G*y
    close(energy-energy[0], work, 3e-5)
    print(f"  tips at {threshold_time:.6f} s and {threshold:.6f} N, slip control at {slip['time'][-1]:.6f} s")


def main():
    cases = dict(ridge=ridge, opposed=opposed, cascade=cascade, slack=slack,
                 rough=rough, sprung=sprung, driven=driven)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*", metavar="CASE", help=", ".join(cases))
    parser.add_argument("--out", type=Path, help="Optional directory for native build and run artifacts")
    args = parser.parse_args()
    selected = args.cases or cases
    if unknown := set(selected)-cases.keys():
        parser.error(f"Unknown cases: {', '.join(sorted(unknown))}")

    def verify(root):
        for name in selected:
            print(name, flush=True)
            cases[name](root)
            print(f"PASS {name}", flush=True)
        print(f"{len(selected)}/{len(selected)} investigations passed")

    if args.out:
        verify(args.out.resolve())
    else:
        with TemporaryDirectory(prefix="practice3-") as scratch:
            verify(Path(scratch))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the verifier with assertions enabled")
    main()
