"""Qualify the native peg catch and bracket the limit of the taut arc."""
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.special import ellipk

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "tools"), str(HERE.parent / "m3-native-analysis")]
from event_balance import Body, check_event_balance
from native_toolchain import OM, PM, environment, require_effective_overrides, require_overrides_applied
from sollab_analysis import phase_transfer
from trajectory_checks import read_trajectory, require_logged_coverage

LENGTH, MASS, G, ALPHA = 2.4, 1.25, 9.81, 0.75
HEIGHT = LENGTH*(1 - np.cos(ALPHA))
CRITICAL_DEPTH = LENGTH - HEIGHT
STOP, STEP, ATOL = 2, 0.0005, 2e-7
CATCH = "Peg catch at the shared bottom"
TURN = "First turning point about the peg"
SLACK = "Peg string reached zero tension"
OBSERVABLES = ("theta", "omega", "speed", "radius", "tension", "rise", "energy",
               "bob.r[1]", "bob.r[2]", "bob.v[1]", "bob.v[2]", "bob.a[2]")


def close(actual, predicted, atol=ATOL):
    assert_allclose(actual, predicted, atol=atol, rtol=0)


def build(out, env):
    sources = (PM, REPO / "Sollab/package.mo", HERE / "PegCatch.mo")
    models = ("Before", "After")
    commands = ['setCommandLineOptions("-d=visxml");', 'loadModel(Modelica,{"4.1.0"});']
    commands += [f'loadFile("{source.as_posix()}");' for source in sources]
    commands += [
        f'buildModel(PegCatch.{phase}, stopTime={STOP}, numberOfIntervals={round(STOP/STEP)},'
        f' tolerance=1e-11, fileNamePrefix="{phase}");' for phase in models
    ]
    (out / "build.mos").write_text("\ngetErrorString();\n".join(commands) + "\ngetErrorString();\n")
    result = subprocess.run([OM / "bin/omc.exe", "build.mos"], cwd=out, env=env,
                            capture_output=True, text=True, timeout=180)
    log = result.stdout + result.stderr
    (out / "build.log").write_text(log, encoding="utf8")
    assert result.returncode == 0 and all((out / f"{phase}.exe").is_file() for phase in models), log
    for phase in models:
        scene = ET.parse(out / f"{phase}_visual.xml")
        objects = {node.text for node in scene.iter("ident")}
        assert {"stringView.cyl", "pegView.disc", "bobView.disc", "pivotView.disc"} <= objects
        assert ("upperView.cyl" in objects) == (phase == "After")


def run(out, env, phase, label, event, **params):
    mat = out / f"{label}.mat"
    overrides = ",".join(f"{key}={value:.17g}" for key, value in params.items())
    result = subprocess.run([out / f"{phase}.exe", f"-r={mat}", f"-override={overrides}"],
                            cwd=out, env=env, capture_output=True, text=True, timeout=60)
    log = result.stdout + result.stderr
    mat.with_suffix(".log").write_text(log, encoding="utf8")
    require_overrides_applied(log)
    assert result.returncode == 0 and "simulation finished successfully" in log, log
    require_effective_overrides(mat, params)
    time, read = read_trajectory(mat)
    require_logged_coverage(time, STOP, STEP, label, log, event=event)
    latches = ("caught",) if phase == "Before" else ("turned", "slack")
    active = {CATCH: "caught", TURN: "turned", SLACK: "slack"}[event]
    for key in latches:
        latch = read(key)
        assert (latch[time < time[-1] - 1e-9] == 0).all() and latch[-1] == (key == active), key
    data = {key: read(key) for key in OBSERVABLES}
    assert all(np.isfinite(values).all() for values in data.values()), label
    return {"time": time, **data}


def position_and_velocity(data, index):
    return (np.array([data[f"bob.r[{axis}]"][index] for axis in (1, 2)]),
            np.array([data[f"bob.v[{axis}]"][index] for axis in (1, 2)]))


def incoming(out, env):
    before = run(out, env, "Before", "long-arc", CATCH, theta0=-ALPHA)
    angle = before["theta"]
    close(angle[0], -ALPHA)
    close(angle[-1], 0)
    close(before["time"][-1], np.sqrt(LENGTH/G)*ellipk(np.sin(ALPHA/2)**2))
    close(before["radius"], LENGTH)
    close(before["rise"], LENGTH*(1 - np.cos(angle)))
    close(before["energy"], MASS*G*HEIGHT)
    close(before["tension"], MASS*(G*np.cos(angle) + before["speed"]**2/LENGTH))
    assert np.min(before["tension"]) > 0
    return before


def audit_catch(before, after, depth, impulse):
    point, incoming_velocity = position_and_velocity(before, -1)
    successor, outgoing_velocity = position_and_velocity(after, 0)
    close(successor, point)
    return check_event_balance(
        [Body(MASS, point, incoming_velocity)], [Body(MASS, successor, outgoing_velocity)],
        tolerances=dict(mass=ATOL, linear=ATOL, angular=ATOL, kinetic=ATOL),
        mass_transfer=0, impulses=[(point, impulse)], reference=[0, -depth],
        couple_impulse=0, energy_transfers={},
    )


def short_arc(out, env, before, label, depth, *, slack=False):
    radius = LENGTH - depth
    point, velocity = position_and_velocity(before, -1)
    angle = np.arctan2(point[0], -(point[1] + depth))
    tangent = np.array([np.cos(angle), np.sin(angle)])
    after = phase_transfer(
        lambda **starts: run(out, env, "After", label, SLACK if slack else TURN, pegDepth=depth, **starts),
        {"theta0": ("theta", angle), "omega0": ("omega", (velocity @ tangent)/radius)}, atol=ATOL,
    )

    audit_catch(before, after, depth, [0, 0])
    speed = np.sqrt(2*G*HEIGHT)
    close([before["speed"][-1], after["speed"][0]], speed)
    for data, i, r in ((before, -1, LENGTH), (after, 0, radius)):
        close(data["tension"][i], MASS*(G + speed**2/r))
        close(data["bob.a[2]"][i], speed**2/r)
    assert after["tension"][0] > before["tension"][-1]

    theta = after["theta"]
    close(after["radius"], radius)
    close(after["rise"], radius*(1-np.cos(theta)))
    close(after["energy"], MASS*G*HEIGHT)
    close(after["tension"], MASS*G*(3*np.cos(theta) - 2 + 2*HEIGHT/radius))
    if slack:
        phi = np.arccos((2/3)*(1-HEIGHT/radius))
        close(theta[-1], phi)
        close(after["tension"][-1], 0)
        assert phi > np.pi/2 and after["speed"][-1] > 0.05
    else:
        phi = np.arccos(1-HEIGHT/radius)
        minimum = MASS*G*np.cos(phi)
        close(theta[-1], phi)
        close(after["omega"][-1], 0)
        close(after["rise"][-1], HEIGHT)
        close(np.min(after["tension"]), minimum)
        assert minimum > 0
    assert np.all(after["tension"][after["time"] < after["time"][-1] - 1e-8] > 0)
    print(f"  {label}: d={depth:.9f} m, phi={phi:.6f} rad, "
          f"T_end={after['tension'][-1]:.6f} N, v_end={after['speed'][-1]:.6f} m/s")
    return after


def main():
    out = Path(tempfile.mkdtemp(prefix="peg-catch-"))
    print("Native results:", out, flush=True)
    env = environment()
    env.update(TMP=str(out), TEMP=str(out))
    build(out, env)
    before = incoming(out, env)
    nominal = short_arc(out, env, before, "nominal", 0.9)
    for offset in (-0.01, 0.01):
        short_arc(out, env, before, "slack-flank" if offset > 0 else "taut-flank",
                  CRITICAL_DEPTH + offset, slack=offset > 0)
    print(f"  catch: |v|={before['speed'][-1]:.6f} m/s, "
          f"T^-={before['tension'][-1]:.6f} N, T^+={nominal['tension'][0]:.6f} N")
    try:
        audit_catch(before, nominal, 0.9, [0, 0.1])
    except ValueError as exc:
        assert "linear residual" in str(exc), str(exc)
    else:
        raise AssertionError("A nonzero radial impulse was accepted at the catch")
    print("Passed four native trajectories, both scene exports, and the radial-impulse control.")


if __name__ == "__main__":
    main()
