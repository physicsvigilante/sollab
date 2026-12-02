"""Sweep independently initialized native equilibrium candidates."""
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "tools"), str(HERE.parent / "m3-native-analysis")]
from native_toolchain import OM, PM, environment, require_effective_overrides, require_overrides_applied
from trajectory_checks import read_trajectory, require_logged_coverage

L, M, MASS, G = 4.8, 24, 16, 9.81
THETA, MU = np.arctan(4/3), 0.32
STOP, STEP, ATOL = 0.2, 0.005, 2e-8
FRICTION = "Ladder refused: floor friction exhausted"
POSE = "Ladder pose refused: top is below the floor."


def build(out, env):
    sources = (PM, REPO / "Sollab/package.mo", HERE / "LadderLoad.mo")
    commands = ['setCommandLineOptions("-d=visxml");', 'loadModel(Modelica,{"4.1.0"});']
    commands += [f'loadFile("{source.as_posix()}");' for source in sources]
    commands.append('loadString("model ReflectedLadder extends LadderLoad(final heightSeedSign=-1); '
                    'end ReflectedLadder;");')
    for model in ("LadderLoad", "ReflectedLadder"):
        commands.append(f"buildModel({model}, stopTime={STOP}, numberOfIntervals={round(STOP/STEP)},"
                        " tolerance=1e-10);")
    (out / "build.mos").write_text("\ngetErrorString();\n".join(commands) + "\ngetErrorString();\n")
    result = subprocess.run([OM / "bin/omc.exe", "build.mos"], cwd=out, env=env,
                            capture_output=True, text=True, timeout=180)
    log = result.stdout + result.stderr
    (out / "build.log").write_text(log, encoding="utf8")
    assert result.returncode == 0, log
    for model in ("LadderLoad", "ReflectedLadder"):
        assert (out / f"{model}.exe").is_file(), log
    scene = ET.parse(out / "LadderLoad_visual.xml")
    assert {"ladderView.cyl", "loadView.disc", "floorView.boxShape", "wallView.boxShape",
            "floorNormalArrow", "wallNormalArrow", "frictionArrow"} <= {
                node.text for node in scene.iter("ident")
            }


def execute(out, env, model, label, **params):
    mat = out / f"{label}.mat"
    args = [out / f"{model}.exe", f"-r={mat}"]
    if params:
        args.append("-override=" + ",".join(f"{key}={value:.17g}" for key, value in params.items()))
    result = subprocess.run(args, cwd=out, env=env, capture_output=True, text=True, timeout=60)
    log = result.stdout + result.stderr
    mat.with_suffix(".log").write_text(log, encoding="utf8")
    require_overrides_applied(log)
    return result.returncode, log, mat


def trial(out, env, label, mu, station, *, refuses=False):
    params = dict(mu_s=mu, station=station)
    code, log, mat = execute(out, env, "LadderLoad", label, **params)
    assert code == 0 and "simulation finished successfully" in log, log
    require_effective_overrides(mat, params)
    time, read = read_trajectory(mat)
    if refuses:
        assert "terminate() at initialization" in log and FRICTION in log, log
        assert time.size and np.all(time == 0), time
    else:
        require_logged_coverage(time, STOP, STEP, label, log)

    def close(actual, expected):
        assert_allclose(actual, expected, atol=ATOL, rtol=0, err_msg=label)

    close(read("refusal"), int(refuses))
    foot = np.array([L*np.cos(THETA), 0])
    direction = np.array([-np.cos(THETA), np.sin(THETA)])
    for frame, expected in (("floorPin.frame_b", foot), ("topPin.frame_b", foot+L*direction)):
        for axis, value in zip(("x", "y"), expected, strict=True):
            close(read(f"{frame}.{axis}"), value)
    assert np.all(read("topPin.frame_b.y") > read("floorPin.frame_b.y"))
    for body, offset in (("ladder", L/2), ("payload", station)):
        for axis, value in enumerate(foot+offset*direction, 1):
            close(read(f"{body}.r[{axis}]"), value)
            for quantity in ("v", "a"):
                close(read(f"{body}.{quantity}[{axis}]"), 0)
        close(read(f"{body}.w"), 0)
        close(read(f"{body}.z"), 0)

    floor = (M+MASS)*G
    wall = (M*L/2+MASS*station)*G/(L*np.tan(THETA))
    margin = mu*floor-wall
    for name, expected in (("floorNormal", floor), ("floorFriction", -wall), ("wallNormal", wall),
                           ("floorPin.frame_b.fy", -floor), ("floorPin.frame_b.fx", wall),
                           ("topPin.frame_b.fx", -wall), ("topPin.frame_b.fy", 0),
                           ("topPin.frame_b.t", 0), ("floorPin.frame_b.t", 0),
                           ("frictionReserve", margin)):
        close(read(name), expected)
    for name in ("floorPower", "wallPower", "payloadMountPower", "ladderPower", "payloadPower"):
        close(read(name), 0)
    assert np.min(read("wallNormal")) > 0 and np.min(read("floorNormal")) > 0
    actual = read("frictionReserve")
    if refuses:
        assert np.max(actual) < -1e-9
    else:
        assert np.min(actual) >= -1e-9
    return actual[-1]


def main():
    out = Path(tempfile.mkdtemp(prefix="ladder-load-"))
    print("Native results:", out, flush=True)
    env = environment()
    env.update(TMP=str(out), TEMP=str(out))
    build(out, env)
    critical = (MU*(M+MASS)*L*np.tan(THETA) - M*L/2)/MASS
    assert 0 < critical < L
    holds = refusals = 0
    for index, station in enumerate(np.linspace(0, L, 9)):
        refuses = station > critical
        trial(out, env, f"standard-{index}", MU, station, refuses=refuses)
        trial(out, env, f"high-grip-{index}", 0.56, station)
        holds += 2-int(refuses)
        refusals += int(refuses)
    for delta in (-0.001, 0, 0.001):
        station = critical+delta
        margin = trial(out, env, f"critical-{delta:+.3f}", MU, station, refuses=delta > 0)
        print(f"  s={station:.6f} m: floor friction reserve={margin:+.6f} N")
    holds += 2
    refusals += 1
    top_mu = (M/2+MASS)/((M+MASS)*np.tan(THETA))
    trial(out, env, "top-equality", top_mu, L)
    holds += 1
    trial(out, env, "smooth-floor", 0, 0, refuses=True)
    refusals += 1

    code, log, _ = execute(out, env, "ReflectedLadder", "reflected-pose")
    assert code != 0 and POSE in log, log
    print(f"Passed {holds} holding snapshots, {refusals} named friction refusals, "
          "the reflected-pose control, and native scene export.")


if __name__ == "__main__":
    main()
