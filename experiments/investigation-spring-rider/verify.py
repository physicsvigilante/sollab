"""Compare native stick and slip trajectories against independent force balances."""
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import cumulative_trapezoid

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "tools"), str(HERE.parent / "m3-native-analysis")]
from native_toolchain import OM, PM, environment, require_effective_overrides, require_overrides_applied
from trajectory_checks import read_trajectory, require_logged_coverage

CART, RIDER, K, G = 4, 1.5, 24, 9.81
MU_S, MU_K = 0.28, 0.18
OMEGA = np.sqrt(K/(CART+RIDER))
PERIOD = 2*np.pi/OMEGA
CRITICAL = MU_S*G*(CART+RIDER)/K
INTERVALS = 3200
ATOL = 4e-7
OBSERVABLES = ("extension", "cartVelocity", "riderVelocity", "cartAcceleration",
               "riderAcceleration", "relativePosition", "relativeVelocity",
               "springForce", "riderFriction", "riderNormal", "staticReserve",
               "frictionMode", "frictionLossPower", "energy")


def close(actual, predicted, atol=ATOL, *, message=""):
    assert_allclose(actual, predicted, atol=atol, rtol=0, err_msg=message)


def build(out, env):
    sources = (PM, REPO / "Sollab/package.mo", HERE / "SpringRider.mo")
    commands = ['setCommandLineOptions("-d=visxml");', 'loadModel(Modelica,{"4.1.0"});']
    commands += [f'loadFile("{source.as_posix()}");' for source in sources]
    commands.append(f"buildModel(SpringRider,stopTime={PERIOD:.17g},"
                    f"numberOfIntervals={INTERVALS},tolerance=1e-11);")
    (out / "build.mos").write_text("\ngetErrorString();\n".join(commands) + "\ngetErrorString();\n")
    result = subprocess.run([OM / "bin/omc.exe", "build.mos"], cwd=out, env=env,
                            capture_output=True, text=True, timeout=180)
    log = result.stdout + result.stderr
    (out / "build.log").write_text(log, encoding="utf8")
    assert result.returncode == 0 and (out / "SpringRider.exe").is_file(), log
    scene = ET.parse(out / "SpringRider_visual.xml")
    assert {"cartView.boxShape", "riderView.boxShape", "springView.coil"} <= {
        node.text for node in scene.iter("ident")
    }


def run(out, env, label, amplitude):
    mat = out / f"{label}.mat"
    proc = subprocess.run([out / "SpringRider.exe", f"-r={mat}", f"-override=amplitude={amplitude:.17g}"],
                          cwd=out, env=env, capture_output=True, text=True, timeout=60)
    log = proc.stdout + proc.stderr
    mat.with_suffix(".log").write_text(log, encoding="utf8")
    require_overrides_applied(log)
    assert proc.returncode == 0 and "simulation finished successfully" in log, log
    require_effective_overrides(mat, {"amplitude": amplitude})
    time, read = read_trajectory(mat)
    require_logged_coverage(time, PERIOD, PERIOD/INTERVALS, label, log)
    data = {key: read(key) for key in OBSERVABLES}
    assert all(np.isfinite(values).all() for values in data.values()), label
    close(data["extension"][0], amplitude)
    close([data[key][0] for key in ("cartVelocity", "riderVelocity", "relativePosition")], 0)
    close(data["riderNormal"], RIDER*G)
    close(data["springForce"], -K*data["extension"])
    close(data["riderFriction"], RIDER*data["riderAcceleration"])
    close(CART*data["cartAcceleration"], data["springForce"] - data["riderFriction"])
    close(data["staticReserve"], MU_S*RIDER*G - np.abs(RIDER*data["springForce"]/(CART+RIDER)))
    assert np.min(data["frictionLossPower"]) >= -1e-9
    heat = cumulative_trapezoid(data["frictionLossPower"], time, initial=0)
    close(data["energy"] + heat, K*amplitude**2/2, 3e-5)
    return time, data


def check_stick(time, data, amplitude):
    displacement = amplitude*np.cos(OMEGA*time)
    speed = -amplitude*OMEGA*np.sin(OMEGA*time)
    acceleration = -OMEGA**2*displacement
    close(data["riderFriction"], RIDER*acceleration, message="full-cycle sticking force")
    close(data["extension"], displacement)
    for body in ("cart", "rider"):
        close(data[f"{body}Velocity"], speed)
        close(data[f"{body}Acceleration"], acceleration)
    close(data["relativePosition"], 0)
    close(data["relativeVelocity"], 0)
    close(data["frictionLossPower"], 0)
    assert (data["frictionMode"] == 0).all()
    assert np.min(data["staticReserve"]) > 0
    close(np.min(data["staticReserve"]), RIDER*K*(CRITICAL-amplitude)/(CART+RIDER))
    close([data["extension"][0], data["extension"][-1]], amplitude)
    close(data["cartVelocity"][-1], 0)


def check_release(time, data, amplitude):
    # Over this short right-hand interval the relative speed is positive.
    # The cart sees a constant rightward kinetic force in addition to its spring.
    first = time <= 0.02
    t = time[first]
    assert len(t) > 10
    kinetic = MU_K*RIDER*G
    omega = np.sqrt(K/CART)
    shift = kinetic/K
    position = shift + (amplitude-shift)*np.cos(omega*t)
    cart_speed = -omega*(amplitude-shift)*np.sin(omega*t)
    rider_speed = -MU_K*G*t
    close(data["extension"][first], position)
    close(data["cartVelocity"][first], cart_speed)
    close(data["riderVelocity"][first], rider_speed)
    close(data["cartAcceleration"][first], (-K*position+kinetic)/CART)
    close(data["riderAcceleration"][first], -MU_K*G)
    close(data["riderFriction"][first], -kinetic)
    close(data["relativeVelocity"][first], rider_speed-cart_speed)
    # Event iteration at release can leave mode=0 on a near-zero-time event side.
    resolved = first & (time > 1e-8)
    assert np.count_nonzero(resolved) > 10
    assert np.all(data["relativeVelocity"][resolved] > 0)
    assert np.all(data["frictionMode"][resolved] == 1)
    close(data["staticReserve"][0], RIDER*K*(CRITICAL-amplitude)/(CART+RIDER))
    assert data["staticReserve"][0] < 0
    print(f"  release at A={amplitude:.6f} m: a_cart(0+)={data['cartAcceleration'][0]:.6f}, "
          f"a_rider(0+)={data['riderAcceleration'][0]:.6f} m/s^2")


def main():
    out = Path(tempfile.mkdtemp(prefix="spring-rider-"))
    print("Native results:", out, flush=True)
    env = environment()
    env.update(TMP=str(out), TEMP=str(out))
    build(out, env)
    low, high = CRITICAL-0.001, CRITICAL+0.001
    for label, amplitude in (("teaching-default", 0.60), ("stick-flank", low)):
        time, data = run(out, env, label, amplitude)
        check_stick(time, data, amplitude)
        print(f"  {label}: A={amplitude:.6f} m sticks for {PERIOD:.6f} s")
    time, data = run(out, env, "slip-flank", high)
    check_release(time, data, high)
    try:
        check_stick(time, data, high)
    except AssertionError as exc:
        assert "full-cycle sticking force" in str(exc), str(exc)
    else:
        raise AssertionError("The supercritical run satisfied the sticking prediction")
    print(f"Passed three native trajectories, the scene export and the forced-stick control. "
          f"A_crit = {CRITICAL:.6f} m in [{low:.6f}, {high:.6f}] m.")


if __name__ == "__main__":
    main()
