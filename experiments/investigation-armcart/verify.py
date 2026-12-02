"""Build the native investigation once and check every run in its own MAT result."""
import xml.etree.ElementTree as ET
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(HERE.parent / "m3-native-analysis"))
from native_toolchain import OM, PM, environment, require_effective_overrides, require_overrides_applied
from trajectory_checks import read_trajectory, require_logged_coverage

OUT = Path(tempfile.mkdtemp(prefix="armcart-"))
ENV = environment()
ENV.update(TMP=str(OUT), TEMP=str(OUT))
MESSAGE = "Sticking refused: inspect N, forwardReserve and reverseReserve"


def build():
    commands = ['setCommandLineOptions("-d=visxml");', 'loadModel(Modelica,{"4.1.0"});']
    for source in (PM, REPO / "Sollab/package.mo", HERE / "ArmCart.mo"):
        commands.append(f'loadFile("{source.as_posix()}");')
    commands.append('buildModel(ArmCart,stopTime=1,numberOfIntervals=50,tolerance=1e-9,outputFormat="mat");')
    (OUT / "build.mos").write_text("\ngetErrorString();\n".join(commands) + "\ngetErrorString();")
    result = subprocess.run([OM / "bin/omc", "build.mos"], cwd=OUT, env=ENV,
                            text=True, capture_output=True, timeout=180, check=True)
    log = result.stdout + result.stderr
    (OUT / "build.log").write_text(log)
    assert (OUT / "ArmCart.exe").exists(), log


def run(label, mu, force, *, rate=0, refusal=None):
    params = dict(F=force, mu_s=mu, driveRate=rate)
    mat = OUT / (label + ".mat")
    overrides = ",".join(f"{k}={v:.17g}" for k, v in params.items())
    result = subprocess.run([OUT / "ArmCart.exe", "-r=" + str(mat), "-override=" + overrides],
                            cwd=OUT, env=ENV, capture_output=True, text=True, timeout=60)
    log = result.stdout + result.stderr
    (OUT / (label + ".log")).write_text(log)
    require_overrides_applied(log)
    assert result.returncode == 0 and "simulation finished successfully" in log, log
    require_effective_overrides(mat, params)
    time, read = read_trajectory(mat)
    if refusal == 0:
        assert "terminate() at initialization" in log and MESSAGE in log, log
        assert len(time) and np.all(time == 0) and np.all(read("refused") == 1)
    else:
        require_logged_coverage(time, 1, .02, label, log, event=MESSAGE if refusal else None)
        if refusal is None:
            assert MESSAGE not in log and np.all(read("refused") == 0)
        else:
            assert abs(time[-1] - refusal) < 1e-7
            assert np.all(read("refused")[time < time[-1]-1e-8] == 0)
            assert read("refused")[-1] == 1
    drive = force + rate*time
    t = -read("pin.frame_a.fx")
    n = -read("pin.frame_a.fy")

    def close(actual, expected):
        assert_allclose(actual, expected, rtol=0, atol=1e-8, err_msg=label)

    close(t, drive)
    close(n, 10 - .75*drive)
    close(read("T"), t)
    close(read("N"), n)
    close(read("pin.frame_b.fx"), t)
    close(read("pin.frame_b.fy"), n)
    close(read("pin.frame_a.t"), 0)
    scale = read("planarWorld.defaultN_to_m")
    close(read("tangentArrow.coordinates[1]")*scale, t)
    close(read("normalArrow.coordinates[2]")*scale, n)
    close(read("drive.frame_b.fx"), -drive)
    close(read("forwardReserve"), mu*n-t)
    close(read("reverseReserve"), mu*n+t)
    for axis, expected in (("x", .8), ("y", 0)):
        for frame in ("tip.frame_b", "surface.frame_b"):
            close(read(frame + "." + axis), expected)
    close(read("opening"), 0)
    close(read("slip"), 0)
    limiting = np.minimum.reduce([n, mu*n-t, mu*n+t])
    if refusal is None:
        assert np.min(limiting) >= -1e-9
    elif refusal == 0:
        assert limiting[-1] < -1e-9
    else:
        assert abs(limiting[-1]) < 1e-7
    return n[-1], t[-1]


def sweep():
    run("default", .5, 2)
    run("tensile-candidate", .5, 16, refusal=0)
    cases = 2
    delta = 1e-4  # Each finite endpoint lies in a 0.0002 N flank-to-flank bracket.
    for mu in (0.1, 0.5, 1.2, 4/3, 1.5):
        edges = [(1, 40*mu/(4+3*mu))]
        if mu < 4/3:
            edges.append((-1, -40*mu/(4-3*mu)))
        for direction, edge in edges:
            for flank in (-1, 0, 1):
                run(f"edge-{mu:.5f}-{direction}-{flank}", mu, edge+flank*direction*delta,
                    refusal=0 if flank == 1 else None)
                cases += 1
    for force in (-delta, 0, delta):
        run(f"frictionless-{force}", 0, force, refusal=0 if force else None)
        cases += 1
    for mu in (1.2, 4/3, 1.5):
        for force in (-119, -121, -240):
            n, t = run(f"reverse-{mu:.5f}-{force}", mu, force,
                       refusal=0 if mu == 1.2 and force < -120 else None)
            reserve = mu*n+t
            assert_allclose(reserve, 10*mu+(0.75*mu-1)*abs(force), rtol=0, atol=1e-9)
            print(f"mu={mu:.9g}  F={force} N  reverse reserve={reserve:.9g} N")
            cases += 1
    for rate, edge in ((8, 40/11), (-16, -8)):
        run(f"depart-{rate}", .5, 0, rate=rate, refusal=edge/rate)
        cases += 1
    # The wrong sign in the moment equation predicts only 4 N of compression here.
    n, _ = run("moment-sign-control", .5, -8)
    wrong_normal = 10 + .75*(-8)
    assert abs(wrong_normal - n) > 10
    return cases + 1


if __name__ == "__main__":
    print("Native results:", OUT, flush=True)
    build()
    scene = ET.parse(OUT / "ArmCart_visual.xml")
    objects = {element.text for element in scene.iter("ident")}
    for required in ("contact.disc", "deck.boxShape", "tangentArrow",
                     "normalArrow", "drive.arrowForce"):
        assert required in objects, required
    print(f"Passed {sweep()} native runs and visual-object export checks.")
