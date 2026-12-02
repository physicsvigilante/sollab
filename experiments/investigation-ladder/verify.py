"""Sweep independently initialized native equilibrium candidates."""
import sys
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_run import bracket, build_models

L, M, MASS, G = 4.8, 24, 16, 9.81
THETA, MU = np.arctan(4 / 3), 0.32
STOP, STEP, ATOL = 0.2, 0.005, 2e-8
FRICTION = "Ladder refused: floor friction exhausted"
POSE = "Ladder pose refused: top is below the floor."
VISUALS = {"ladderView.cyl", "loadView.disc", "floorView.boxShape", "wallView.boxShape",
           "floorNormalArrow", "wallNormalArrow", "frictionArrow"}
REFLECTED_MOS = ('loadString("model ReflectedLadder extends LadderLoad(final heightSeedSign=-1); '
                 'end ReflectedLadder;");')


def trial(sim, label, mu, station, *, refuses=False):
    res = sim.run(
        label,
        params=dict(mu_s=mu, station=station),
        event=FRICTION if refuses else None,
        init_refusal=refuses,
    )
    read = res.read

    def close(actual, expected):
        assert_allclose(actual, expected, atol=ATOL, rtol=0, err_msg=label)

    close(read("refusal"), int(refuses))
    foot = np.array([L * np.cos(THETA), 0])
    direction = np.array([-np.cos(THETA), np.sin(THETA)])
    for frame, expected in (("floorPin.frame_b", foot), ("topPin.frame_b", foot + L * direction)):
        for axis, value in zip(("x", "y"), expected, strict=True):
            close(read(f"{frame}.{axis}"), value)
    assert np.all(read("topPin.frame_b.y") > read("floorPin.frame_b.y"))
    for body, offset in (("ladder", L / 2), ("payload", station)):
        for axis, value in enumerate(foot + offset * direction, 1):
            close(read(f"{body}.r[{axis}]"), value)
            for quantity in ("v", "a"):
                close(read(f"{body}.{quantity}[{axis}]"), 0)
        close(read(f"{body}.w"), 0)
        close(read(f"{body}.z"), 0)

    floor = (M + MASS) * G
    wall = (M * L / 2 + MASS * station) * G / (L * np.tan(THETA))
    margin = mu * floor - wall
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
    return res, actual[-1]


def main():
    sim = build_models(
        ["LadderLoad", "ReflectedLadder"], [HERE / "LadderLoad.mo"],
        prefix="ladder-load-", stop=STOP, intervals=round(STOP / STEP), tol=1e-10,
        extra_mos=[REFLECTED_MOS], visuals={"LadderLoad": VISUALS},
    )
    print("Native results:", sim.out, flush=True)
    critical = (MU * (M + MASS) * L * np.tan(THETA) - M * L / 2) / MASS
    assert 0 < critical < L
    holds = refusals = 0
    for index, station in enumerate(np.linspace(0, L, 9)):
        refuses = station > critical
        trial(sim, f"standard-{index}", MU, station, refuses=refuses)
        trial(sim, f"high-grip-{index}", 0.56, station)
        holds += 2 - int(refuses)
        refusals += int(refuses)
    _, eq_margin = trial(sim, "critical-+0.000", MU, critical)
    lo, hi, width = bracket(
        lambda s: trial(sim, f"critical-{s - critical:+.3f}", MU, s, refuses=s > critical),
        critical - 0.001, critical + 0.001,
        expect_low=lambda pair: pair[0].stop_reason is None,
        expect_high=lambda pair: pair[0].stop_reason == FRICTION,
    )
    assert_allclose(width, 0.002, rtol=0, atol=1e-12)
    for station, margin in ((critical - 0.001, lo[1]), (critical, eq_margin), (critical + 0.001, hi[1])):
        print(f"  s={station:.6f} m: floor friction reserve={margin:+.6f} N")
    holds += 2
    refusals += 1
    top_mu = (M / 2 + MASS) / ((M + MASS) * np.tan(THETA))
    trial(sim, "top-equality", top_mu, L)
    holds += 1
    trial(sim, "smooth-floor", 0, 0, refuses=True)
    refusals += 1

    reflected = sim.run("reflected-pose", model="ReflectedLadder", allow_fail=True)
    assert reflected.returncode != 0 and POSE in reflected.log, reflected.log
    print(f"Passed {holds} holding snapshots, {refusals} named friction refusals, "
          "the reflected-pose control, and native scene export.")


if __name__ == "__main__":
    main()
