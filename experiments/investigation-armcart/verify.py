"""Build the native investigation once and check every run in its own MAT result."""
import sys
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_run import bracket, build_models

MESSAGE = "Sticking refused: inspect N, forwardReserve and reverseReserve"
VISUALS = {"contact.disc", "deck.boxShape", "tangentArrow", "normalArrow", "drive.arrowForce"}


def run(sim, label, mu, force, *, rate=0, refusal=None):
    res = sim.run(
        label,
        params=dict(F=force, mu_s=mu, driveRate=rate),
        event=MESSAGE if refusal is not None else None,
        init_refusal=(refusal == 0),
    )
    time, read = res.time, res.read
    if refusal == 0:
        assert np.all(read("refused") == 1)
    elif refusal is None:
        assert res.stop_reason is None and np.all(read("refused") == 0)
    else:
        assert abs(res.stop_time - refusal) < 1e-7
        assert np.all(read("refused")[time < time[-1] - 1e-8] == 0) and read("refused")[-1] == 1

    drive = force + rate * time
    t = -read("pin.frame_a.fx")
    n = -read("pin.frame_a.fy")

    def close(actual, expected):
        assert_allclose(actual, expected, rtol=0, atol=1e-8, err_msg=label)

    close(t, drive)
    close(n, 10 - 0.75 * drive)
    close(read("T"), t)
    close(read("N"), n)
    close(read("pin.frame_b.fx"), t)
    close(read("pin.frame_b.fy"), n)
    close(read("pin.frame_a.t"), 0)
    scale = read("planarWorld.defaultN_to_m")
    close(read("tangentArrow.coordinates[1]") * scale, t)
    close(read("normalArrow.coordinates[2]") * scale, n)
    close(read("drive.frame_b.fx"), -drive)
    close(read("forwardReserve"), mu * n - t)
    close(read("reverseReserve"), mu * n + t)
    for axis, expected in (("x", 0.8), ("y", 0)):
        for frame in ("tip.frame_b", "surface.frame_b"):
            close(read(f"{frame}.{axis}"), expected)
    close(read("opening"), 0)
    close(read("slip"), 0)
    limiting = np.minimum.reduce([n, mu * n - t, mu * n + t])
    if refusal is None:
        assert np.min(limiting) >= -1e-9
    elif refusal == 0:
        assert limiting[-1] < -1e-9
    else:
        assert abs(limiting[-1]) < 1e-7
    return res, n[-1], t[-1]


def sweep(sim):
    run(sim, "default", 0.5, 2)
    run(sim, "tensile-candidate", 0.5, 16, refusal=0)
    cases = 2
    delta = 1e-4  # Each finite endpoint lies in a 0.0002 N flank-to-flank bracket.
    for mu in (0.1, 0.5, 1.2, 4 / 3, 1.5):
        edges = [(1, 40 * mu / (4 + 3 * mu))]
        if mu < 4 / 3:
            edges.append((-1, -40 * mu / (4 - 3 * mu)))
        for direction, edge in edges:
            run(sim, f"edge-{mu:.5f}-{direction}-0", mu, edge)
            hold = lambda r: r.stop_reason is None
            stop = lambda r: r.stop_reason == MESSAGE
            _, _, width = bracket(
                lambda f: run(sim, f"edge-{mu:.5f}-{direction}-{f:+.6f}", mu, f,
                              refusal=0 if (f - edge) * direction > 0 else None)[0],
                edge - delta, edge + delta,
                expect_low=hold if direction > 0 else stop,
                expect_high=stop if direction > 0 else hold,
            )
            assert_allclose(width, 2 * delta, rtol=0, atol=1e-12)
            cases += 3
    for force in (-delta, 0, delta):
        run(sim, f"frictionless-{force}", 0, force, refusal=0 if force else None)
        cases += 1
    for mu in (1.2, 4 / 3, 1.5):
        for force in (-119, -121, -240):
            _, n, t = run(sim, f"reverse-{mu:.5f}-{force}", mu, force,
                          refusal=0 if mu == 1.2 and force < -120 else None)
            reserve = mu * n + t
            assert_allclose(reserve, 10 * mu + (0.75 * mu - 1) * abs(force), rtol=0, atol=1e-9)
            print(f"mu={mu:.9g}  F={force} N  reverse reserve={reserve:.9g} N")
            cases += 1
    for rate, edge in ((8, 40 / 11), (-16, -8)):
        run(sim, f"depart-{rate}", 0.5, 0, rate=rate, refusal=edge / rate)
        cases += 1
    # The wrong sign in the moment equation predicts only 4 N of compression here.
    _, n, _ = run(sim, "moment-sign-control", 0.5, -8)
    assert abs((10 + 0.75 * (-8)) - n) > 10
    return cases + 1


if __name__ == "__main__":
    sim = build_models("ArmCart", [HERE / "ArmCart.mo"], prefix="armcart-",
                       stop=1, intervals=50, tol=1e-9, visuals=VISUALS)
    print("Native results:", sim.out, flush=True)
    print(f"Passed {sweep(sim)} native runs and visual-object export checks.")
