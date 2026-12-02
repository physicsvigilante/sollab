"""Qualify the native peg catch and bracket the limit of the taut arc."""
import sys
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.special import ellipk

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from event_balance import Body, check_event_balance
from native_run import bracket, build_models
from sollab_analysis import phase_transfer

LENGTH, MASS, G, ALPHA = 2.4, 1.25, 9.81, 0.75
HEIGHT = LENGTH * (1 - np.cos(ALPHA))
CRITICAL_DEPTH = LENGTH - HEIGHT
STOP, STEP, ATOL = 2, 0.0005, 2e-7
CATCH = "Peg catch at the shared bottom"
TURN = "First turning point about the peg"
SLACK = "Peg string reached zero tension"
OBSERVABLES = ("theta", "omega", "speed", "radius", "tension", "rise", "energy",
               "bob.r[1]", "bob.r[2]", "bob.v[1]", "bob.v[2]", "bob.a[2]")
BASE_VISUALS = {"stringView.cyl", "pegView.disc", "bobView.disc", "pivotView.disc"}


def close(actual, predicted, atol=ATOL):
    assert_allclose(actual, predicted, atol=atol, rtol=0)


def run_phase(sim, phase, label, event, **params):
    res = sim.run(label, model=phase, params=params, observables=OBSERVABLES, event=event)
    latches = ("caught",) if phase == "Before" else ("turned", "slack")
    active = {CATCH: "caught", TURN: "turned", SLACK: "slack"}[event]
    for key in latches:
        latch = res.read(key)
        assert (latch[res.time < res.time[-1] - 1e-9] == 0).all() and latch[-1] == (key == active), key
    return res, {"time": res.time, **res.data}


def position_and_velocity(data, index):
    return (np.array([data[f"bob.r[{axis}]"][index] for axis in (1, 2)]),
            np.array([data[f"bob.v[{axis}]"][index] for axis in (1, 2)]))


def incoming(sim):
    _, before = run_phase(sim, "Before", "long-arc", CATCH, theta0=-ALPHA)
    angle = before["theta"]
    close(angle[0], -ALPHA)
    close(angle[-1], 0)
    close(before["time"][-1], np.sqrt(LENGTH / G) * ellipk(np.sin(ALPHA / 2) ** 2))
    close(before["radius"], LENGTH)
    close(before["rise"], LENGTH * (1 - np.cos(angle)))
    close(before["energy"], MASS * G * HEIGHT)
    close(before["tension"], MASS * (G * np.cos(angle) + before["speed"] ** 2 / LENGTH))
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


def short_arc(sim, before, label, depth, *, slack=False):
    radius = LENGTH - depth
    point, velocity = position_and_velocity(before, -1)
    angle = np.arctan2(point[0], -(point[1] + depth))
    tangent = np.array([np.cos(angle), np.sin(angle)])
    last_res = {}

    def _run(**starts):
        res, data = run_phase(sim, "After", label, SLACK if slack else TURN, pegDepth=depth, **starts)
        last_res["res"] = res
        return data

    after = phase_transfer(_run, {"theta0": ("theta", angle), "omega0": ("omega", (velocity @ tangent) / radius)},
                           atol=ATOL)
    audit_catch(before, after, depth, [0, 0])
    speed = np.sqrt(2 * G * HEIGHT)
    close([before["speed"][-1], after["speed"][0]], speed)
    for data, i, r in ((before, -1, LENGTH), (after, 0, radius)):
        close(data["tension"][i], MASS * (G + speed ** 2 / r))
        close(data["bob.a[2]"][i], speed ** 2 / r)
    assert after["tension"][0] > before["tension"][-1]

    theta = after["theta"]
    close(after["radius"], radius)
    close(after["rise"], radius * (1 - np.cos(theta)))
    close(after["energy"], MASS * G * HEIGHT)
    close(after["tension"], MASS * G * (3 * np.cos(theta) - 2 + 2 * HEIGHT / radius))
    if slack:
        phi = np.arccos((2 / 3) * (1 - HEIGHT / radius))
        close(theta[-1], phi)
        close(after["tension"][-1], 0)
        assert phi > np.pi / 2 and after["speed"][-1] > 0.05
    else:
        phi = np.arccos(1 - HEIGHT / radius)
        minimum = MASS * G * np.cos(phi)
        close(theta[-1], phi)
        close(after["omega"][-1], 0)
        close(after["rise"][-1], HEIGHT)
        close(np.min(after["tension"]), minimum)
        assert minimum > 0
    assert np.all(after["tension"][after["time"] < after["time"][-1] - 1e-8] > 0)
    print(f"  {label}: d={depth:.9f} m, phi={phi:.6f} rad, "
          f"T_end={after['tension'][-1]:.6f} N, v_end={after['speed'][-1]:.6f} m/s")
    return last_res["res"], after


def main():
    sim = build_models(
        [("PegCatch.Before", "Before"), ("PegCatch.After", "After")],
        [HERE / "PegCatch.mo"],
        prefix="peg-catch-", stop=STOP, intervals=round(STOP / STEP), tol=1e-11,
        visuals={"Before": (BASE_VISUALS, {"upperView.cyl"}),
                 "After": (BASE_VISUALS | {"upperView.cyl"}, ())},
    )
    print("Native results:", sim.out, flush=True)
    before = incoming(sim)
    _, nominal = short_arc(sim, before, "nominal", 0.9)
    _, _, width = bracket(
        lambda d: short_arc(sim, before, "slack-flank" if d > CRITICAL_DEPTH else "taut-flank",
                            d, slack=d > CRITICAL_DEPTH)[0],
        CRITICAL_DEPTH - 0.01, CRITICAL_DEPTH + 0.01,
        expect_low=lambda r: r.stop_reason == TURN,
        expect_high=lambda r: r.stop_reason == SLACK,
    )
    close(width, 0.02, 1e-12)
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
