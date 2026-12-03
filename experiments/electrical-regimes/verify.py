
"""Compare native electrical trajectories and energy balances with independent oracles."""
import sys
import tempfile
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import cumulative_trapezoid, solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_run import build_models

TRAJECTORY_TOL = 2e-6
ENERGY_TOL = 2e-5


def relative_error(actual, expected, scale=None):
    if scale is None:
        scale = np.max(np.abs(expected))
    assert scale > 0
    return np.max(np.abs(actual - expected)) / scale


def ledger(time, supplied, dissipated, stored):
    """Close energy against integrated native port powers on the native grid."""
    source = cumulative_trapezoid(supplied, time, initial=0)
    loss = cumulative_trapezoid(dissipated, time, initial=0)
    error = relative_error(stored - stored[0] + loss, source)
    assert error < ENERGY_TOL, error
    return error


def electrothermal(build):
    threshold = np.sqrt(0.72 / (3.2 * 0.06))
    for name, current in (("stable", 1.4), ("critical", threshold), ("runaway", 2.4)):
        run = build.run(name, model="ElectrothermalFeedback", params={"I": current})
        read = run.read
        heat_capacity, resistance, alpha, cooling = 2.3, 3.2, 0.06, 0.72
        power = current**2 * resistance
        rate = (power * alpha - cooling) / heat_capacity
        if name == "critical":
            assert abs(rate) < 1e-14
            expected_rise = power * run.time / heat_capacity
        else:
            expected_rise = power / heat_capacity * np.expm1(rate * run.time) / rate
        rise = read("body.T") - 293.0
        error = relative_error(rise, expected_rise)
        assert error < TRAJECTORY_TOL, error
        ledger_error = ledger(run.time, -read("supply.v") * read("supply.i"),
                              read("cooling.Q_flow"), heat_capacity * rise)
        print(f"{name}: I={current:.6f} A, rate={rate:.6f}/s, rise={rise[-1]:.6f} K, "
              f"trajectory={error:.2e}, energy={ledger_error:.2e}")


def coupled_coils(build):
    resistance = np.diag([1.3, 2.6])
    voltage = np.array([4.7, 0.0])
    lp, ls = 0.46, 0.27
    for coupling in (0.0, 0.6, 0.95, 0.999):
        run = build.run(f"coupling-{coupling}", model="CoupledCoils", params={"k": coupling})
        mutual = coupling * np.sqrt(lp * ls)
        inductance = np.array([[lp, mutual], [mutual, ls]])
        oracle = solve_ivp(lambda _, current: np.linalg.solve(inductance, voltage - resistance @ current),
                           (0, run.time[-1]), [0.0, 0.0], method="Radau", dense_output=True,
                           rtol=1e-10, atol=1e-12)
        assert oracle.success, oracle.message
        expected = oracle.sol(run.time)
        read = run.read
        native = np.vstack([read("coils.i1"), read("coils.i2")])
        scale = np.max(np.abs(expected[0]))
        error = relative_error(native, expected, scale)
        assert error < TRAJECTORY_TOL, error
        if coupling == 0:
            assert np.max(np.abs(native[1])) < TRAJECTORY_TOL * scale
        else:
            assert np.min(native[1]) < 0
        stored = 0.5 * np.sum(native * (inductance @ native), axis=0)
        losses = read("primary.v") * read("primary.i") + read("secondary.v") * read("secondary.i")
        ledger_error = ledger(run.time, -read("supply.v") * read("supply.i"), losses, stored)
        print(f"k={coupling:g}: secondary peak={-np.min(native[1]):.6f} A, "
              f"cond(L)={np.linalg.cond(inductance):.3g}, trajectory={error:.2e}, energy={ledger_error:.2e}")

    # At k=1 the initial voltage must lie in the column space of L.
    # Zero winding currents and a nonzero DC supply violate that constraint.
    null_vector = np.array([np.sqrt(ls), -np.sqrt(lp)])
    mismatch = null_vector @ voltage
    assert abs(mismatch) > 0.1 * np.linalg.norm(null_vector) * np.linalg.norm(voltage)
    boundary = build.run("perfect-coupling", model="CoupledCoils", params={"k": 1.0}, allow_fail=True)
    assert boundary.returncode != 0, "Inconsistent perfect-coupling initialization was accepted"
    assert "Solving linear system" in boundary.log and "failed at time=0." in boundary.log, boundary.log
    assert "simulation terminated by an assertion at initialization" in boundary.log, boundary.log
    print(f"k=1: no compatible zero-current initial condition, native exit={boundary.returncode}")


def dielectric(build):
    rating, resistance, capacitance = 6.5, 4.2, 0.35
    tau = resistance * capacitance
    for name, voltage in (("subthreshold", 5.0), ("asymptotic", rating),
                          ("crossing", 9.0), ("negative-crossing", -13.0)):
        crosses = abs(voltage) > rating
        event = "Dielectric voltage limit reached" if crosses else None
        run = build.run(name, model="DielectricLimit", params={"V": voltage}, event=event)
        expected = -voltage * np.expm1(-run.time / tau)
        read = run.read
        actual = read("capacitor.v")
        error = relative_error(actual, expected)
        assert error < TRAJECTORY_TOL, error
        if crosses:
            expected_time = -tau * np.log1p(-rating / abs(voltage))
            assert_allclose(run.stop_time, expected_time, rtol=TRAJECTORY_TOL)
            assert_allclose(abs(actual[-1]), rating, rtol=TRAJECTORY_TOL)
        else:
            assert np.all(np.abs(actual) < rating)
        stored = 0.5 * capacitance * actual**2
        ledger_error = ledger(run.time, -read("supply.v") * read("supply.i"),
                              read("load.v") * read("load.i"), stored)
        print(f"{name}: t={run.stop_time:.6f} s, v={actual[-1]:.6f} V, "
              f"trajectory={error:.2e}, energy={ledger_error:.2e}")


def main():
    names = ("ElectrothermalFeedback", "CoupledCoils", "DielectricLimit")
    with tempfile.TemporaryDirectory(prefix="sollab-electrical-") as scratch:
        build = build_models(names, [HERE / f"{name}.mo" for name in names],
                             out=scratch, stop=6.0, intervals=12000)
        electrothermal(build)
        coupled_coils(build)
        dielectric(build)


if __name__ == "__main__":
    main()
