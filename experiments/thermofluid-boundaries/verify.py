"""Compare thermofluid assemblies with independent isentropic and hydrostatic oracles."""
from pathlib import Path
import sys
import tempfile

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_run import build_models, read_trajectory
from native_symbolic import SymbolicRefusal, extract
from sollab_analysis import energy_ledger, export_energy_instance, open_model, operating_point, spectrum

TOL = 2e-6


def relative_error(actual, expected, scale):
    return float(np.max(np.abs(actual - expected)) / scale)


def constants(run, *names):
    return [run.read(name)[0] for name in names]


def ledger_error(run, instance, scale):
    ledger = energy_ledger(run.mat, instance, energy_tol=TOL * scale)
    return relative_error(ledger.residual, 0, scale)


def symbolic(run_dir, name):
    return extract(run_dir / f"{name}_info.json", run_dir / f"{name}_init.xml")


def check_piston(build, instance):
    run = build.run("sealed", model="AdiabaticPiston")
    mass, n, cv, r, area, base_volume, ambient = constants(
        run, "piston.m", "gas.n", "gas.C_v", "gas.R", "gas.A", "gas.V_0", "gas.p_amb")
    x, v, temperature = (run.read(key) for key in ("piston.s", "piston.v", "gas.T"))
    start_volume = base_volume + area * x[0]

    def isentrope(position):
        volume = base_volume + area * position
        temp = temperature[0] * (start_volume / volume)**(r / cv)
        return temp, n * r * temp / volume

    def rates(_, state):
        position, speed = state
        _, pressure = isentrope(position)
        return speed, area * (pressure - ambient) / mass

    ref = solve_ivp(rates, (0, run.time[-1]), (x[0], v[0]), dense_output=True,
                    rtol=1e-12, atol=1e-13)
    assert ref.success, ref.message
    ref_x, ref_v = ref.sol(run.time)
    ref_t, ref_p = isentrope(ref_x)
    error = max(relative_error(actual, expected, np.ptp(expected))
                for actual, expected in ((x, ref_x), (v, ref_v), (temperature, ref_t),
                                         (run.read("gas.p"), ref_p)))
    assert error < TOL, error
    balance = ledger_error(run, instance, .5 * mass * np.max(v**2))
    print(f"gas: x=[{x.min():.6f},{x.max():.6f}] m, T=[{temperature.min():.4f},{temperature.max():.4f}] K, "
          f"p=[{ref_p.min():.2f},{ref_p.max():.2f}] Pa, trajectory={error:.2e}, ledger={balance:.2e}")
    try:
        system = symbolic(build.out, "AdiabaticPiston")
    except SymbolicRefusal as exc:
        assert "Unsupported equation section 'assertions'" in str(exc), exc
        print(f"gas symbolic export refused: {exc}")
    else:
        pressure = n * r * temperature / (base_volume + area * x)
        fields = {
            "piston.s": (x, v),
            "piston.v": (v, area * (pressure - ambient) / mass),
            "gas.T": (temperature, -pressure * area * v / (n * cv)),
        }
        observed = [fields[state.name][0] for state in system.states]
        assert {state.name for state in system.states} == fields.keys()
        errors = []
        for state, rate in zip(system.states, system.rates, strict=True):
            expected = fields[state.name][1]
            actual = sp.lambdify(system.states, rate, "numpy")(*observed)
            errors.append(relative_error(actual, expected, np.max(np.abs(expected))))
        assert max(errors) < TOL, errors
        print(f"gas symbolic vector field: relative error={max(errors):.2e}")

    # Differentiate p(V) on the same isentrope at p = p_amb.
    gamma = 1 + r / cv
    equilibrium_volume = start_volume * (isentrope(x[0])[1] / ambient)**(1 / gamma)
    equilibrium = ((equilibrium_volume - base_volume) / area, isentrope((equilibrium_volume - base_volume) / area)[0])
    return mass, gamma * ambient * area**2 / equilibrium_volume, equilibrium


def check_native_linearization(sources, out, mass, stiffness, equilibrium):
    """Linearize the native gas piston itself at its pressure-balanced isentropic state."""
    position, temperature = equilibrium
    files = [HERE / "AdiabaticPiston.mo", HERE / "PistonEquilibrium.mo"]
    with open_model("PistonEquilibrium", files, out / "omc-linearize") as model:
        op = operating_point(model, {"s_start": position, "T_start": temperature},
                             observables=("gas.p", "gas.p_amb"), must_be_zero=("piston.a",))
    assert_allclose(op.row["gas.p"], op.row["gas.p_amb"], rtol=1e-9)
    rows = spectrum(op, zero_tol=1e-6).table
    oscillatory = [row for row in rows if not row["zero"]]
    assert len(oscillatory) == 2 and len(rows) - len(oscillatory) == len(op.states) - 2, rows
    omega = oscillatory[0]["omega"]
    assert all(abs(row["growth"]) <= 1e-8 * omega for row in oscillatory), rows
    expected = np.sqrt(stiffness / mass)
    assert_allclose(omega, expected, rtol=1e-7)
    print(f"gas native linearization: omega={omega:.6f} rad/s vs isentropic tangent {expected:.6f} "
          f"(relative {abs(omega/expected - 1):.2e}), states={op.states}")


def check_tangent(build, instance, mass, stiffness):
    run = build.run("tangent", model="PistonTangent", params={"spring.c": stiffness, "piston.m": mass})
    assert_allclose(constants(run, "spring.c", "piston.m"), (stiffness, mass), rtol=1e-12)
    system = extract(build.out / "PistonTangent_info.json", build.out / "PistonTangent_init.xml",
                     symbolic=("spring.c", "piston.m"))
    states = {state.name: state for state in system.states}
    position, speed = (states[name] for name in ("piston.s", "piston.v"))
    c, m = system.parameters
    expected = {position: speed, speed: -c * position / m}
    for state, rate in zip(system.states, system.rates, strict=True):
        assert sp.simplify(rate - expected[state]) == 0, rate
    omega = np.sqrt(stiffness / mass)
    x = run.read("piston.s")
    error = relative_error(x, x[0] * np.cos(omega * run.time), abs(x[0]))
    assert error < TOL, error
    balance = ledger_error(run, instance, .5 * stiffness * x[0]**2)
    print(f"gas tangent: symbolic rates match, k={stiffness:.4f} N/m, omega={omega:.6f} rad/s, "
          f"trajectory={error:.2e}, ledger={balance:.2e}")


def check_prism(build, instances):
    safe = build.run("finite", model="PrismRelease")
    area, rho, mass, gravity, surface, floor, height = constants(
        safe, "body.A", "body.rho_f", "body.m", "body.g_eff", "body.surfaceZ0", "body.floorZ", "body.h")
    release = safe.read("body.z")[0]
    equilibrium_draft = mass / (rho * area)
    critical_area = area / (1 - (surface - (floor + release) / 2) / equilibrium_draft)
    print(f"prism: predicted grazing tank area={critical_area:.8f} m^2")

    def oscillator(tank_area):
        lam = 1 - area / tank_area if tank_area else 1
        center = surface - lam * equilibrium_draft
        amplitude = release - center
        omega = np.sqrt(gravity / (lam * equilibrium_draft))
        return lam, center, amplitude, omega

    def heave(run, tank_area, instance):
        lam, center, amplitude, omega = oscillator(tank_area)
        phase = omega * run.time
        reference = center + amplitude * np.cos(phase)
        assert 0 < (surface - reference.max()) / lam < (surface - reference.min()) / lam < height
        assert_allclose(constants(run, "body.A_tank", "body.lambda"), (tank_area, lam), rtol=1e-12)
        error = relative_error(run.read("body.z"), reference, amplitude)
        assert error < TOL, error
        balance = ledger_error(run, instance, .5 * mass * (amplitude * omega)**2)
        print(f"prism A_tank={tank_area:.8f} m^2: omega={omega:.6f} rad/s, "
              f"minimum clearance={center - amplitude - floor:+.6f} m, trajectory={error:.2e}, "
              f"ledger={balance:.2e}")
        return center, amplitude, omega

    heave(safe, safe.read("body.A_tank")[0], instances["PrismRelease"])
    below = .99 * critical_area
    passing = build.run("below-grazing", model="PrismRelease", params={"tankArea": below})
    center, amplitude, _ = heave(passing, below, instances["PrismRelease"])
    assert center - amplitude > floor and np.min(passing.read("body.floorClearance")) > 0

    for label, tank_area in (("above-grazing", 1.01 * critical_area), ("wide", 0.0)):
        run = build.run(label, model="PrismRelease", params={"tankArea": tank_area}, allow_fail=True)
        assert run.returncode != 0 and "penetrated container floor" in run.log, run.log
        time, read = read_trajectory(run.mat)
        _, center, amplitude, omega = oscillator(tank_area)
        arrival = np.arccos((floor - center) / amplitude) / omega
        assert_allclose(time[-1], arrival, rtol=TOL)
        # Compare at the sampled stop time and scale by peak speed. Near grazing,
        # the incoming speed is small and sensitive to the event-location error.
        peak_speed = amplitude * omega
        assert_allclose(read("body.v")[-1], -peak_speed * np.sin(omega * time[-1]),
                        atol=TOL * peak_speed, rtol=0)
        print(f"prism {label}: floor guard stopped native output at t={time[-1]:.6f} s")

    wide = build.run("wide-unguarded", model="UnguardedPrismRelease", params={"tankArea": 0.0})
    center, amplitude, omega = heave(wide, 0.0, instances["UnguardedPrismRelease"])
    contact = np.arccos((floor - center) / amplitude) / omega
    speed = -amplitude * omega * np.sin(omega * contact)
    assert np.min(wide.read("body.floorClearance")) < 0 and wide.read("body.refusedFloor")[-1] == 1
    print(f"prism wide: free-flight floor arrival at {contact:.6f} s, v={speed:.6f} m/s")

    try:
        symbolic(build.out, "PrismRelease")
    except SymbolicRefusal as exc:
        assert "Event indicators" in str(exc), exc
        print(f"prism symbolic export refused: {exc}")
    else:
        raise AssertionError("Expected refusal for the globally eventful prism")


def main():
    names = ("AdiabaticPiston", "PistonTangent", "PrismRelease", "UnguardedPrismRelease")
    sources = [HERE / f"{name}.mo" for name in names]
    with tempfile.TemporaryDirectory(prefix="sollab-thermofluid-") as scratch:
        out = Path(scratch)
        build = build_models(names, sources, out=out, stop=1.2, intervals=4800, tol=1e-11,
                             extra_mos=['setCommandLineOptions("-d=infoXmlOperations");'])
        instances = {}
        for name in names:
            with open_model(name, sources, out / f"omc-{name}") as model:
                instances[name] = export_energy_instance(model, name, out / f"{name}.instance.json")
        mass, stiffness, equilibrium = check_piston(build, instances["AdiabaticPiston"])
        check_native_linearization(sources, out, mass, stiffness, equilibrium)
        check_tangent(build, instances["PistonTangent"], mass, stiffness)
        check_prism(build, instances)


if __name__ == "__main__":
    main()
