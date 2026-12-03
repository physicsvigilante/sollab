"""Reproduce the symbolic ladder against independent mechanics and OMC trajectories."""
from pathlib import Path
import sys
import tempfile

import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models
from native_symbolic import SymbolicRefusal, extract

CASES = {
    "SpringMass": (("m", "k", "d"), [(2, 12, .8), (1.4, 18, .3)]),
    "SeriesRLC": (("resistance", "inductance", "capacitance"), [(.6, 2, .2), (1, 1.4, .3)]),
    "Pendulum": (("m", "L", "g"), [(2, .9, 9.81), (3, 1.2, 8)]),
    "DoublePendulum": (("M", "m", "L", "ell", "g"),
                       [(3, 2, .9, .7, 9.81), (2, 1.1, 1.2, .8, 8)]),
}


def oracle(name, state, params, accelerations=None):
    q, v = state[:2]
    if name == "SpringMass":
        m, k, d = params
        return sp.Matrix([v, -(k*q + d*v)/m])
    if name == "SeriesRLC":
        r, ell, c = params
        return sp.Matrix([v/c, -(q + r*v)/ell])
    if name == "Pendulum":
        m, ell, g = params
        return sp.Matrix([v, -g*sp.sin(q)/ell])

    # Relative second joint angle. Build the two Euler-Lagrange balances
    # independently from the two point masses' Cartesian positions.
    r, w = state[2:]
    M, m, L, ell, g = params
    x = sp.Matrix([L*sp.sin(q), L*sp.sin(q) + ell*sp.sin(q+r)])
    y = sp.Matrix([-L*sp.cos(q), -L*sp.cos(q) - ell*sp.cos(q+r)])
    coordinates, speeds = (q, r), sp.Matrix([v, w])
    dx, dy = x.jacobian(coordinates)*speeds, y.jacobian(coordinates)*speeds
    T = sum(mass*(a*a+b*b)/2 for mass, a, b in zip((M, m), dx, dy))
    U = g*(M*y[0]+m*y[1])
    momentum = sp.Matrix([T.diff(speed) for speed in speeds])
    mass = momentum.jacobian(speeds)
    force = sp.Matrix([(U-T).diff(a) for a in coordinates]) + momentum.jacobian(coordinates)*speeds
    mass = mass.applyfunc(sp.trigsimp)
    force = force.applyfunc(sp.trigsimp)
    if accelerations is not None:
        return mass * accelerations + force
    accel = -mass.inv()*force
    return sp.Matrix([v, accel[0], w, accel[1]])


def frequency(rates, states, point):
    jac = rates.jacobian(states).subs(dict.fromkeys(states, 0)).subs(point)
    return np.sort(np.abs(np.linalg.eigvals(np.asarray(jac.tolist(), dtype=float)).imag))[1::2]


def validate(native, name, system, names, points):
    states, params = system.states, system.parameters
    extracted = sp.Matrix([sp.trigsimp(rate) for rate in system.rates])
    expected = oracle(name, states, params)
    differences = (oracle(name, states, params, extracted[1::2, 0])
                   if name == "DoublePendulum" else extracted - expected)
    for diff in differences:
        numerator = sp.cancel(diff).as_numer_denom()[0]
        assert sp.trigsimp(numerator, method="fu") == 0, (name, diff)
    if name == "SpringMass":
        assert sp.simplify(system.relation("body.a") - extracted[1]) == 0
    system.linearization(dict.fromkeys(states, 0))

    for index, values in enumerate(points, start=1):
        point = dict(zip(params, values, strict=True))
        run = native.run(f"{name}-{index}", model=name, params=dict(zip(names, values, strict=True)),
                         observables=tuple(s.name for s in states))
        observed = np.vstack([run.data[s.name] for s in states])
        unique, indices = np.unique(run.time, return_inverse=True)
        # Measured native initial state seeds the independent IVP.
        hand = sp.lambdify(states, expected.subs(point), "numpy")
        ref = solve_ivp(lambda t, y: hand(*y).ravel(), (0, native.stop), observed[:, 0],
                        t_eval=unique, atol=1e-13, rtol=1e-12)
        assert ref.success, ref.message
        reference = ref.y[:, indices]
        trajectory_error = np.max(np.max(np.abs(observed-reference), axis=1)
                                  / np.max(np.abs(reference), axis=1))
        assert trajectory_error < 2e-6, (name, trajectory_error)
        # Evaluate the native symbolic vector field against the independent field
        # at actual OMC samples, using channel-wise peak magnitudes as scales.
        fields = [sp.lambdify(states, rate.subs(point), "numpy") for rate in extracted]
        predicted = np.stack([np.broadcast_to(f(*observed), run.time.shape) for f in fields])
        witness = np.vstack([run.read(f"der({s.name})") for s in states])
        rate_error = np.max(np.max(np.abs(predicted-witness), axis=1)
                            / np.max(np.abs(witness), axis=1))
        assert rate_error < 2e-6, (name, rate_error)
        modes = frequency(extracted, states, point)
        np.testing.assert_allclose(modes, frequency(expected, states, point), rtol=1e-8, atol=0)
        print(f"{name} {index}: rate {rate_error:.3g}, trajectory {trajectory_error:.3g}, "
              f"omega {modes}", flush=True)


def refuse(out, name, match, params=()):
    try:
        extract(out / f"{name}_info.json", out / f"{name}_init.xml", symbolic=params)
    except SymbolicRefusal as exc:
        if match not in str(exc):
            raise
        print(f"{name}: {exc}", flush=True)
    else:
        raise AssertionError(f"{name}: expected refusal")


def main():
    out = Path(tempfile.mkdtemp(prefix="sym-"))
    print(out, flush=True)
    names = [*CASES, "CartPendulum", "Folded"]
    models = [(f"SymbolicCases.{name}", name) for name in names] + [("RopeRest", "RopeRest")]
    native = build_models(models, [HERE / "SymbolicCases.mo",
                                   REPO / "experiments/m3-native-analysis/RopeRest.mo"],
                          out=out, stop=2, intervals=400, extra_mos=['setCommandLineOptions("-d=infoXmlOperations");'])
    for param in ("selected", "finalMass", "structural"):
        refuse(out, "Folded", f"Requested parameter '{param}' was folded", (param,))
    refuse(out, "CartPendulum", "Unresolved constant binding for slide.e[1]")
    refuse(out, "RopeRest", "Event indicators")
    for k in (16, 24):
        rope = native.run(f"rope-{k}", model="RopeRest", params={"spring.c": k},
                          observables=("a.s", "b.s", "rope.T"))
        a = 1 + (2.5 - 2)*9.81/k
        observed = np.vstack([rope.data[name] for name in ("a.s", "b.s", "rope.T")])
        reference = np.broadcast_to(np.array([a, 2-a, 2.5*9.81])[:, None], observed.shape)
        error = np.max(np.abs(observed-reference) / np.abs(reference))
        assert error < 2e-6, error
        print(f"RopeRest native-only k={k}: pose/tension relative error {error:.3g}", flush=True)
    for name, (params, points) in CASES.items():
        system = extract(out / f"{name}_info.json", out / f"{name}_init.xml", symbolic=params)
        validate(native, name, system, params, points)


if __name__ == "__main__":
    main()
