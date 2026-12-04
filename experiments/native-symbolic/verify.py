"""Reproduce the symbolic ladder against independent mechanics and OMC trajectories."""
import json
from pathlib import Path
import sys
import tempfile
import xml.etree.ElementTree as ET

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
    "DoublePendulum": (("M", "m", "L", "ell", "g", "torque1", "torque2"),
                       [(3, 2, .9, .7, 9.81, .03, -.02), (2, 1.1, 1.2, .8, 8, -.04, .05)]),
    "CartPendulum": (("M", "m", "L", "g", "torque", "push"),
                     [(3, 2, .9, 9.81, .03, -.08), (2, 1.1, 1.2, 8, -.02, .06)]),
    "TwoMassChain": (("m1", "m2", "k1", "k2", "push1", "push2"),
                     [(2, 3, 12, 18, .1, -.2), (1.5, 2, 14, 9, -.15, .25)]),
}
MECHANICAL = {
    "DoublePendulum": ("first.phi", "first.w", "second.phi", "second.w"),
    "CartPendulum": ("hinge.phi", "hinge.w", "slide.s", "slide.v"),
    "TwoMassChain": ("first.s", "first.v", "second.s", "second.v"),
}
PROBES = {
    "DoublePendulum": {"torque1": "drive1.flange", "torque2": "drive2.flange"},
    "CartPendulum": {"torque": "drive.flange", "push": "force.flange"},
    "TwoMassChain": {"push1": "force1.flange", "push2": "force2.flange"},
}


def oracle(name, state, params):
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

    raise ValueError(name)


def lagrangian(name, state, params):
    q, v, r, w = state
    if name == "DoublePendulum":
        # The second coordinate is a relative joint angle.
        M, m, L, ell, g = params
        x = sp.Matrix([L*sp.sin(q), L*sp.sin(q) + ell*sp.sin(q+r)])
        y = sp.Matrix([-L*sp.cos(q), -L*sp.cos(q) - ell*sp.cos(q+r)])
        U = g*(M*y[0]+m*y[1])
    elif name == "CartPendulum":
        M, m, L, g = params
        x = sp.Matrix([r, r + L*sp.sin(q)])
        y = sp.Matrix([0, -L*sp.cos(q)])
        U = m*g*y[1]
    else:
        M, m, k1, k2 = params
        x, y = sp.Matrix([q, r]), sp.zeros(2, 1)
        U = (2*k1*q*q + 3*k2*(r-q)**2)/2
    coordinates, speeds = (q, r), sp.Matrix([v, w])
    dx, dy = x.jacobian(coordinates)*speeds, y.jacobian(coordinates)*speeds
    T = sum(mass*(a*a+b*b)/2 for mass, a, b in zip((M, m), dx, dy))
    momentum = sp.Matrix([T.diff(speed) for speed in speeds])
    mass = momentum.jacobian(speeds)
    force = sp.Matrix([(T-U).diff(a) for a in coordinates]) - momentum.jacobian(coordinates)*speeds
    return mass.applyfunc(sp.trigsimp), force.applyfunc(sp.trigsimp), sp.hessian(U, coordinates)


def assert_zero(name, expressions):
    for diff in expressions:
        numerator = sp.cancel(diff).as_numer_denom()[0]
        assert sp.trigsimp(numerator, method="fu") == 0, (name, diff)


def frequency(rates, states, point):
    jac = rates.jacobian(states).subs(dict.fromkeys(states, 0)).subs(point)
    return np.sort(np.abs(np.linalg.eigvals(np.asarray(jac.tolist(), dtype=float)).imag))[1::2]


def validate(native, name, system, names, points):
    states, params = system.states, system.parameters
    rates = dict(zip(states, system.rates))
    if name in MECHANICAL:
        by_name = {s.name: s for s in states}
        states = tuple(by_name[key] for key in MECHANICAL[name])
    extracted = sp.Matrix([sp.trigsimp(rates[s]) for s in states])
    rest = dict.fromkeys(states, 0)
    unloaded = {}
    if name in MECHANICAL:
        q, v = states[::2], states[1::2]
        effort = params[-2:]
        unloaded = dict.fromkeys(effort, 0)
        mass, force, stiffness = lagrangian(name, states, params[:-2])
        reduction = system.mechanical_reduction(q, v, PROBES[name])
        assert_zero(name, reduction.mass - mass)
        assert_zero(name, reduction.forces - force)
        assert_zero(name, reduction.stiffness(rest) - stiffness.subs(rest))
        forced = force + sp.Matrix(effort)
        assert_zero(name, mass * extracted[1::2, 0] - forced)
        accel = mass.inv() * forced
        expected = sp.Matrix([v[0], accel[0], v[1], accel[1]])
    else:
        expected = oracle(name, states, params)
        assert_zero(name, extracted - expected)
    if name == "SpringMass":
        assert sp.simplify(system.relation("body.a") - extracted[1]) == 0
    system.linearization(rest | unloaded)

    for index, values in enumerate(points, start=1):
        point = dict(zip(params, values, strict=True))
        witnesses = ("drive1.w", "drive2.w") if name == "DoublePendulum" else ()
        run = native.run(f"{name}-{index}", model=name, params=dict(zip(names, values, strict=True)),
                         observables=tuple(s.name for s in states) + witnesses)
        observed = np.vstack([run.data[s.name] for s in states])
        if witnesses:
            np.testing.assert_allclose(run.data["drive1.w"], observed[1])
            np.testing.assert_allclose(run.data["drive2.w"], observed[3])
            assert np.max(np.abs(observed[1] - observed[3])) > 1e-3
        if name in MECHANICAL:
            # Check the unforced rest position and every sampled native position.
            samples = np.column_stack((np.zeros(len(q)), observed[::2]))
            for condition in reduction.positive_definite:
                evaluate = sp.lambdify(q, condition.lhs.subs(point), "numpy")
                values = evaluate(*samples)
                assert np.all(np.isfinite(values) & (values > 0)), (name, index, condition)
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
        mode_point = point | unloaded
        modes = frequency(extracted, states, mode_point)
        np.testing.assert_allclose(modes, frequency(expected, states, mode_point), rtol=1e-8, atol=0)
        print(f"{name} {index}: rate {rate_error:.3g}, trajectory {trajectory_error:.3g}, "
              f"omega {modes}", flush=True)


def load(out, name, params=()):
    return extract(out / f"{name}_info.json", out / f"{name}_init.xml", symbolic=params,
                   flat_path=out / f"{name}.flat.mo")


# Effort-isolation controls: (model, probe multiplicity seen by body.a at release, refusal text).
# Each control reuses the probe outside its source, so the true generalized effort is not u.
ISOLATION = {
    "Echo": (2, "echo.f = drive.f_constant"),
    "DirectEcho": (2, "the compiled export"),
    "HalfViaFlange": (sp.Rational(1, 2), "extra.f = 0.5 * drive.flange.f"),
    "ReversedTwice": (-1, "extra.f = -2.0 * drive.f_constant"),
    "EchoElsewhere": (1, "echo.f = drive.f_constant"),
    "CalculatedEcho": (4, "reuses the probe in another equation"),
}


def isolation(native, out):
    """Single is admitted with the true M and K; every reuse of the probe is refused."""
    u, m, k = 1.0, 2.0, 3.0
    system = load(out, "Single", ("u", "m", "k"))
    q, v = system.states
    reduction = system.mechanical_reduction((q,), (v,), {"u": "drive.flange"})
    mass, stiffness = (sp.Symbol(n, real=True) for n in ("m", "k"))
    assert reduction.mass == sp.Matrix([[mass]]) and reduction.stiffness({q: 0, v: 0}) == sp.Matrix([[stiffness]])
    run = native.run("Single-witness", model="Single", observables=("body.s", "body.a"))
    exact = u / k * (1 - np.cos(np.sqrt(k / m) * run.time))
    error = float(np.max(np.abs(run.data["body.s"] - exact)))
    assert error < 1e-7 and abs(run.data["body.a"][0] - u / m) < 1e-9, error
    print(f"Single: admitted, M = {reduction.mass}, K = {reduction.stiffness({q: 0, v: 0})}; "
          f"native x(t) vs u/k(1-cos(sqrt(k/m)t)) max error {error:.3g} m", flush=True)
    for name, (multiplicity, reason) in ISOLATION.items():
        system = load(out, name, ("u", "m", "k"))
        assert "u" not in system.effort_sources and reason in system.effort_refusals["u"], name
        states = {s.name: s for s in system.states}
        q, v = (tuple(s for n, s in states.items() if n.endswith(suffix)) for suffix in (".s", ".v"))
        try:
            system.mechanical_reduction(q[:1], v[:1], {"u": "drive.flange"})
        except SymbolicRefusal as exc:
            assert len(q) > 1 or reason in str(exc), (name, exc)
        else:
            raise AssertionError(f"{name}: probe reuse admitted")
        run = native.run(f"{name}-witness", model=name, observables=("body.a",))
        assert abs(run.data["body.a"][0] - float(multiplicity) * u / m) < 1e-9, (name, run.data["body.a"][0])
        print(f"{name}: refused ({reason}); native release acceleration {run.data['body.a'][0]:.6g} "
              f"= {multiplicity} u/m", flush=True)
    system = load(out, "ScaledCartPendulum", CASES["CartPendulum"][0])
    states = {s.name: s for s in system.states}
    order = [states[n] for n in MECHANICAL["CartPendulum"]]
    try:
        system.mechanical_reduction(order[::2], order[1::2], PROBES["CartPendulum"])
    except SymbolicRefusal as exc:
        assert "driveExtra.tau = drive.tau_constant" in str(exc), exc
        print(f"ScaledCartPendulum: refused ({exc})", flush=True)
    else:
        raise AssertionError("ScaledCartPendulum: probe reuse admitted")


def refuse(out, name, match, params=()):
    try:
        load(out, name, params)
    except SymbolicRefusal as exc:
        if match not in str(exc):
            raise
        print(f"{name}: {exc}", flush=True)
    else:
        raise AssertionError(f"{name}: expected refusal")


def refuse_probe(system, q, v, efforts, label):
    try:
        system.mechanical_reduction(q, v, efforts)
    except SymbolicRefusal as exc:
        assert "velocity is not identically" in str(exc), (label, exc)
        print(f"{label}: {exc}", flush=True)
    else:
        raise AssertionError(f"{label}: expected probe refusal")


def main():
    out = Path(tempfile.mkdtemp(prefix="sym-"))
    print(out, flush=True)
    names = [*CASES, "Folded", "GearProbe", "ReversedProbe"]
    models = ([(f"SymbolicCases.{name}", name) for name in names] + [("RopeRest", "RopeRest")]
              + [(f"EffortIsolation.{name}", name) for name in ("Single", *ISOLATION, "ScaledCartPendulum")])
    # The flattened models (same session, same sources) qualify effort-probe isolation.
    flat = [f'writeFile("{name}.flat.mo", instantiateModel({cls}));' for cls, name in models]
    native = build_models(models, [HERE / "SymbolicCases.mo", HERE / "EffortIsolation.mo",
                                   REPO / "experiments/m3-native-analysis/RopeRest.mo"],
                          out=out, stop=2, intervals=400,
                          extra_mos=['setCommandLineOptions("-d=infoXmlOperations");', *flat])
    isolation(native, out)
    for param in ("selected", "finalMass", "structural"):
        refuse(out, "Folded", f"Requested parameter '{param}' was folded", (param,))
    refuse(out, "CartPendulum", "not an independent Real parameter", ("slide.e[1]",))
    refuse(out, "RopeRest", "Event indicators")
    rope_info = json.loads((out / "RopeRest_info.json").read_text(encoding="utf8"))
    rope_regular = [eq for eq in rope_info["equations"] if eq.get("section") == "regular"]
    indicators = ET.parse(out / "RopeRest_init.xml").getroot().get("numberOfEventIndicators")
    switches = [eq["defines"] for eq in rope_regular if eq["tag"] == "when"]
    blocks = [(eq["display"], sorted(eq["defines"])) for eq in rope_regular if eq["tag"] == "tornsystem"]
    print(f"RopeRest export: {indicators} event indicators, switches {switches}, blocks {blocks}", flush=True)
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
        system = load(out, name, params)
        validate(native, name, system, params, points)
        if name == "DoublePendulum":
            by_name = {s.name: s for s in system.states}
            states = tuple(by_name[key] for key in MECHANICAL[name])
            refuse_probe(system, states[::2], states[1::2],
                         dict(reversed(tuple(PROBES[name].items()))), "Non-conjugate flange")
    for name, ratio in (("GearProbe", 2), ("ReversedProbe", -1)):
        system = load(out, name, ("effort",))
        q, v = system.states
        refuse_probe(system, (q,), (v,), {"effort": "drive.flange"}, name)
        run = native.run(name + "-witness", model=name, observables=("drive.w", v.name))
        assert np.max(np.abs(run.data[v.name])) > .1
        np.testing.assert_allclose(run.data["drive.w"], ratio * run.data[v.name], rtol=1e-12, atol=1e-12)


if __name__ == "__main__":
    main()
