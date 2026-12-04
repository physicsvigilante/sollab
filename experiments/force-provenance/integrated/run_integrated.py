"""Run the bounded configuration experiment into a fresh evidence directory."""
import json
from pathlib import Path
import sys
import traceback

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import attribute
import composite
import regime_audit
import symbolic_rope
from followup_native import REPO, REGIME_SOURCES, ROPE_SOURCES, export, output_directory, setup
from native_symbolic import extract
from native_toolchain import load_mat, require_effective_overrides
from verify import result

CASES = {
    "Base": "Coupled", "Retuned": "Coupled", "Sprung": "Sprung",
    "NoPendulum": "NoPendulum", "Pushed": "Pushed", "Shifted": "Shifted", "Smooth": "Smooth",
}
OVERRIDES = "cartMass=4.6,riderMass=1.8,k=44,muStatic=0.15,muKinetic=0.12,hangingMass=0.7"
PINS = REGIME_SOURCES | ROPE_SOURCES


def native(out, stop, mathml=False):
    commands = setup([REPO / "experiments/investigation-spring-rider/SpringRider.mo",
                      HERE / "IntegratedCases.mo"], PINS)
    for name, model in CASES.items():
        cls = "IntegratedCases." + model
        flags = "" if name == "Base" else "-override=" + OVERRIDES
        commands += [f'writeFile("{name}.instance.json",getModelInstance({cls}));']
        if mathml:
            commands += [f'dumpXMLDAE({cls},"flat",addMathMLCode=true,fileNamePrefix="{name}_mathml");']
        commands += [
            f'simulate({cls},stopTime={stop},numberOfIntervals={round(stop*2000)},'
            f'tolerance=1e-11,fileNamePrefix="{name}",simflags="{flags}");',
            "getErrorString();",
        ]
    export(out, commands, PINS, CASES)
    for name in CASES:
        if name != "Base":
            require_effective_overrides(out / f"{name}_res.mat", OVERRIDES)
            # Verify the inherited component bindings also saw the runtime overrides.
            require_effective_overrides(out / f"{name}_res.mat",
                "cart.m=4.6,rider.m=1.8,spring.c_x=44,riderGuide.mu_s=0.15,"
                "riderGuide.mu_k=0.12,hanging.m=0.7")


def capture(call):
    try:
        return {"result": call()}
    except Exception as exc:
        frame = traceback.extract_tb(exc.__traceback__)[-1]
        return {"exception": type(exc).__name__, "message": str(exc),
                "site": f"{Path(frame.filename).name}:{frame.lineno} {frame.line}"}


def admissibility(name):
    _, get = result(name, symbolic_rope.OUT)
    normal, tension = get("riderNormal"), get("rope.T")
    leg = min(np.min(get(f"rope.L_seg[{i}]")) for i in (1, 2)) - get("rope.minLegLength")[0]
    wrap = get("rope.wrap[1]")
    wrap_margin = np.min(np.minimum(wrap, 2*np.pi-wrap)) - get("rope.minWrap")[0]
    margins = [np.min(normal-get("riderGuide.normalTol")), np.min(tension), leg, wrap_margin]
    assert np.all(np.isfinite(margins)) and min(margins) > 0
    assert not np.any(get("riderGuide.refusedLiftOff"))
    return dict(zip(("normal_above_limit", "tension", "leg_above_limit", "wrap_above_limit"), margins))


def independent(name):
    """Reconstruct the polar rope and solve the reduced launch equations."""
    _, get = result(name, symbolic_rope.OUT)

    def initial(key):
        return float(get(key)[0])

    x = get("extension")
    dx = 2.5-x
    dy, radius = initial("pulleyY"), 0.25
    distance2 = dx*dx+dy*dy
    leg = np.sqrt(distance2-radius*radius)
    angle = np.arctan2(dy, dx)+np.arcsin(radius/np.sqrt(distance2))
    # Clockwise arc from the incoming tangent to the always-vertical outgoing one.
    incoming_length = leg+radius*(np.pi/2+angle)
    y = get("hangingGuide.s")
    length = incoming_length+initial("pulleyY")+1.6+y
    q = np.cos(angle)
    q_prime = -np.sin(angle)*(dy+radius*dx/leg)/distance2
    bias = -q_prime*get("cartVelocity")**2
    np.testing.assert_allclose(length, get("rope.L0"), rtol=0, atol=1e-8)
    np.testing.assert_allclose(-q*get("cartVelocity")+get("hangingGuide.v"), 0, atol=1e-8)
    np.testing.assert_allclose(-q*get("cartAcceleration")+get("hangingGuide.a")+bias, 0, atol=1e-7)

    m, M = initial("riderMass"), initial("cartMass")
    h, g = initial("hangingMass"), initial("g")
    M += h*q[0]**2
    rhs = -initial("k")*x[0]+h*g*q[0]
    if name in ("Pushed", "Shifted", "Smooth"):
        rhs += initial("pushForce")
    if name in ("Base", "Retuned", "Sprung"):
        bob, arm, phi = initial("bobMass"), initial("arm"), 0.35
        coupling = bob*arm*np.cos(phi)
        inertia = bob*arm**2
        torque = -bob*g*arm*np.sin(phi)
        if name == "Sprung":
            torque -= initial("hingeStiffness")*phi
        M += bob-coupling**2/inertia
        rhs -= coupling*torque/inertia

    stick_force = m*rhs/(M+m)
    reserve = initial("muStatic")*m*g-abs(stick_force)
    if name == "Smooth":
        np.testing.assert_allclose(get("riderFriction", "riderAcceleration"), 0, atol=1e-9)
        friction, branch = 0, "smooth"
    elif reserve >= 0:
        friction, branch = stick_force, "stick"
    else:
        friction, branch = np.sign(rhs)*initial("muKinetic")*m*g, "slip"
    ax = (rhs-friction)/M
    tension = h*(g-q[0]*ax)
    if name in ("Base", "Retuned", "Sprung"):
        alpha = (torque-coupling*ax)/inertia
        np.testing.assert_allclose(alpha, initial("hinge.z"), atol=1e-7)
    if name == "Sprung":
        np.testing.assert_allclose(get("hingeSpring.tau"),
                                   initial("hingeStiffness")*get("hinge.phi"), atol=1e-9)
    normal_error = np.max(abs(get("riderNormal")-m*g))
    predicted = [ax, friction/m, friction, tension]
    actual = [initial(key) for key in ("cartAcceleration", "riderAcceleration",
                                      "riderFriction", "rope.T")]
    np.testing.assert_allclose(predicted, actual, rtol=0, atol=1e-7)
    assert normal_error < 1e-9
    return {
        "D": 1.0, "normal_error": normal_error, "launch": branch,
        "static_reserve": reserve if name != "Smooth" else None,
        "release_cart_acceleration": ax, "release_tension": tension,
        "release_max_error": np.max(np.abs(np.subtract(predicted, actual))),
        "polar_length_error": np.max(abs(length-get("rope.L0"))),
        "release_J": [-q[0], 1.0], "max_abs_bias": np.max(abs(bias)),
    }


def main():
    out = output_directory()
    if out.exists() and any(out.iterdir()):
        raise ValueError(f"Use an empty evidence directory: {out}")
    native(out / "cuts", 2, mathml=True)
    native(out / "regimes", 3.1)
    symbolic_rope.OUT = out / "cuts"
    regime_audit.OUT = out / "regimes"
    for name in CASES:
        model = json.loads((symbolic_rope.OUT / f"{name}.instance.json").read_bytes())
        checks = {
            "native": admissibility(name),
            "independent": independent(name),
            "attribute": capture(lambda: attribute.attribute(name, model, symbolic_rope.OUT)),
            "composite": capture(lambda: composite.pendulum(
                model, load_mat(symbolic_rope.OUT / f"{name}_res.mat"))),
            "symbolic_rope": capture(lambda: symbolic_rope.run(name, 2)),
            "regime": capture(lambda: regime_audit.audit(name)),
            "native_symbolic": capture(lambda: str(extract(symbolic_rope.OUT / f"{name}_info.json",
                                                            symbolic_rope.OUT / f"{name}_init.xml"))),
        }
        print(name, json.dumps(checks), flush=True)


if __name__ == "__main__":
    main()
