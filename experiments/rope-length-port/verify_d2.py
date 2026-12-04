"""D2: pendulum onto a perfectly inelastic smooth floor, slack slide, re-tension, rise.

Exact chain: taut swing -> projection 1 over (string, floor): the floor
arrests and the string must slacken -> slack slide on the floor -> projection
2: the string re-tensions and lifts the bob off the floor -> taut rise to the
next rest. Each declared active set is cross-checked with mech_sb. The
compliant single run (ElastoGap on string and floor) is judged only on the
next rest height and time under stiffness refinement.

Usage: python verify_d2.py [out_dir]   (SOLLAB_OMHOME selects the runtime)
"""
import sys
import tempfile
from pathlib import Path

import numpy as np

from verify_d1 import close, solve_constraint_activation_impulse
from event_balance import Body, check_event_balance
from native_run import build_models
from sollab_analysis import open_model, operating_point, phase_transfer
from unilateral_impact import mobility, plastic_projection

HERE = Path(__file__).resolve().parent
MO = HERE / "RopePort.mo"
M, G, H, L = 1.0, 9.81, 1.0, 2.0
TOL = dict(velocity_tol=1e-8, impulse_tol=1e-8)


def exact():
    c = H / L                                  # cos of the string angle from the vertical at the floor
    s = np.sqrt(1 - c**2)
    v = np.sqrt(2 * G * H)
    x_hit = L * s
    v_in = v * np.array([-c, -s])              # tangent to the circle, moving down and inwards
    vx = v_in[0]                               # the floor keeps the horizontal component
    n2 = np.array([-x_hit, -H]) / L            # unit string direction pivot -> bob at re-tension
    a_rope = -n2                               # slack-rate row
    j2 = -(a_rope @ np.array([vx, 0]))
    v_out = np.array([vx, 0]) + j2 * a_rope
    return dict(x_hit=x_hit, v_in=v_in, vx=vx, t_slide=2 * x_hit / abs(vx), j1=-v_in[1], j2=j2,
                v_out=v_out, rest=v_out @ v_out / (2 * G), dK1=-0.5 * v_in[1]**2, dK2=-0.5 * j2**2)


def project(out, tag, pre, ref_W, ref_u):
    with open_model("RopePort.D2Probe", [MO], out / f"probe-{tag}") as model:
        op = operating_point(model, dict(x0=pre["x"], y0=pre["y"], vx0=pre["vx"], vy0=pre["vy"]),
                             observables=("gRope", "gFloor", "rope.slack"), tension_free=("rope",))
    W, u = mobility(op, ["fRope", "fFloor"], ["gRope", "gFloor"], feedthrough_tol=1e-12)
    close(f"{tag} mobility W", W, ref_W, 1e-9)
    close(f"{tag} incoming gap rates", u, ref_u, 1e-6)
    proj = plastic_projection(W, u, labels=["string", "floor"], **TOL)
    x = op.x0 + op.B[:, [op.inputs.index("fRope"), op.inputs.index("fFloor")]] @ proj.J
    v = np.array([x[op.states.index("railX.v")], x[op.states.index("railY.v")]])
    return proj, v


def exact_chain(out, ref):
    print("Exact chain")
    nb = build_models(["RopePort.D2Swing", "RopePort.D2Slide"], [MO], out=out / "chain", stop=3.0, intervals=6000)
    obs = ("railX.s", "railY.s", "railX.v", "railY.v", "rope.T", "rope.slack")
    swing = nb.run("swing", model="RopePort.D2Swing", event="floor contact", observables=obs)
    pre = {k: swing.data[f"rail{k[-1].upper()}.{'s' if len(k) == 1 else 'v'}"][-1] for k in ("x", "y", "vx", "vy")}
    close("floor contact point", [pre["x"], pre["y"]], [ref["x_hit"], 0], 1e-6)
    close("incoming velocity", [pre["vx"], pre["vy"]], ref["v_in"], 1e-6)
    assert np.min(swing.data["rope.T"]) >= -1e-6, "swing carried compression"

    c = H / L
    s = np.sqrt(1 - c**2)
    p1, v1 = project(out, "impact", pre, [[1, s * 0 + c], [c, 1]], [0, ref["v_in"][1]])
    assert p1.active == ["floor"] and p1.released == ["string"] and not p1.undecided, p1
    close("floor impulse", p1.J, [0, ref["j1"]], 1e-6)
    oracle1 = solve_constraint_activation_impulse(np.eye(2), [[0, 1]], [pre["vx"], pre["vy"]])
    close("impact velocities vs mech_sb (declared floor row)", v1, oracle1.post_velocity, 1e-6)
    check_event_balance([Body(M, (pre["x"], 0), (pre["vx"], pre["vy"]), 0, 0)],
                        [Body(M, (pre["x"], 0), tuple(v1), 0, 0)],
                        tolerances=dict(linear=1e-6, kinetic=1e-5),
                        impulses=[((pre["x"], 0), (0, p1.J[1]))], energy_transfers={"plastic floor": p1.delta_k})
    close("impact energy loss", p1.delta_k, ref["dK1"], 1e-5)

    def slide(**params):
        slide.result = nb.run("slide", model="RopePort.D2Slide", params=params, event="string re-tension",
                              observables=obs + ("railY.flange_a.f",))
        return slide.result.data

    data = phase_transfer(slide, dict(x0=("railX.s", pre["x"]), vx0=("railX.v", v1[0])), atol=1e-9)
    close("slide duration", slide.result.stop_time, ref["t_slide"], 1e-6)
    inner = (slide.result.time > 0) & (slide.result.time < slide.result.stop_time)
    assert np.max(np.abs(data["rope.T"])) <= 1e-9 and np.min(data["rope.slack"][inner]) > 0, "slide not slack"
    close("floor reaction while sliding", data["railY.flange_a.f"], M * G, 1e-9)
    pre2 = dict(x=data["railX.s"][-1], y=0.0, vx=data["railX.v"][-1], vy=0.0)

    a = np.array([-pre2["x"], H]) / L          # slack-rate row at the re-tension point
    p2, v2 = project(out, "re-tension", pre2, [[1, a[1]], [a[1], 1]], [a[0] * pre2["vx"], 0])
    assert p2.active == ["string"] and p2.released == ["floor"] and not p2.undecided, p2
    close("string impulse", p2.J, [ref["j2"], 0], 1e-6)
    oracle2 = solve_constraint_activation_impulse(np.eye(2), [list(a)], [pre2["vx"], 0])
    close("re-tension velocities vs mech_sb (declared string row)", v2, oracle2.post_velocity, 1e-6)
    close("re-tension velocities", v2, ref["v_out"], 1e-6)
    close("re-tension energy loss", p2.delta_k, ref["dK2"], 1e-5)

    def rise(**params):
        rise.result = nb.run("rise", model="RopePort.D2Swing", params=dict(params, stopAtApex=True),
                             event="next rest", observables=obs)
        return rise.result.data

    up = phase_transfer(rise, dict(y0=("railY.s", 0.0), vy0=("railY.v", v2[1]), x0=("railX.s", pre2["x"])),
                        atol=1e-7)
    close("rise starts on the projected horizontal velocity", up["railX.v"][0], v2[0], 1e-6)
    assert np.min(up["rope.T"]) > 0, "string slackened during the rise"
    close("next rest height", np.max(up["railY.s"]), ref["rest"], 1e-6)
    return dict(p1=p1, p2=p2)


def compliant(out, ref):
    print("Compliant single run (named observable: next rest height after re-tension, and its time)")
    nb = build_models("RopePort.D2Compliant", [MO], out=out / "compliant", stop=3.0, intervals=30000)
    t_hit = None
    rows = []
    for c in (1e6, 1e7, 1e8):
        run = nb.run(f"c{c:.0e}", params=dict(c_rope=c, c_floor=c),
                     observables=("railX.s", "railY.s", "railY.v", "rope.slack", "E_store", "E_lost"))
        t, y, slack = run.time, run.data["railY.s"], run.data["rope.slack"]
        taut_again = np.nonzero((slack < 0) & (t > 0.8))[0]
        assert taut_again.size, "string never re-tensioned"
        after = t >= t[taut_again[0]] + 0.05
        i = np.nonzero(after)[0][np.argmax(y[after])]
        energy = float(np.max(np.abs(run.data["E_store"] + run.data["E_lost"]
                                     - run.data["E_store"][0] - run.data["E_lost"][0])))
        rows.append((c, y[i], t[i], t[taut_again[0]], energy))
        print(f"  c={c:.0e}: re-tension at {t[taut_again[0]]:.5f} s, next rest {y[i]:.6f} m at {t[i]:.5f} s, "
              f"|dE| {energy:.1e} J")
    err = [abs(r[1] - ref["rest"]) for r in rows]
    print(f"  rest-height errors {['%.2e' % e for e in err]}")
    assert err[2] < 2e-3 and all(r[4] < 1e-4 for r in rows), rows
    return rows


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="rope-port-d2-"))
    out.mkdir(parents=True, exist_ok=True)
    ref = exact()
    print(f"Closed form: x_hit={ref['x_hit']:.9f} m, v_in={ref['v_in']}, slide {ref['t_slide']:.9f} s, "
          f"v_out={ref['v_out']}, next rest {ref['rest']:.9f} m (= H/16 here)")
    exact_chain(out, ref)
    compliant(out, ref)
    print("D2 PASS")


if __name__ == "__main__":
    main()
