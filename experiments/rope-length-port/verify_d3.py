"""D3: two equal particles joined by a string on a table; one is launched upward.

Exact chain: slack rise -> projection over (string, table under B): the
string captures and B leaves the table -> taut coast at zero tension (a
persistent attachment at zero multiplier, carried by allowZeroTension) ->
B lands: projection keeps the table and the string slackens -> A falls slack
and lands. The compliant run is the residual-restitution control: ElastoGap
at a fixed damping ratio beta keeps a restitution e ~ 1/(sqrt(2) beta) under
stiffness refinement; at beta = 50 the rebound leaves the string slack during
the coast, so its A landing speed is reported against the exact answer, not
certified (the error scales with 1/beta, not with 1/c).

Usage: python verify_d3.py [out_dir]   (SOLLAB_OMHOME selects the runtime)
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
MA = MB = 1.0
G, L, DELTA = 9.81, 1.0, 0.02
V0 = np.sqrt(10 * G * L)
TOL = dict(velocity_tol=1e-8, impulse_tol=1e-8)


def exact():
    yc = np.sqrt(L**2 - DELTA**2)          # A's height when the string takes up its slack
    c = yc / L
    v1 = np.sqrt(V0**2 - 2 * G * yc)
    v2 = v1 * MA / (MA + MB)                # vertical rails: equal masses share A's speed
    land = np.sqrt(v2**2 + 2 * G * yc)
    return dict(yc=yc, c=c, v1=v1, v2=v2, t_rise=(V0 - v1) / G, t_coast=2 * v2 / G, land=land,
                land_textbook=np.sqrt(4 * G * L))


def probe(out, tag, params, ref_W, ref_u):
    with open_model("RopePort.D3Probe", [MO], out / f"probe-{tag}") as model:
        op = operating_point(model, params, observables=("gRope", "gTable", "rope.slack"), tension_free=("rope",))
    W, u = mobility(op, ["fRope", "fTable"], ["gRope", "gTable"], feedthrough_tol=1e-12)
    close(f"{tag} mobility W", W, ref_W, 1e-9)
    close(f"{tag} incoming gap rates", u, ref_u, 1e-6)
    proj = plastic_projection(W, u, labels=["string", "table"], **TOL)
    x = op.x0 + op.B[:, [op.inputs.index("fRope"), op.inputs.index("fTable")]] @ proj.J
    return proj, np.array([x[op.states.index("railA.v")], x[op.states.index("railB.v")]])


def exact_chain(out, ref):
    print("Exact chain")
    nb = build_models(["RopePort.D3Free", "RopePort.D3Coast"], [MO], out=out / "chain", stop=3.0, intervals=6000)
    obs = ("railA.s", "railA.v", "rope.T", "rope.slack")
    rise = nb.run("rise", model="RopePort.D3Free", event="string capture", observables=obs)
    yA, vA = rise.data["railA.s"][-1], rise.data["railA.v"][-1]
    close("capture height and speed", [yA, vA], [ref["yc"], ref["v1"]], 1e-6)
    c = ref["c"]
    W = [[c**2 * (1/MA + 1/MB), c / MB], [c / MB, 1 / MB]]
    p1, v_cap = probe(out, "capture", dict(yA0=yA, vA0=vA, yB0=0.0, vB0=0.0), W, [-c * vA, 0])
    assert p1.active == ["string"] and p1.released == ["table"] and not p1.undecided, p1
    oracle = solve_constraint_activation_impulse([[MA, 0], [0, MB]], [[-c, c]], [vA, 0])
    close("capture velocities vs mech_sb (declared string row)", v_cap, oracle.post_velocity, 1e-6)
    close("common speed after capture", v_cap, [ref["v2"], ref["v2"]], 1e-6)
    check_event_balance([Body(MA, (-DELTA/2, yA), (0, vA), 0, 0), Body(MB, (DELTA/2, 0), (0, 0), 0, 0)],
                        [Body(MA, (-DELTA/2, yA), (0, v_cap[0]), 0, 0), Body(MB, (DELTA/2, 0), (0, v_cap[1]), 0, 0)],
                        tolerances=dict(kinetic=1e-5), energy_transfers={"plastic capture": p1.delta_k})

    def coast(**params):
        coast.result = nb.run("coast", model="RopePort.D3Coast", params=params, event="B landing",
                              observables=obs + ("railB.s", "railB.v"))
        return coast.result.data

    data = phase_transfer(coast, dict(yB0=("railB.s", 0.0), vB0=("railB.v", v_cap[1]), yA0=("railA.s", yA)),
                          atol=1e-7)
    close("A follows at the common speed (string-determined start)", data["railA.v"][0], v_cap[0], 1e-6)
    close("zero-tension coast", data["rope.T"], 0, 1e-6)
    close("coast duration", coast.result.stop_time, ref["t_coast"], 1e-6)
    pre = dict(yA=data["railA.s"][-1], vA=data["railA.v"][-1], vB=data["railB.v"][-1])
    p2, v_land = probe(out, "B landing", dict(yA0=pre["yA"], vA0=pre["vA"], yB0=0.0, vB0=pre["vB"]),
                       W, [-c * (pre["vA"] - pre["vB"]), pre["vB"]])
    assert p2.active == ["table"] and p2.released == ["string"] and not p2.undecided, p2
    close("A keeps falling, B stops", v_land, [pre["vA"], 0], 1e-6)

    def fall(**params):
        fall.result = nb.run("fall", model="RopePort.D3Free", params=dict(params, stopAtCapture=False),
                             event="A landing", observables=obs)
        return fall.result.data

    last = phase_transfer(fall, dict(yA0=("railA.s", pre["yA"]), vA0=("railA.v", v_land[0])), atol=1e-9)
    land = -last["railA.v"][-1]
    close("A landing speed", land, ref["land"], 1e-6)

    # Last event: A lands while B rests on the table and the string is slack. Rows (table A, table B):
    # W = I and both {A} and {A, B} give the same jump, so table B must be reported undecided and is
    # settled by B's free normal acceleration (-g < 0: B stays on the table).
    with open_model("RopePort.D3LandProbe", [MO], out / "probe-A-landing") as model:
        op = operating_point(model, dict(yA0=0.0, vA0=-land, yB0=0.0, vB0=0.0),
                             observables=("gTableA", "gTableB", "aFreeB"), tension_free=("rope",))
    W3, u3 = mobility(op, ["fTableA", "fTableB"], ["gTableA", "gTableB"], feedthrough_tol=1e-12)
    close("A landing mobility W", W3, np.eye(2) / MA, 1e-9)
    p3 = plastic_projection(W3, u3, labels=["table A", "table B"], **TOL)
    assert p3.active == ["table A"] and p3.undecided == ["table B"] and p3.identifiable, p3
    assert sorted(map(tuple, p3.supports)) == [("table A",), ("table A", "table B")], p3.supports
    close("B's free normal acceleration settles the undecided row", op.row["aFreeB"], -G, 1e-9)
    print(f"  textbook x = v^2/(g l) = {land**2 / (G * L):.6f} with delta = {DELTA} m (4 for delta -> 0)")
    return land


def compliant(out, ref):
    print("Compliant single run (residual-restitution control at beta = 50: A landing speed reported, not certified)")
    nb = build_models("RopePort.D3Compliant", [MO], out=out / "compliant", stop=3.5, intervals=35000)
    rows = []
    for c in (1e6, 1e7, 1e8):
        run = nb.run(f"c{c:.0e}", params=dict(c=c), observables=("railA.s", "railA.v", "rope.slack"))
        t, y, v = run.time, run.data["railA.s"], run.data["railA.v"]
        cross = np.nonzero((y[:-1] > 0) & (y[1:] <= 0) & (t[:-1] > 0.5))[0]
        assert cross.size, "A never returned to the table"
        i = cross[0]
        land = -(v[i] + (v[i+1] - v[i]) * y[i] / (y[i] - y[i+1]))
        captured = t > ref["t_rise"] + 0.01
        slack_coast = float(np.max(run.data["rope.slack"][captured & (t < ref["t_rise"] + ref["t_coast"] - 0.01)]))
        rows.append((c, land, slack_coast))
        print(f"  c={c:.0e}: A lands at {land:.6f} m/s (exact {ref['land']:.6f}, rel {land/ref['land']-1:+.2e}); "
              f"max slack during the coast {slack_coast*1e3:.3f} mm")
    assert all(r[2] > 0 for r in rows), "expected the near-plastic rebound to leave the string slack"
    return rows


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="rope-port-d3-"))
    out.mkdir(parents=True, exist_ok=True)
    ref = exact()
    print(f"Closed form (delta={DELTA} m): capture at {ref['yc']:.9f} m, v1={ref['v1']:.9f}, v2={ref['v2']:.9f}, "
          f"A lands at {ref['land']:.9f} m/s (textbook delta=0: {ref['land_textbook']:.9f})")
    exact_chain(out, ref)
    compliant(out, ref)
    print("D3 PASS")


if __name__ == "__main__":
    main()
