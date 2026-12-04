"""D1: routed Atwood pair with a slack loop; the floor must release at capture.

Exact chain: slack fall -> frozen-pose plastic projection over (rope, floor)
-> taut lift, checked against closed forms and mech_sb's activation-impulse
oracle for the declared active set. Compliant single run: ElastoGap on the
rope length port and the floor, judged only on named observables (m2 apex
height and time; m2 trajectory in a stated window) under refinement.

Usage: python verify_d1.py [out_dir]   (SOLLAB_OMHOME selects the runtime)
"""
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from event_balance import Body, check_event_balance  # noqa: E402
from native_run import build_models  # noqa: E402
from sollab_analysis import open_model, operating_point, phase_transfer  # noqa: E402
from unilateral_impact import mobility, plastic_projection  # noqa: E402

MECHSB = Path(os.environ.get("SOLLAB_MECHSB", r"C:\Users\samee\Documents\physics_sandbox")) / "src"
sys.path.insert(0, str(MECHSB))
from physics_sandbox.impact import solve_constraint_activation_impulse  # noqa: E402

M1, M2, G, H, YP, R = 1.0, 2.0, 9.81, 1.0, 3.0, 0.2
MO = HERE / "RopePort.mo"


def close(label, got, want, atol):
    got, want = np.asarray(got, float), np.asarray(want, float)
    err = float(np.max(np.abs(got - want)))
    assert err <= atol, f"{label}: got {np.ravel(got)[:4]}, want {np.ravel(want)[:4]}, err {err:.3g} > {atol:.3g}"
    print(f"  {label}: err {err:.2e} (<= {atol:.0e})")
    return err


def exact():
    v = np.sqrt(2 * G * H)
    m_eff = M1 * M2 / (M1 + M2)
    return dict(t_c=np.sqrt(2 * H / G), v_hit=v, J=m_eff * v, v_post=v * M1 / (M1 + M2),
                dK=-0.5 * m_eff * v**2, apex=(v * M1 / (M1 + M2))**2 / (2 * G * (M2 - M1) / (M1 + M2)),
                a=G * (M2 - M1) / (M1 + M2), T_after=2 * M1 * M2 * G / (M1 + M2))


def exact_chain(out, ref):
    print("Exact chain")
    nb = build_models(["RopePort.D1Fall", "RopePort.D1Lift"], [MO], out=out / "chain", stop=1.2, intervals=2400)
    fall = nb.run("fall", model="RopePort.D1Fall", event="rope capture",
                  observables=("rail1.s", "rail1.v", "rope.slack", "rope.T", "rail2.flange_a.f"))
    pre = {k: v[-1] for k, v in fall.data.items()}
    close("capture time", fall.stop_time, ref["t_c"], 1e-7)
    close("incoming m1 velocity", pre["rail1.v"], -ref["v_hit"], 1e-6)
    assert np.max(np.abs(fall.data["rope.T"])) <= 1e-9, "slack phase carried tension"
    # The bilateral floor holds m2: the joint flange carries rail2.flange_a.f = +m2*g
    close("floor reaction while slack", fall.data["rail2.flange_a.f"], M2 * G, 1e-9)

    with open_model("RopePort.D1Probe", [MO], out / "probe") as model:
        op = operating_point(model, dict(y1_0=pre["rail1.s"], v1_0=pre["rail1.v"]),
                             observables=("gRope", "gFloor", "rope.slack"), tension_free=("rope",))
    W, u_minus = mobility(op, ["fRope", "fFloor"], ["gRope", "gFloor"], feedthrough_tol=1e-12)
    close("mobility W", W, [[1/M1 + 1/M2, 1/M2], [1/M2, 1/M2]], 1e-9)
    close("incoming gap rates", u_minus, [-ref["v_hit"], 0], 1e-6)
    close("probe slack at the frozen pose", op.row["rope.slack"], 0, 1e-6)
    proj = plastic_projection(W, u_minus, velocity_tol=1e-8, impulse_tol=1e-8, labels=["rope", "floor"])
    assert proj.active == ["rope"] and proj.released == ["floor"] and not proj.undecided, proj
    close("rope impulse", proj.J, [ref["J"], 0], 1e-6)
    close("port energy change", proj.delta_k, ref["dK"], 1e-5)
    x_plus = op.x0 + op.B[:, [op.inputs.index("fRope"), op.inputs.index("fFloor")]] @ proj.J
    post_v = np.array([x_plus[op.states.index("rail1.v")], x_plus[op.states.index("rail2.v")]])
    oracle = solve_constraint_activation_impulse([[M1, 0], [0, M2]], [[1, 1]], [pre["rail1.v"], 0])
    close("post velocities vs mech_sb (declared rope row)", post_v, oracle.post_velocity, 1e-6)
    close("rope impulse vs mech_sb multiplier", proj.J[0], oracle.multipliers[0], 1e-6)

    def lift(**params):
        run = nb.run("lift", model="RopePort.D1Lift", params=params, event="m2 landing",
                     observables=("rail1.s", "rail1.v", "rail2.s", "rail2.v", "rope.T"))
        lift.result = run
        return run.data

    data = phase_transfer(lift, dict(y1_0=("rail1.s", pre["rail1.s"]), v1_0=("rail1.v", post_v[0]),
                                     y2_0=("rail2.s", 0.0), v2_0=("rail2.v", post_v[1])), atol=1e-9)
    t_after = lift.result.time
    close("taut tension after capture", data["rope.T"], ref["T_after"], 1e-6)
    close("m2 apex", np.max(data["rail2.s"]), ref["apex"], 1e-6)
    close("m2 landing time after capture", lift.result.stop_time, 2 * ref["v_post"] / ref["a"], 1e-6)
    assert np.all(t_after >= 0)

    before = [Body(M1, (-R, pre["rail1.s"]), (0, pre["rail1.v"]), 0, 0), Body(M2, (R, 0), (0, 0), 0, 0)]
    after = [Body(M1, (-R, data["rail1.s"][0]), (0, data["rail1.v"][0]), 0, 0),
             Body(M2, (R, data["rail2.s"][0]), (0, data["rail2.v"][0]), 0, 0)]
    J = proj.J[0]
    residuals = check_event_balance(
        before, after, tolerances=dict(linear=1e-6, kinetic=1e-5),
        impulses=[((-R, pre["rail1.s"]), (0, J)), ((R, 0), (0, J)), ((R, 0), (0, proj.J[1]))],
        energy_transfers={"plastic capture": proj.delta_k})
    print(f"  event balance residuals {residuals}")
    return dict(J=J, post=post_v, dK=proj.delta_k, apex=float(np.max(data["rail2.s"])))


def compliant(out, ref):
    print("Compliant single run (named observables: m2 apex height/time; m2 path on [t_c+0.03, t_c+0.85] s)")
    nb = build_models("RopePort.D1Compliant", [MO], out=out / "compliant", stop=1.2, intervals=12000)
    t_apex_exact = ref["t_c"] + ref["v_post"] / ref["a"]
    rows = []
    for c in (1e6, 1e7, 1e8):
        run = nb.run(f"c{c:.0e}", params=dict(c_rope=c, c_floor=c),
                     observables=("rail2.s", "rail2.v", "rope.slack", "rope.T", "E_store", "E_lost",
                                  "ropeLaw.d", "floorLaw.d", "rope.totalPower", "rope.L_rate"))
        peak = float(np.max(np.abs(run.data["rope.T"] * run.data["rope.L_rate"])))
        close(f"  rope power including the length port closes (peak T*L_rate {peak:.1e} W)",
              run.data["rope.totalPower"], 0, 1e-9 * max(1.0, peak))
        close(f"  dependent dampers follow c={c:.0e}",
              [run.data["ropeLaw.d"][0], run.data["floorLaw.d"][0]],
              [50 * np.sqrt(c * M1 * M2 / (M1 + M2)), 50 * np.sqrt(c * M2)], 1e-6 * np.sqrt(c))
        t, y2, v2 = run.time, run.data["rail2.s"], run.data["rail2.v"]
        window = (t >= ref["t_c"] + 0.03) & (t <= ref["t_c"] + 0.85)
        tau = t[window] - ref["t_c"]
        y_exact = ref["v_post"] * tau - 0.5 * ref["a"] * tau**2
        path_err = float(np.max(np.abs(y2[window] - y_exact)))
        i = int(np.argmax(y2))
        reslack = bool(np.any(run.data["rope.slack"][window] > 1e-9))
        energy = float(np.max(np.abs(run.data["E_store"] + run.data["E_lost"]
                                     - run.data["E_store"][0] - run.data["E_lost"][0])))
        rows.append((c, y2[i], t[i], path_err, reslack, energy, -np.min(run.data["rope.slack"])))
        print(f"  c={c:.0e}: apex {y2[i]:.7f} m at {t[i]:.5f} s, path err {path_err:.2e} m, "
              f"re-slack {reslack}, |dE| {energy:.1e} J, max stretch {rows[-1][-1]*1e3:.3f} mm")
    # The apex height sits within ~1e-6 m at every stiffness (static stretch and floor preload offsets
    # dominate), so convergence is judged on the m2 path in the stated window, which must fall with c.
    path_err = [r[3] for r in rows]
    assert path_err[2] < path_err[1] < path_err[0], f"path error does not fall with stiffness: {path_err}"
    assert all(abs(r[1] - ref["apex"]) < 5e-6 and abs(r[2] - t_apex_exact) < 2e-4 for r in rows), rows
    assert path_err[2] < 5e-6, path_err
    assert all(r[5] < 1e-4 for r in rows), "compliant energy balance did not close"
    return rows


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="rope-port-d1-"))
    out.mkdir(parents=True, exist_ok=True)
    ref = exact()
    print(f"Closed form: t_c={ref['t_c']:.9f} s, v={ref['v_hit']:.9f} m/s, J={ref['J']:.9f} N s, "
          f"v_post={ref['v_post']:.9f} m/s, apex={ref['apex']:.9f} m, dK={ref['dK']:.9f} J")
    exact_chain(out, ref)
    compliant(out, ref)
    print("D1 PASS")


if __name__ == "__main__":
    main()
