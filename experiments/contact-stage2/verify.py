"""Stage 2 contact benchmarks: sustained Coulomb friction and rolling via
Sollab contact ports + UnilateralStop1D.fn + MSL Translational.Components.Brake.

Verifies six apparatus covering all Stage 2 requirements:
  1. FlatPointLine: ramp breakaway (warm overrides), stuck unload, flight,
     frictionless impact pulse (law.fn = 0), immediate signed slip on recontact.
  2. SpringOscillator: t = 0 breakaway, slip -> stick -> reverse -> final arrest.
  3. DiskSlipToRoll: CircleLinePort analytic t_roll, v_roll, torque, heat, sustained roll.
  4. RotatingBeamDisk: mech_sb Gate 26 4-case suite (1a capture across Painleve wall,
     1b unique reversal, 1b-amb coexistence documenting Brake's reverse-slip selection,
     1c rotating-face breakaway), all 4 warm-overridden on one binary.
  5. SpringWheelBreakaway: mech_sb Gate 22 transverse breakaway vs grazing tangency.
  6. PainleveRod: regular flank (mu=0.5), jamming loud init failure (mu=2, w0=0),
     and positive-N coexistence (mu=2, initial rod spin w0=6) demonstrating the local-N scope limit.
  7. MovingWedgeRopeSpring: mech_sb 8-second multi-body integration benchmark
     (STICK -> SLIDE_NEGATIVE -> RESTICK x2) across PointLinePort + PlanarRope + Brake.

Usage: python experiments/contact-stage2/verify.py [out_dir]
"""
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models  # noqa: E402

MO = HERE / "ContactStage2.mo"


def close(label, got, want, atol):
    got_a, want_a = np.asarray(got, float), np.asarray(want, float)
    err = float(np.max(np.abs(got_a - want_a)))
    assert err <= atol, f"{label}: got {np.ravel(got_a)[:4]}, want {np.ravel(want_a)[:4]}, err {err:.3g} > {atol:.3g}"
    print(f"  {label}: err {err:.2e} (<= {atol:.0e})")
    return err


def main(out):
    print("Building ContactStage2 models...")
    nb_1s = build_models(
        [
            "ContactStage2.FlatPointLine",
            "ContactStage2.DiskSlipToRoll",
        ],
        [MO], out=out / "s1", stop=1.0, intervals=2000, tol=1e-10,
    )
    nb_short = build_models(
        [
            "ContactStage2.RotatingBeamDisk",
            "ContactStage2.PainleveRod",
        ],
        [MO], out=out / "short", stop=0.45, intervals=900, tol=1e-10,
    )
    nb_mid = build_models(
        [
            "ContactStage2.SpringOscillator",
            "ContactStage2.SpringWheelBreakaway",
        ],
        [MO], out=out / "mid", stop=3.0, intervals=3000, tol=1e-10,
    )
    nb_wedge = build_models(
        ["ContactStage2.MovingWedgeRopeSpring"],
        [MO], out=out / "wedge", stop=8.0, intervals=4000, tol=1e-10,
    )

    # 1. FlatPointLine: warm-override ramp breakaway + stuck unload + flight + recontact
    print("\n1. FlatPointLine (PointLinePort + UnilateralStop1D.fn + MSL Brake)")
    r_ramp = nb_1s.run(
        "flat_ramp", model="ContactStage2.FlatPointLine",
        params=dict(mu_s=0.5, mu_k=0.25, Fx0=0.0, FxSlope=10.0, FySlope=0.0, FyDropTime=10.0),
        observables=("brake.mode", "brake.cgeo", "brake.peak", "Ft", "vt", "ax"),
    )
    i_brk = int(np.nonzero(np.abs(r_ramp.data["vt"]) > 1e-4)[0][0])
    close("ramp warm cgeo", r_ramp.data["brake.cgeo"][0], 0.25, 1e-12)
    close("ramp warm peak", r_ramp.data["brake.peak"][0], 2.0, 1e-12)
    close("ramp breakaway time t_brk", r_ramp.time[i_brk], 0.5 * 9.81 / 10.0, 1e-3)
    close("ramp kinetic acceleration a(1)", r_ramp.data["ax"][-1], 10.0 - 0.25 * 9.81, 1e-9)
    close("ramp kinetic friction Ft(1)", r_ramp.data["Ft"][-1], -0.25 * 9.81, 1e-9)

    # Purely normal unload while stuck (Fx=0): no spurious slip before or after lift-off
    r_u0 = nb_1s.run(
        "flat_unload_fx0", model="ContactStage2.FlatPointLine",
        params=dict(mu_s=0.4, mu_k=0.3, Fx0=0.0, FxSlope=0.0, FySlope=30.0, FyDropTime=10.0),
        observables=("law.mode", "law.N", "Ft", "vt"),
    )
    i_lift0 = int(np.nonzero(r_u0.data["law.mode"] == 0)[0][0])
    close("unload Fx=0 lift-off time", r_u0.time[i_lift0], 9.81 / 30.0, 1e-6)
    close("unload Fx=0 max|vt|", r_u0.data["vt"], 0.0, 1e-12)

    # Stuck unload (Fx=2 N) -> flight -> frictionless pulse (e=0) -> recontact with nonzero slip
    r_ur = nb_1s.run(
        "flat_unload_recontact", model="ContactStage2.FlatPointLine",
        params=dict(mu_s=0.4, mu_k=0.3, Fx0=2.0, FxSlope=0.0, FySlope=30.0, FyDropTime=0.45, e=0.0),
        observables=("law.mode", "law.N", "law.nImpacts", "brake.mode", "Ft", "vt"),
    )
    m = r_ur.data["law.mode"]
    i_lift = int(np.nonzero(m == 0)[0][0])
    i_imp = int(np.nonzero(m == 2)[0][0])
    i_re = int(np.nonzero((np.arange(len(m)) > i_imp) & (m == 1))[0][0])
    close("unload Fx=2 lift-off time", r_ur.time[i_lift], 9.81 / 30.0, 1e-6)
    close("flight max|N|", r_ur.data["law.N"][m == 0], 0.0, 1e-12)
    close("flight max|Ft|", r_ur.data["Ft"][m == 0], 0.0, 1e-12)
    close("pulse (mode==2) max|Ft|", r_ur.data["Ft"][m == 2], 0.0, 1e-12)
    assert int(r_ur.data["law.nImpacts"][-1]) == 1, f"expected 1 impact, got {r_ur.data['law.nImpacts'][-1]}"
    assert float(r_ur.data["vt"][i_re]) > 0.5, "expected nonzero positive slip at recontact"
    assert int(r_ur.data["brake.mode"][i_re]) == 1, f"expected Forward slip immediately on recontact, got {r_ur.data['brake.mode'][i_re]}"
    close("recontact immediate kinetic Ft", r_ur.data["Ft"][i_re], -0.3 * 9.81, 1e-6)

    # 2. SpringOscillator: t = 0 breakaway + reversal + final arrest
    print("\n2. SpringOscillator (t=0 breakaway, reversal, arrest)")
    # Exact: delta = mu_k*g/k = 0.3*9.81/20 = 0.14715. Half-cycles: 1.0 -> -(1 - 2*delta) = -0.7057
    # -> +(1 - 4*delta) = +0.4114 -> -(1 - 6*delta) = -0.1171; |k*x| = 2.342 < mu_s*g = 3.924 => arrest!
    delta = 0.3 * 9.81 / 20.0
    x_want = -(1.0 - 6.0 * delta)
    r_osc = nb_mid.run(
        "spring_osc", model="ContactStage2.SpringOscillator",
        observables=("b.r[1]", "b.v[1]", "brake.mode", "E"),
    )
    close("final arrest position x_end", r_osc.data["b.r[1]"][-1], x_want, 1e-6)
    close("final velocity v_end", r_osc.data["b.v[1]"][-1], 0.0, 1e-10)
    assert int(r_osc.data["brake.mode"][-1]) == 0, "oscillator did not end stuck"
    v = np.asarray(r_osc.data["b.v[1]"])
    signs = np.sign(v[np.abs(v) > 1e-6])
    n_rev = int(np.count_nonzero(np.diff(signs) != 0))
    assert n_rev == 2, f"expected slip-reverse-reverse history (2 velocity sign changes), got {n_rev}"
    print("  slip history: 3 sliding half-cycles (2 reversals) before arrest")
    close("energy + heat closure", r_osc.data["E"] - r_osc.data["E"][0], 0.0, 1e-6)

    # 3. DiskSlipToRoll (CircleLinePort)
    print("\n3. DiskSlipToRoll (CircleLinePort: analytic t_roll, v_roll, torque, heat, roll)")
    r_d = nb_1s.run(
        "disk_roll", model="ContactStage2.DiskSlipToRoll",
        observables=("brake.mode", "disk.v[1]", "disk.w", "vt", "Ft", "tau_disk", "heat", "E"),
    )
    k_inert = 0.25 / (2.0 * 0.5 ** 2)  # 0.5
    t_roll_want = 1.5 / (0.30 * 9.81 * (1.0 + 1.0 / k_inert))
    v_roll_want = 1.5 / (1.0 + k_inert)
    heat_want = 0.5 * 2.0 * 1.5 ** 2 / (1.0 + 1.0 / k_inert)
    i_roll = int(np.nonzero(r_d.data["brake.mode"] == 0)[0][0])
    close("slip-to-roll transition time t_roll", r_d.time[i_roll], t_roll_want, 1e-6)
    close("kinetic friction during slip", r_d.data["Ft"][0], -0.30 * 2.0 * 9.81, 1e-9)
    close("contact torque tau_disk = +R*Ft", r_d.data["tau_disk"][0], 0.5 * (-0.30 * 2.0 * 9.81), 1e-9)
    close("rolling speed v_roll", r_d.data["disk.v[1]"][-1], v_roll_want, 1e-9)
    close("rolling spin w_roll = -v_roll/R", r_d.data["disk.w"][-1], -v_roll_want / 0.5, 1e-9)
    close("post-arrest slip velocity vt", r_d.data["vt"][i_roll:], 0.0, 1e-10)
    close("dissipated heat", r_d.data["heat"][-1], heat_want, 1e-6)
    close("energy + heat closure", r_d.data["E"] - r_d.data["E"][0], 0.0, 1e-6)

    # 4. RotatingBeamDisk (mech_sb Gate 26 4-case suite, all warm-overridden on 1 binary)
    print("\n4. RotatingBeamDisk (CircleLinePort: mech_sb 1a, 1b, 1b-amb, 1c on 1 binary)")
    # 4a. Unique capture across Painleve wall (omega_b=-2, N: 123.32 -> 16.62 N)
    r_1a = nb_short.run(
        "beam_1a", model="ContactStage2.RotatingBeamDisk",
        params=dict(s0=1.0, d0=1.0, wb0=-2.0, vdx0=0.0, wd0=0.0, mu_s=1.0, mu_k=0.75),
        observables=("brake.mode", "law.N", "vt", "heat", "E"),
    )
    bm = r_1a.data["brake.mode"]
    i_cap = int(np.nonzero(np.diff(bm) != 0)[0][0])
    assert int(bm[i_cap]) == -1 and int(bm[i_cap + 1]) == 0
    close("1a capture time", r_1a.time[i_cap + 1], 0.09075775, 1e-5)
    close("1a N before (Painleve wall)", r_1a.data["law.N"][i_cap], 123.319, 0.15)
    close("1a N after capture", r_1a.data["law.N"][i_cap + 1], 16.6206, 2e-2)
    close("1a heat at capture", r_1a.data["heat"][i_cap + 1], 3.45119, 2e-4)
    close("1a energy + heat closure", r_1a.data["E"] - r_1a.data["E"][0], 0.0, 1e-5)

    # 4b. Unique reversal (omega_b=+2, mu_s=1.0, +1 -> -1)
    r_1b = nb_short.run(
        "beam_1b", model="ContactStage2.RotatingBeamDisk",
        params=dict(s0=1.0, d0=1.0, wb0=2.0, vdx0=0.0, wd0=0.0, mu_s=1.0, mu_k=0.75),
        observables=("brake.mode", "law.N", "vt", "heat", "E"),
    )
    bm = r_1b.data["brake.mode"]
    i_rev = int(np.nonzero(np.diff(bm) != 0)[0][0])
    assert int(bm[i_rev]) == 1 and int(bm[i_rev + 1]) == -1
    close("1b reversal time", r_1b.time[i_rev + 1], 0.19120736, 1e-5)
    close("1b N before reversal", r_1b.data["law.N"][i_rev], 0.921, 5e-3)
    close("1b N after reversal", r_1b.data["law.N"][i_rev + 1], 3.291, 5e-3)
    close("1b energy + heat closure", r_1b.data["E"] - r_1b.data["E"][0], 0.0, 1e-5)

    # 4c. Coexistence (omega_b=+2, mu_s=1.2 > 1.1224): both stick (N=9.115) & reverse slip (N=3.291)
    # are physically admissible; MSL Brake's PartialFriction selects the reverse-slip branch (1 -> -1).
    r_amb = nb_short.run(
        "beam_1b_amb", model="ContactStage2.RotatingBeamDisk",
        params=dict(s0=1.0, d0=1.0, wb0=2.0, vdx0=0.0, wd0=0.0, mu_s=1.2, mu_k=0.75),
        observables=("brake.mode", "law.N", "vt", "E"),
    )
    bm = r_amb.data["brake.mode"]
    i_amb = int(np.nonzero(np.diff(bm) != 0)[0][0])
    assert int(bm[i_amb]) == 1 and int(bm[i_amb + 1]) == -1, "expected MSL Brake to select admissible reverse-slip branch"
    close("1b-amb transition time", r_amb.time[i_amb + 1], 0.19120736, 1e-5)
    close("1b-amb N on Brake-selected reverse-slip branch", r_amb.data["law.N"][i_amb + 1], 3.291, 5e-3)
    close("1b-amb energy + heat closure", r_amb.data["E"] - r_amb.data["E"][0], 0.0, 1e-5)

    # 4d. Rotating-face breakaway (s0=0.5, d0=0.5, wb0=-1, wd0=1, mu_s=0.9: 0 -> +1)
    # Note: in MSL PartialFriction, `locked` drops true->false at the exact breakaway event
    # while `mode` still reads Stuck (0) until vt > 0 on the next sample — inspect `locked`!
    r_1c = nb_short.run(
        "beam_1c", model="ContactStage2.RotatingBeamDisk",
        params=dict(s0=0.5, d0=0.5, wb0=-1.0, vdx0=0.0, wd0=1.0, mu_s=0.9, mu_k=0.75),
        observables=("brake.mode", "brake.locked", "law.N", "vt", "heat", "E"),
    )
    lk = r_1c.data["brake.locked"]
    i_b1c = int(np.nonzero(np.diff(lk) < 0)[0][0])
    assert int(r_1c.data["brake.mode"][-1]) == 1
    close("1c rotating breakaway time (locked->false)", r_1c.time[i_b1c + 1], 0.399253, 2e-5)
    close("1c N before breakaway", r_1c.data["law.N"][i_b1c], 6.9782, 5e-3)
    close("1c N after breakaway", r_1c.data["law.N"][i_b1c + 1], 5.1996, 5e-3)
    close("1c energy + heat closure", r_1c.data["E"] - r_1c.data["E"][0], 0.0, 1e-5)

    # 5. SpringWheelBreakaway: transverse vs grazing tangency
    print("\n5. SpringWheelBreakaway (CircleLinePort: transverse vs grazing tangency)")
    r_tr = nb_mid.run(
        "wheel_transverse", model="ContactStage2.SpringWheelBreakaway",
        params=dict(vx0=3.0, w0=-6.0, mu_s=0.2, mu_k=0.1),
        observables=("brake.mode", "brake.locked", "wheel.r[1]", "Ft", "vt", "E"),
    )
    lk_w = r_tr.data["brake.locked"]
    i_w = int(np.nonzero(np.diff(lk_w) < 0)[0][0])
    i_w_post = int(np.searchsorted(r_tr.time, r_tr.time[i_w + 1] + 5e-3))
    assert int(r_tr.data["brake.mode"][i_w_post]) == -1, f"expected Backward slip after breakaway, got {r_tr.data['brake.mode'][i_w_post]}"
    t_w_want = 0.5 * math.asin(2.0 / 3.0)
    close("transverse breakaway time", r_tr.time[i_w + 1], t_w_want, 1e-5)
    close("transverse breakaway position x", r_tr.data["wheel.r[1]"][i_w + 1], 1.0, 1e-5)
    close("transverse Ft jump (4 -> 2 N)", [r_tr.data["Ft"][i_w], r_tr.data["Ft"][i_w + 1]], [4.0, 2.0], 1e-4)
    close("transverse energy + heat closure", r_tr.data["E"] - r_tr.data["E"][0], 0.0, 1e-5)

    # Grazing: x(t) = sin(2t), Ft(t) = 4*sin(2t) grazes mu_s*N = 4.0 N at t = pi/4 = 0.7854 s without crossing
    r_gr = nb_mid.run(
        "wheel_grazing", model="ContactStage2.SpringWheelBreakaway",
        params=dict(vx0=2.0, w0=-4.0, mu_s=0.2, mu_k=0.1),
        observables=("brake.mode", "wheel.r[1]", "Ft", "vt", "heat"),
    )
    assert np.all(r_gr.data["brake.mode"] == 0), "grazing wheel broke away spuriously at t = pi/4!"
    close("grazing peak x = 1.0 at t=pi/4", float(np.max(r_gr.data["wheel.r[1]"])), 1.0, 1e-6)
    close("grazing max|vt| stays 0 across peak", r_gr.data["vt"], 0.0, 1e-10)
    close("grazing heat stays 0", r_gr.data["heat"], 0.0, 1e-12)

    # 6. PainleveRod: regular flank + jamming refusal + positive-N coexistence limit
    print("\n6. PainleveRod (regular flank vs D<0 jamming vs D<0 positive-N coexistence)")
    r_reg = nb_short.run(
        "painleve_regular", model="ContactStage2.PainleveRod",
        params=dict(mu=0.5, vt0=-2.0, w0=0.0),
        observables=("law.mode", "law.N", "Ft", "brake.mode"),
    )
    close("regular flank (mu=0.5, D=+1.75) N0 = g/D", r_reg.data["law.N"][0], 9.81 / 1.75, 1e-6)
    close("regular flank Ft0 = +mu*N0", r_reg.data["Ft"][0], 0.5 * 9.81 / 1.75, 1e-6)
    assert int(r_reg.data["law.mode"][-1]) == 1

    r_jam = nb_short.run(
        "painleve_jam", model="ContactStage2.PainleveRod",
        params=dict(mu=2.0, vt0=-2.0, w0=0.0),
        observables=("law.N",), allow_fail=True,
    )
    assert r_jam.returncode != 0 and "initial" in r_jam.log.lower() and "time=0" in r_jam.log.replace(" ", ""),         "Painleve jamming (D=-0.5, w0=0) must fail at initialisation (failure witness, not a named refusal)"
    print(f"  jamming (mu=2.0, w0=0, D=-0.5): failure witness - the tested inconsistent rod failed initialisation (rc={r_jam.returncode})")

    # Positive-N coexistence (D=-0.5, w0=6 => a_free = -9.81 + 0.5*sin(pi/4)*36 = +2.9179 > 0, N0 = -a_free/D = +5.8358 > 0)
    r_coex = nb_short.run(
        "painleve_coex", model="ContactStage2.PainleveRod",
        params=dict(mu=2.0, vt0=-2.0, w0=6.0),
        observables=("law.N", "Ft", "law.mode"),
    )
    a_free = -9.81 + 0.5 * math.sin(math.pi / 4.0) * 36.0
    close("coexistence (mu=2.0, w0=6, D=-0.5) accepted positive N0 = -a_free/D", r_coex.data["law.N"][0], -a_free / (-0.5), 1e-4)
    print("  NOTE: positive-N coexistence is accepted by local N>=0 checks (requires external D>0 check)")

    # 7. MovingWedgeRopeSpring: 8-second multi-body integration benchmark
    print("\n7. MovingWedgeRopeSpring (PointLinePort + PlanarRope + Brake + Spring, 8s)")
    rw = nb_wedge.run(
        "moving_wedge", model="ContactStage2.MovingWedgeRopeSpring",
        observables=("q_W", "q_B", "s_A", "v_slip", "Ft", "contactLaw.N", "contactLaw.mode",
                     "rope.T", "rope.totalPower", "port.gap", "brake.mode", "brake.locked", "E"),
    )
    lk = rw.data["brake.locked"]
    ch = np.nonzero(np.diff(lk) != 0)[0]
    assert len(ch) == 4, f"expected 4 stick<->slide events in 8s, got {len(ch)}: {[(float(rw.time[i+1]), int(lk[i]), int(lk[i+1])) for i in ch]}"
    # Compare all 4 events against mech_sb MOVING_WEDGE_ROPE_SPRING_COULOMB.md oracle
    oracle_events = [
        ("ev1 breakaway (locked 1->0)", 1.5552591872, 2.4480184755,  0.0000000000, 1, 0),
        ("ev2 restick   (locked 0->1)", 3.0650874766, 4.3522690212, -0.8612995384, 0, 1),
        ("ev3 breakaway (locked 1->0)", 5.5491854058, 2.4480184755, -0.8612995384, 1, 0),
        ("ev4 restick   (locked 0->1)", 6.9268740527, 4.0912997733, -1.4660054759, 0, 1),
    ]
    for k_idx, (lbl, t_w, qw_w, sa_w, lk_pre, lk_post) in enumerate(oracle_events):
        i = int(ch[k_idx])
        assert int(lk[i]) == lk_pre and int(lk[i + 1]) == lk_post, f"{lbl}: got {lk[i]}->{lk[i+1]}"
        close(f"{lbl} time", rw.time[i + 1], t_w, 5e-4)
        close(f"{lbl} q_W", rw.data["q_W"][i + 1], qw_w, 5e-4)
        close(f"{lbl} s_A", rw.data["s_A"][i + 1], sa_w, 5e-4)
    # Check normal jump across first breakaway (13.44055 -> 13.32592 N) and rope/contact invariants
    i1 = int(ch[0])
    close("ev1 N before breakaway", rw.data["contactLaw.N"][i1], 13.440554, 1e-2)
    close("ev1 N after breakaway", rw.data["contactLaw.N"][i1 + 1], 13.325916, 1e-2)
    assert np.all(rw.data["contactLaw.mode"] == 1), "wedge contact lost unexpectedly"
    close("min N > 12 N (no lift-off)", float(np.min(rw.data["contactLaw.N"])), 12.0564, 5e-2)
    close("min rope T > 6.5 N (stays taut)", float(np.min(rw.data["rope.T"])), 6.5309, 5e-2)
    close("max|gap|", rw.data["port.gap"], 0.0, 1e-8)
    close("max|q_B - s_A| (rope kinematic constraint)", rw.data["q_B"] - rw.data["s_A"], 0.0, 1e-7)
    close("PlanarRope totalPower", rw.data["rope.totalPower"], 0.0, 1e-6)
    close("energy + heat closure", rw.data["E"] - rw.data["E"][0], 0.0, 1e-4)

    print("\nALL STAGE 2 CONTACT BENCHMARKS PASSED.")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        out_dir = Path(sys.argv[1]).resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        main(out_dir)
    else:
        with tempfile.TemporaryDirectory(prefix="sollab-contact-stage2-") as tmp:
            main(Path(tmp))
