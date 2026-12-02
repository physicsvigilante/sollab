"""Verification suite for Mechanics II practical survey Batch 2 (6 investigations)."""
import ast
import json
import sys
from pathlib import Path
import numpy as np
from OMPython.modelica_system_abc import ModelicaSystemError
from scipy.io import loadmat

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(REPO / "experiments/m3-native-analysis"))
from trajectory_checks import read_trajectory, require_coverage
from sollab_analysis import (
    open_model,
    operating_point,
    spectrum,
    mode_shape,
    export_energy_instance,
    energy_ledger,
)

HERE = Path(__file__).resolve().parent
# Reviewed connections, diagnostics, guards and inputs to counted sources/dissipators.
EXPECTED_AUDITS = json.loads((HERE / "expected_audits.json").read_text(encoding="utf8"))


def read_mat(mat_path):
    mat = loadmat(mat_path, chars_as_strings=False)
    names = ["".join(c).strip() for c in mat["name"].T]
    idx = dict(zip(names, mat["dataInfo"][:2].T))
    t = mat["data_2"][0].astype(float)

    def get(key):
        table, row = idx[key]
        vals = mat[f"data_{table}"][abs(row) - 1].astype(float) * np.sign(row)
        return vals[0] if table == 1 else vals

    return t, get, idx


def probe_exploratory_ledger(mat_path, inst_path, energy_tol=1e-5, rope_power_tol=1e-8):
    """Automatically accept the requested audit for exploratory output only."""
    try:
        ledger = energy_ledger(mat_path, inst_path, energy_tol=energy_tol, rope_power_tol=rope_power_tol)
        return dict(evidence="exploratory (not qualification evidence)", ok=True, residual=float(np.max(np.abs(ledger.residual))), audit_count=0, items=())
    except ValueError as exc:
        prefix = "Equation audit mismatch. Required items: "
        if str(exc).startswith(prefix):
            items = ast.literal_eval(str(exc)[len(prefix):])
            try:
                ledger = energy_ledger(
                    mat_path, inst_path, energy_tol=energy_tol, rope_power_tol=rope_power_tol, audited_equations=items
                )
                return dict(
                    evidence="exploratory (not qualification evidence)",
                    ok=True,
                    residual=float(np.max(np.abs(ledger.residual))),
                    audit_count=len(items),
                    items=items,
                )
            except ValueError as exc2:
                return dict(evidence="exploratory (not qualification evidence)", ok=False, reason=str(exc2), audit_count=len(items), items=items)
        return dict(evidence="exploratory (not qualification evidence)", ok=False, reason=str(exc), audit_count=0, items=())


def run_qualified_ledger(mat_path, inst_path, audit_case, *, energy_tol=1e-5):
    items = EXPECTED_AUDITS[audit_case]
    ledger = energy_ledger(
        mat_path, inst_path, energy_tol=energy_tol, rope_power_tol=1e-8, audited_equations=items,
    )
    return dict(evidence="qualification", residual=float(np.max(np.abs(ledger.residual))),
                audit_count=len(items))


def test_p1_block_on_free_wedge(out_dir):
    print("\n=== PROBLEM 1: BlockOnFreeWedge (Momentum Recoil Without Impact) ===")
    out = out_dir / "p1_wedge"
    out.mkdir(parents=True, exist_ok=True)
    mo = HERE / "BlockOnFreeWedge.mo"
    with open_model("BlockOnFreeWedge", [mo], out) as model:
        chk = model.sendExpression("checkModel(BlockOnFreeWedge)")
        print("  checkModel:", chk.splitlines()[0] if isinstance(chk, str) else chk)
        inst = export_energy_instance(model, "BlockOnFreeWedge", out / "inst.json")

        for m_val in (0.5, 1.5, 3.0, 6.0):
            mat = out / f"run_m{int(round(m_val * 10))}.mat"
            model.setParameters(m_block=m_val, M_wedge=4.0)
            model.setSimulationOptions(stopTime=3.0, stepSize=0.001, tolerance=1e-10)
            model.simulate(resultfile=mat)
            t, get, _ = read_mat(mat)
            M = float(get("M_wedge"))
            m = float(get("m_block"))
            th = float(get("theta"))
            h = float(get("h_travel"))
            g = float(get("g"))
            L = h / np.sin(th)

            denom = M + m * np.sin(th) ** 2
            a_W_exp = -m * g * np.sin(th) * np.cos(th) / denom
            a_rel_exp = (M + m) * g * np.sin(th) / denom
            N_slope_exp = M * m * g * np.cos(th) / denom
            N_floor_exp = M * (M + m) * g / denom
            dx_W_exp = -m * (h / np.tan(th)) / (M + m)
            t_bot_exp = np.sqrt(2.0 * L / a_rel_exp)

            assert float(get("reachedBottom")[-1]) == 1.0, "Did not terminate at bottom of wedge"
            require_coverage(t, t_bot_exp, 0.001, "wedge bottom", end_tol=1e-5)
            np.testing.assert_allclose(get("x_wedge")[-1], dx_W_exp, atol=1e-5)
            np.testing.assert_allclose(get("a_wedge"), a_W_exp, atol=1e-6)
            np.testing.assert_allclose(get("a_rel"), a_rel_exp, atol=1e-6)
            np.testing.assert_allclose(get("N_slope"), N_slope_exp, atol=1e-5)
            np.testing.assert_allclose(get("N_floor"), N_floor_exp, atol=1e-5)
            # Exact horizontal COM and zero momentum invariance
            x_cm = get("x_cm")
            np.testing.assert_allclose(x_cm - x_cm[0], 0.0, atol=1e-7)
            np.testing.assert_allclose(get("P_x"), 0.0, atol=1e-7)
            print(
                f"  m={m:3.1f} kg: dx_wedge={get('x_wedge')[-1]:.5f} m (exp {dx_W_exp:.5f}), "
                f"t_bot={t[-1]:.5f} s (exp {t_bot_exp:.5f}), a_W={a_W_exp:.4f}, "
                f"N_slope={N_slope_exp:.3f} N, N_floor={N_floor_exp:.3f} N, max|dX_cm|={np.max(np.abs(x_cm - x_cm[0])):.2e}"
            )

        led = run_qualified_ledger(out / "run_m15.mat", inst, "BlockOnFreeWedge")
        print("  ledger probe:", led)


def test_p2_incline_backspin_sphere(out_dir):
    print("\n=== PROBLEM 2: InclineBackspinSphere (Rolling with Slipping on Incline) ===")
    out = out_dir / "p2_incline_sphere"
    out.mkdir(parents=True, exist_ok=True)
    mo = HERE / "InclineBackspinSphere.mo"
    with open_model("InclineBackspinSphere", [mo], out) as model:
        chk = model.sendExpression("checkModel(InclineBackspinSphere)")
        print("  checkModel:", chk.splitlines()[0] if isinstance(chk, str) else chk)
        inst = export_energy_instance(model, "InclineBackspinSphere", out / "inst.json")

        # Sweep mu across critical rolling threshold mu_c = (2/7)*tan(45 deg) = 0.285714
        for mu_val in (0.50, 0.35, 0.20):
            mat = out / f"run_mu{int(round(mu_val * 100))}.mat"
            model.setParameters(mu=mu_val)
            model.setSimulationOptions(stopTime=2.2, stepSize=0.0005, tolerance=1e-10)
            model.simulate(resultfile=mat)
            t, get, _ = read_mat(mat)
            m = float(get("m"))
            R = float(get("R"))
            assert get("refusedEdge")[-1] == 1 and get("refusedNormal")[-1] == 0
            np.testing.assert_allclose(get("inclineRail.s")[-1], 0, rtol=0, atol=1e-7)
            require_coverage(t, float(get("t_refusal")[-1]), 0.0005, "sphere incline exit")
            th = float(get("theta"))
            mu = float(get("mu"))
            w0 = float(get("w0"))
            v0 = float(get("v0"))
            g = float(get("g"))
            mu_crit = (2.0 / 7.0) * np.tan(th)

            # Stage 1 exact (v_slip = v + R*w > 0):
            a1 = -g * (np.sin(th) + mu * np.cos(th))
            alpha1 = -2.5 * mu * g * np.cos(th) / R
            t_vz_exp = -v0 / a1
            w_vz_exp = w0 + alpha1 * t_vz_exp
            t_vz_num = float(get("t_vzero")[-1])
            w_vz_num = float(get("w_at_vzero")[-1])
            np.testing.assert_allclose(t_vz_num, t_vz_exp, atol=1e-5)
            np.testing.assert_allclose(w_vz_num, w_vz_exp, atol=1e-4)

            # Stage 2 -> Stage 3 transition when v_slip = v + R*w hits 0:
            t_roll_exp = (v0 + R * w0) / (g * (np.sin(th) + 3.5 * mu * np.cos(th)))
            v_roll_exp = v0 + a1 * t_roll_exp
            # Pure rolling downhill acceleration if mu >= mu_crit, else downhill slipping acceleration
            if mu > mu_crit:
                t_roll_num = float(get("t_roll")[-1])
                np.testing.assert_allclose(t_roll_num, t_roll_exp, atol=1e-4)
                post = (t > t_roll_exp + 0.02) & (t < t[-1] - 0.01)
                assert np.count_nonzero(post) > 1
                np.testing.assert_allclose(get("v_slip")[post], 0.0, atol=1e-6)
                np.testing.assert_allclose(get("f_friction")[post], (2.0 / 7.0) * m * g * np.sin(th), atol=1e-4)
                regime = f"LOCKED pure roll at t={t_roll_num:.5f}s (exp {t_roll_exp:.5f}s), f_s={(2/7)*m*g*np.sin(th):.3f}N"
            else:
                # Below mu_crit, v_slip crosses 0 and immediately flips to negative (downhill sliding)
                post = (t > t_roll_exp + 0.02) & (t < t[-1] - 0.01)
                assert np.count_nonzero(post) > 1
                assert np.all(get("v_slip")[post] < -1e-3), "Expected sustained downhill slip below mu_crit"
                np.testing.assert_allclose(get("f_friction")[post], mu * m * g * np.cos(th), atol=1e-4)
                regime = f"SLIPS downhill past t={t_roll_exp:.5f}s (mu={mu:.2f} < mu_c={mu_crit:.4f}), f_k={mu*m*g*np.cos(th):.3f}N"

            # Check normal reaction exact everywhere
            np.testing.assert_allclose(get("N_incline"), m * g * np.cos(th), atol=1e-5)
            print(
                f"  mu={mu:.2f}: t(v=0)={t_vz_num:.5f}s (exp {t_vz_exp:.5f}s), "
                f"w(v=0)={w_vz_num:.5f} rad/s (exp {w_vz_exp:.5f}, ratio={w_vz_num/w0:.5f}), "
                f"Q_heat_end={get('Q_heat')[-1]:.4f} J | {regime}"
            )

        led = run_qualified_ledger(out / "run_mu50.mat", inst, "InclineBackspinSphere", energy_tol=1e-4)
        print("  ledger probe (mu=0.50):", led)


def check_live_cut_loss_power(max_loss):
    assert max_loss <= 1e-8, f"Live cut lossPower exceeded 1e-8 W: {max_loss:g} W"


def test_p3_twin_string_cut_rod(out_dir):
    print("\n=== PROBLEM 3: TwinStringCutRod (Post-Cut Exact vs Single-Model Live Brake-Cut) ===")
    out = out_dir / "p3_string_cut"
    out.mkdir(parents=True, exist_ok=True)

    # Route A: Exact pure-component post-cut double pendulum + angle sweep
    mo_post = HERE / "TwinStringCutRodPost.mo"
    post_trajs = {}
    with open_model("TwinStringCutRodPost", [mo_post], out) as model:
        chk = model.sendExpression("checkModel(TwinStringCutRodPost)")
        print("  Post-cut checkModel:", chk.splitlines()[0] if isinstance(chk, str) else chk)
        inst_post = export_energy_instance(model, "TwinStringCutRodPost", out / "inst_post.json")

        for deg in (30.0, 45.0, 60.0, 75.0):
            alpha = np.radians(deg)
            mat = out / f"post_a{int(deg)}.mat"
            model.setParameters(alpha=alpha)
            model.setSimulationOptions(stopTime=0.8, stepSize=0.001, tolerance=1e-10)
            model.simulate(resultfile=mat)
            t, get, _ = read_mat(mat)
            require_coverage(t, 0.8, 0.001, "post-cut reference")
            m = float(get("m"))
            L = float(get("L_rod"))
            l = L / 2.0
            g = float(get("g"))

            Ti = m * g / (2.0 * np.sin(alpha))
            Tf_exp = m * g * np.sin(alpha) / (1.0 + 3.0 * np.sin(alpha) ** 2)
            ratio_exp = 2.0 * np.sin(alpha) ** 2 / (1.0 + 3.0 * np.sin(alpha) ** 2)
            ax_exp = Tf_exp * np.cos(alpha) / m
            ay_exp = (Tf_exp * np.sin(alpha) - m * g) / m
            alpha_rod_exp = -3.0 * Tf_exp * np.sin(alpha) / (m * l)

            np.testing.assert_allclose(get("T_OA")[0], Tf_exp, atol=1e-5)
            np.testing.assert_allclose(get("tensionRatio")[0], ratio_exp, atol=1e-6)
            np.testing.assert_allclose(get("a_cm_x")[0], ax_exp, atol=1e-5)
            np.testing.assert_allclose(get("a_cm_y")[0], ay_exp, atol=1e-5)
            np.testing.assert_allclose(get("alpha_rod")[0], alpha_rod_exp, atol=1e-5)
            print(
                f"  Post alpha={deg:4.1f} deg: T_pre={Ti:.4f} N -> T_post={get('T_OA')[0]:.4f} N (exp {Tf_exp:.4f}), "
                f"Tf/Ti={get('tensionRatio')[0]:.6f} (exp {ratio_exp:.6f}), alpha_rod={get('alpha_rod')[0]:.4f} rad/s^2"
            )
            if deg == 60.0:
                post_trajs["t"] = t
                post_trajs["phiO"] = get("pivotO.phi")
                post_trajs["phiA"] = get("hingeA.phi")
                post_trajs["T_OA"] = get("T_OA")

        led_post = run_qualified_ledger(out / "post_a60.mat", inst_post, "TwinStringCutRodPost")
        print("  Post-cut ledger probe:", led_post)

    # Route B: Single-model mid-run cut via MSL Brake on radial Revolute+Prismatic tether OB
    mo_live = HERE / "TwinStringCutRodLive.mo"
    with open_model("TwinStringCutRodLive", [mo_live], out) as model:
        chk = model.sendExpression("checkModel(TwinStringCutRodLive)")
        print("  Live-cut checkModel:", chk.splitlines()[0] if isinstance(chk, str) else chk)
        inst_live = export_energy_instance(model, "TwinStringCutRodLive", out / "inst_live.json")
        mat_live = out / "live_a60.mat"
        model.setSimulationOptions(stopTime=1.05, stepSize=0.001, tolerance=1e-10)
        model.simulate(resultfile=mat_live)
        t, get, _ = read_mat(mat_live)
        t_cut = float(get("t_cut"))
        m = float(get("m"))
        alpha = float(get("alpha"))
        g = float(get("g"))
        Ti = m * g / (2.0 * np.sin(alpha))
        Tf = m * g * np.sin(alpha) / (1.0 + 3.0 * np.sin(alpha) ** 2)

        np.testing.assert_allclose(t[[0, -1]], [0.0, 1.05], rtol=0, atol=1e-8,
                                   err_msg="Live cut did not cover its requested interval")
        steps = np.diff(t)
        assert np.all((steps >= 0) & (steps <= 0.00101)), "Live cut is missing interior time coverage"
        pre_mask = t < t_cut - 1e-4
        post_mask = t > t_cut + 1e-4
        assert np.count_nonzero(pre_mask) > 1, "Live cut is missing pre-cut coverage"
        assert np.count_nonzero(post_mask) > 1, "Live cut is missing post-cut coverage"
        # Check pre-cut equilibrium: rod motionless, T_OA == T_OB == Ti
        np.testing.assert_allclose(get("T_OA")[pre_mask], Ti, atol=1e-4)
        np.testing.assert_allclose(get("T_OB")[pre_mask], Ti, atol=1e-4)
        np.testing.assert_allclose(get("pivotO.w")[pre_mask], 0.0, atol=1e-7)
        np.testing.assert_allclose(get("hingeA.w")[pre_mask], 0.0, atol=1e-7)

        # Check immediate post-cut jump at first sample after t_cut
        idx_after = int(np.where(t > t_cut + 1e-7)[0][0])
        # Compare entire post-cut trajectory against Route A shifted by t_cut (cubic spline avoids linear interp error on 300 N peak)
        t_rel = t[post_mask] - t_cut
        t_post = post_trajs["t"]
        np.testing.assert_allclose(t_post[[0, -1]], [0.0, 0.8], rtol=0, atol=1e-8,
                                   err_msg="Post-cut reference did not cover its requested interval")
        valid = t_rel <= t_post[-1] - 1e-4
        # Deduplicate event timestamps for cubic/exact comparison
        _, uidx_p = np.unique(t_post, return_index=True)
        t_p_u = t_post[uidx_p]
        from scipy.interpolate import CubicSpline
        phiO_ref = CubicSpline(t_p_u, post_trajs["phiO"][uidx_p])(t_rel[valid])
        phiA_ref = CubicSpline(t_p_u, post_trajs["phiA"][uidx_p])(t_rel[valid])
        TOA_ref = CubicSpline(t_p_u, post_trajs["T_OA"][uidx_p])(t_rel[valid])

        err_phiO = float(np.max(np.abs(get("pivotO.phi")[post_mask][valid] - phiO_ref)))
        err_phiA = float(np.max(np.abs(get("hingeA.phi")[post_mask][valid] - phiA_ref)))
        err_TOA = float(np.max(np.abs(get("T_OA")[post_mask][valid] - TOA_ref)))
        max_TOB_post = float(np.max(np.abs(get("T_OB")[post_mask])))
        max_loss = float(np.max(np.abs(get("lossPower"))))

        np.testing.assert_allclose(max_TOB_post, 0.0, atol=1e-8)
        check_live_cut_loss_power(max_loss)
        assert err_phiO < 1e-5 and err_phiA < 1e-5 and err_TOA < 1e-2, (
            f"Live-cut diverged from exact post-cut: err_phiO={err_phiO}, err_phiA={err_phiA}, err_TOA={err_TOA}"
        )
        led_live = run_qualified_ledger(mat_live, inst_live, "TwinStringCutRodLive")
        print(
            f"  LIVE BRAKE-CUT PASSED! Pre-cut T_OA={get('T_OA')[0]:.4f} N, T_OB={get('T_OB')[0]:.4f} N (exp {Ti:.4f}); "
            f"post-cut T_OA({t[idx_after]:.4f}s)={get('T_OA')[idx_after]:.4f} N (exp {Tf:.4f}), max|T_OB_post|={max_TOB_post:.2e}; "
            f"vs PostCut max|dPhiO|={err_phiO:.2e}, max|dPhiA|={err_phiA:.2e}, max|dT_OA|={err_TOA:.2e}, max|lossPower|={max_loss:.2e}"
        )
        print("  Live-cut ledger probe:", led_live)


def test_p4_conical_rotating_rod(out_dir):
    print("\n=== PROBLEM 4: ConicalRotatingRod (3D MultiBody Steady Rotation & Bifurcation) ===")
    out = out_dir / "p4_conical_rod"
    out.mkdir(parents=True, exist_ok=True)
    mo_dyn = HERE / "ConicalRotatingRod.mo"
    mo_stat = HERE / "ConicalRotatingRodStatic.mo"

    # Part A: Dynamic steady conical orbit + small nutation check
    with open_model("ConicalRotatingRod", [mo_dyn], out) as model:
        chk = model.sendExpression("checkModel(ConicalRotatingRod)")
        print("  Dynamic checkModel:", chk.splitlines()[0] if isinstance(chk, str) else chk)
        inst = export_energy_instance(model, "ConicalRotatingRod", out / "inst.json")

        m, L, g, omega = 2.0, 1.20, 9.81, 5.0
        theta_eq = np.arccos(1.5 * g / (omega ** 2 * L))
        mat = out / "steady_w5.mat"
        model.setParameters(omega=omega, theta0=theta_eq, w_theta0=0.0)
        model.setSimulationOptions(stopTime=2.5, stepSize=0.002, tolerance=1e-10)
        model.simulate(resultfile=mat)
        t, get, _ = read_mat(mat)
        require_coverage(t, 2.5, 0.002, mat.stem)

        FV_exp = m * g
        FH_exp = 0.5 * m * L * omega ** 2 * np.sin(theta_eq)
        tau_gyro_exp = (m * L ** 2 / 12.0) * omega ** 2 * np.sin(theta_eq) * np.cos(theta_eq)

        np.testing.assert_allclose(get("theta"), theta_eq, atol=1e-6)
        np.testing.assert_allclose(get("F_V"), FV_exp, atol=1e-5)
        np.testing.assert_allclose(get("F_H"), FH_exp, atol=1e-5)
        np.testing.assert_allclose(get("tau_gyro_cm"), tau_gyro_exp, atol=1e-5)
        np.testing.assert_allclose(get("tau_shaft"), 0.0, atol=1e-5)
        print(
            f"  Steady w={omega}: theta_eq={np.degrees(theta_eq):.4f} deg, "
            f"F_V={get('F_V')[-1]:.4f} N (exp {FV_exp:.4f}), F_H={get('F_H')[-1]:.4f} N (exp {FH_exp:.4f}), "
            f"tau_gyro={get('tau_gyro_cm')[-1]:.5f} N*m (exp {tau_gyro_exp:.5f}), tau_shaft={get('tau_shaft')[-1]:.2e}"
        )

        # Probe energy_ledger on MultiBody model (expected to refuse MultiBody classes)
        led = probe_exploratory_ledger(mat, inst)
        print("  MultiBody ledger probe:", {k: v for k, v in led.items() if k != "items"})

    # Part B: M3 operating_point + spectrum pitchfork bifurcation sweep across omega_c = sqrt(3g/(2L)) = 3.50179 rad/s
    with open_model("ConicalRotatingRodStatic", [mo_stat], out) as model:
        chk = model.sendExpression("checkModel(ConicalRotatingRodStatic)")
        print("  Static checkModel:", chk.splitlines()[0] if isinstance(chk, str) else chk)
        m, L, g = 2.0, 1.20, 9.81
        w_crit = np.sqrt(1.5 * g / L)

        # Subcritical vertical branch (stable)
        for w_val in (2.0, 3.0):
            op = operating_point(
                model,
                {"omega": w_val, "theta_guess": 0.0},
                observables=["theta", "F_V", "F_H", "tau_gyro_cm"],
                must_be_zero=["thetaDot", "thetaDDot"],
            )
            modes = spectrum(op)
            i_osc = int(np.argmax(modes.values.imag))
            om_osc_num = float(modes.values[i_osc].imag)
            om_osc_exp = np.sqrt(1.5 * g / L - w_val ** 2)
            np.testing.assert_allclose(op.row["theta"], 0.0, atol=1e-7)
            np.testing.assert_allclose(om_osc_num, om_osc_exp, atol=1e-5)
            print(f"  M3 Subcritical w={w_val:.1f} (< {w_crit:.3f}): theta=0 STABLE, Omega_0={om_osc_num:.5f} (exp {om_osc_exp:.5f})")

        # Supercritical: vertical branch unstable + conical branch stable
        for w_val in (4.5, 6.0, 8.0):
            # Vertical unstable branch
            op_u = operating_point(
                model,
                {"omega": w_val, "theta_guess": 0.0},
                observables=["theta"],
                must_be_zero=["thetaDot", "thetaDDot"],
            )
            modes_u = spectrum(op_u)
            growth_num = float(np.max(modes_u.values.real))
            growth_exp = np.sqrt(w_val ** 2 - 1.5 * g / L)
            np.testing.assert_allclose(growth_num, growth_exp, atol=1e-5)

            # Tilted conical stable branch
            th_exp = np.arccos(1.5 * g / (w_val ** 2 * L))
            op_s = operating_point(
                model,
                {"omega": w_val, "theta_guess": th_exp + 0.05},
                observables=["theta", "F_V", "F_H", "tau_gyro_cm"],
                must_be_zero=["thetaDot", "thetaDDot"],
            )
            modes_s = spectrum(op_s)
            i_osc = int(np.argmax(modes_s.values.imag))
            om_cone_num = float(modes_s.values[i_osc].imag)
            om_cone_exp = w_val * np.sin(th_exp)
            np.testing.assert_allclose(op_s.row["theta"], th_exp, atol=1e-6)
            np.testing.assert_allclose(om_cone_num, om_cone_exp, atol=1e-5)
            print(
                f"  M3 Supercritical w={w_val:.1f}: vertical UNSTABLE (lam={growth_num:.5f}, exp {growth_exp:.5f}) | "
                f"conical theta={np.degrees(op_s.row['theta']):.3f} deg (exp {np.degrees(th_exp):.3f}), "
                f"Omega_nut={om_cone_num:.5f} (exp {om_cone_exp:.5f})"
            )


def test_p5_constant_power_friction_drive(out_dir):
    print("\n=== PROBLEM 5: ConstantPowerFrictionDrive (Work / Power / Heat Ledger) ===")
    out = out_dir / "p5_const_power"
    out.mkdir(parents=True, exist_ok=True)
    mo = HERE / "ConstantPowerFrictionDrive.mo"
    with open_model("ConstantPowerFrictionDrive", [mo], out) as model:
        chk = model.sendExpression("checkModel(ConstantPowerFrictionDrive)")
        print("  checkModel:", chk.splitlines()[0] if isinstance(chk, str) else chk)
        inst = export_energy_instance(model, "ConstantPowerFrictionDrive", out / "inst.json")

        for P_val in (12.0, 24.0, 48.0):
            mat = out / f"run_P{int(P_val)}.mat"
            model.setParameters(P_motor=P_val)
            model.setSimulationOptions(stopTime=12.0, stepSize=0.002, tolerance=1e-10)
            model.simulate(resultfile=mat)
            t, get, _ = read_mat(mat)
            require_coverage(t, 12.0, 0.002, mat.stem)
            m = float(get("m"))
            mu = float(get("mu"))
            P = float(get("P_motor"))
            F_max = float(get("F_max"))
            g = float(get("g"))

            fk = mu * m * g
            v_max = P / fk
            v_cap = P / F_max
            t_cap = m * v_cap / (F_max - fk)

            # Check instantaneous power balance P_supplied = P_kinetic + P_fric_loss everywhere
            p_res = np.max(np.abs(get("P_supplied") - get("P_kinetic") - get("P_fric_loss")))
            assert p_res < 1e-6, f"Instantaneous power residual too large: {p_res}"

            # Check constant-power phase analytic time-velocity law t(v)
            v = get("v_x")
            mask_cp = (t > t_cap + 0.05) & (v < 0.995 * v_max)
            t_analytic = t_cap + (1.0 / (mu * g)) * (
                -(v[mask_cp] - v_cap) - v_max * np.log((v_max - v[mask_cp]) / (v_max - v_cap))
            )
            np.testing.assert_allclose(t[mask_cp], t_analytic, atol=1e-4)

            # Check exact constant power P_supplied == P_motor during constant-power phase
            np.testing.assert_allclose(get("P_supplied")[mask_cp], P, atol=1e-6)
            # Check asymptotic approach to v_max = P/(mu*m*g)
            frac_vmax = float(v[-1] / v_max)
            assert frac_vmax > 0.96, f"Expected near-terminal velocity, got {frac_vmax}"
            print(
                f"  P={P:5.1f} W: v_max_exp={v_max:.4f} m/s, v(12s)={v[-1]:.4f} ({100*frac_vmax:.2f}%), "
                f"K_end={get('K_trans')[-1]:.2f} J, Q_heat_end={get('Q_heat')[-1]:.2f} J, max|P_bal|={p_res:.2e} W"
            )

        # Refined output grid (0.5 ms) for energy_ledger trapezoid quadrature across the v_cap knee
        mat_led = out / "run_P24_fine.mat"
        model.setParameters(P_motor=24.0)
        model.setSimulationOptions(stopTime=8.0, stepSize=0.0005, tolerance=1e-10)
        model.simulate(resultfile=mat_led)
        require_coverage(read_trajectory(mat_led)[0], 8.0, 0.0005, "power friction ledger")
        led = run_qualified_ledger(mat_led, inst, "ConstantPowerFrictionDrive", energy_tol=5e-5)
        print("  ledger probe (P=24 W, dt=0.5ms):", led)


def test_p6_coaxial_disk_clutch(out_dir):
    print("\n=== PROBLEM 6: CoaxialDiskClutch (Exchanging Spin & Friction Heat) ===")
    out = out_dir / "p6_clutch"
    out.mkdir(parents=True, exist_ok=True)
    mo = HERE / "CoaxialDiskClutch.mo"
    with open_model("CoaxialDiskClutch", [mo], out) as model:
        chk = model.sendExpression("checkModel(CoaxialDiskClutch)")
        print("  checkModel:", chk.splitlines()[0] if isinstance(chk, str) else chk)
        inst = export_energy_instance(model, "CoaxialDiskClutch", out / "inst.json")

        for tau_val, w2_val in ((4.0, 0.0), (2.0, 0.0), (10.0, 0.0), (4.0, -2.0)):
            mat = out / f"run_tau{int(tau_val)}_w2_{int(w2_val)}.mat"
            model.setParameters(F_clutch=tau_val, w2_0=w2_val)
            model.setSimulationOptions(stopTime=5.5, stepSize=0.001, tolerance=1e-10)
            model.simulate(resultfile=mat)
            t, get, _ = read_mat(mat)
            require_coverage(t, 5.5, 0.001, mat.stem)
            I1 = float(get("I_1"))
            I2 = float(get("I_2"))
            w1_0 = float(get("w1_0"))
            w2_0 = float(get("w2_0"))
            tau = float(get("F_clutch"))
            t_eng = float(get("t_engage"))

            L0 = I1 * w1_0 + I2 * w2_0
            wf_exp = L0 / (I1 + I2)
            Q_exp = 0.5 * (I1 * I2 / (I1 + I2)) * (w1_0 - w2_0) ** 2
            t_lock_exp = t_eng + (I1 * I2 / (I1 + I2)) * abs(w1_0 - w2_0) / tau

            # Angular momentum conserved identically everywhere
            np.testing.assert_allclose(get("L_total"), L0, atol=1e-6)
            # Energy + heat conserved identically everywhere
            K0 = 0.5 * I1 * w1_0 ** 2 + 0.5 * I2 * w2_0 ** 2
            np.testing.assert_allclose(get("K_total") + get("Q_heat"), K0, atol=1e-4)
            # Lock-in checks
            np.testing.assert_allclose(float(get("t_lock")[-1]), t_lock_exp, atol=1e-4)
            np.testing.assert_allclose(get("w1")[-1], wf_exp, atol=1e-6)
            np.testing.assert_allclose(get("w2")[-1], wf_exp, atol=1e-6)
            np.testing.assert_allclose(get("Q_heat")[-1], Q_exp, atol=1e-4)
            print(
                f"  tau={tau:4.1f} N*m, w2_0={w2_0:4.1f}: wf={get('w1')[-1]:.5f} (exp {wf_exp:.5f}), "
                f"t_lock={get('t_lock')[-1]:.5f} s (exp {t_lock_exp:.5f}), "
                f"Q_heat={get('Q_heat')[-1]:.5f} J (exp {Q_exp:.5f} J)"
            )

        led_clutch = run_qualified_ledger(out / "run_tau4_w2_0.mat", inst, "CoaxialDiskClutch")
        print("  Clutch ledger probe:", led_clutch)

    # Also test whether BearingFriction(useSupport=true) passes energy_ledger natively for immediate engagement
    mo_bf = out / "CoaxialDiskBearingProbe.mo"
    mo_bf.write_text(
        """model CoaxialDiskBearingProbe
  import Rot = Modelica.Mechanics.Rotational.Components;
  import Heat = Modelica.Thermal.HeatTransfer.Components;
  Rot.Inertia disk1(J = 3.5, phi(start = 0, fixed = true), w(start = 8.0, fixed = true));
  Rot.Inertia disk2(J = 1.5, phi(start = 0, fixed = true), w(start = 0.0, fixed = true));
  Rot.BearingFriction contact(tau_pos = [0, 4.0; 1, 4.0], peak = 1.0, useSupport = true, useHeatPort = true);
  Heat.HeatCapacitor cal(C = 1.0, T(start = 300.0, fixed = true));
equation
  connect(disk1.flange_b, contact.flange_a);
  connect(disk2.flange_a, contact.support);
  connect(contact.heatPort, cal.port);
end CoaxialDiskBearingProbe;
""",
        encoding="utf8",
    )
    with open_model("CoaxialDiskBearingProbe", [mo_bf], out) as m_bf:
        inst_bf = export_energy_instance(m_bf, "CoaxialDiskBearingProbe", out / "inst_bf.json")
        mat_bf = out / "bf.mat"
        m_bf.setSimulationOptions(stopTime=3.0, stepSize=0.001, tolerance=1e-10)
        m_bf.simulate(resultfile=mat_bf)
        require_coverage(read_trajectory(mat_bf)[0], 3.0, 0.001, "bearing friction ledger")
        led_bf = run_qualified_ledger(mat_bf, inst_bf, "CoaxialDiskBearingProbe", energy_tol=1e-3)
        print("  BearingFriction(useSupport=true) ledger probe:", led_bf)


if __name__ == "__main__":
    out_dir = Path(sys.argv[1]).resolve()
    for test_case in (
        test_p1_block_on_free_wedge,
        test_p2_incline_backspin_sphere,
        test_p3_twin_string_cut_rod,
        test_p4_conical_rotating_rod,
        test_p5_constant_power_friction_drive,
        test_p6_coaxial_disk_clutch,
    ):
        try:
            test_case(out_dir)
        except (ModelicaSystemError, OSError, RuntimeError) as exc:
            raise RuntimeError(f"{test_case.__name__}: verification incomplete: {exc}") from exc
    print("\nALL 6 BATCH 2 SURVEY INVESTIGATIONS VERIFIED!")
