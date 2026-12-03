"""Qualification harness for Sollab.Mechanics.GuideFriction.

Verifies on the active OpenModelica runtime (1.28-dev default, or 1.27.1 via SOLLAB_OMHOME):
  1. Trajectory-level equivalence with hand-wired Prismatic + Brake cookbook models
     across 7 scenarios (zero hand-written EOM in test models):
       - fixed incline stick & slip on both sides of tan(theta) = mu_s (+ locate bracket)
       - moving free wedge
       - rotating planar guide (live rotating frame_a.phi(t) > 90 deg)
       - stacked two-interface block on plank (stick-plank and dual-slip -> lock -> arrest)
       - left-side (+1) and right-side (-1) support signs (reversed incline rail + ceiling press)
       - rough -> smooth switch (BooleanStep time switch + incline position switch)
       - lift-off refusal (init, runtime assert, runtime terminate, and indicator-only)
  2. Independent closed-form analytical oracles with relative tolerances for 5 scenarios.
  3. energy_ledger closure across multi-body / multi-interface / heatPort / rough-switch models.

Usage:
  python experiments/guide-friction/verify.py [scratch_dir]
"""
import math
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.interpolate import interp1d

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))

from native_run import build_models, locate
from sollab_analysis import energy_ledger, export_energy_instance, open_model

SUITE = HERE / "GuideFrictionSuite.mo"


def _interp_on_grid(t_src, y_src, t_dst):
    _, uniq = np.unique(t_src, return_index=True)
    return interp1d(t_src[uniq], y_src[uniq], kind="linear", bounds_error=False, fill_value="extrapolate")(t_dst)


def assert_equiv(label, res_gf, res_raw, mapping, *, rtol=1e-5, atol=1e-6, skip_t0=False, exclude_windows=()):
    """Compare GuideFriction and hand-wired raw trajectories on a common interior grid."""
    t_g, t_r = res_gf.time, res_raw.time
    t_lo = max(float(t_g[0]), float(t_r[0]))
    t_hi = min(float(t_g[-1]), float(t_r[-1]))
    mask = (t_g >= t_lo) & (t_g <= t_hi)
    if skip_t0:
        mask &= t_g > 1e-6
    for w_lo, w_hi in exclude_windows:
        mask &= ~((t_g >= w_lo) & (t_g <= w_hi))
    t_eval = t_g[mask]
    assert t_eval.size > 20, f"{label}: insufficient overlap samples"

    max_rel = 0.0
    for gf_col, raw_col in mapping:
        y_g = res_gf.read(gf_col)[mask]
        y_r = _interp_on_grid(t_r, res_raw.read(raw_col), t_eval)
        scale = max(float(np.max(np.abs(y_r))), float(np.max(np.abs(y_g))), 1.0)
        err = float(np.max(np.abs(y_g - y_r)))
        rel = err / scale
        max_rel = max(max_rel, rel)
        assert err <= atol + rtol * scale, (
            f"{label}: {gf_col} vs {raw_col} diverged: max|diff|={err:.3e}, scale={scale:.3e}, rel={rel:.3e}"
        )
    return max_rel


def assert_rel_close(label, actual, expected, *, rtol, scale=None):
    actual_a = np.asarray(actual, dtype=float)
    expected_a = np.asarray(expected, dtype=float)
    ref_scale = float(scale) if scale is not None else float(np.max(np.abs(expected_a)))
    assert ref_scale > 0.0, f"{label}: relative tolerance requires positive physical scale"
    err = float(np.max(np.abs(actual_a - expected_a)))
    rel = err / ref_scale
    assert rel <= rtol, f"{label}: max|err|={err:.3e}, scale={ref_scale:.3e}, rel={rel:.3e} > rtol={rtol:g}"
    return rel


def check_incline(build, out):
    print("\n=== 1. Incline Stick/Slip, Locate Bracket, Right-Side Flip & Equivalence ===")
    m, g, mu_s, mu_k, s0 = 2.0, 9.81, 0.45, 0.25, 3.0
    theta_crit = math.atan(mu_s)

    # 1a. Stick side: tan(theta) = 0.365 < mu_s = 0.45
    th_stick = 0.35
    r_gf_st = build.run(
        "inc_stick_gf", model="InclineGF", params={"theta": th_stick},
        witness={"guide.N": lambda p: (m * g * math.cos(p["theta"]), 1e-6 * m * g)},
    )
    r_raw_st = build.run("inc_stick_raw", model="InclineRaw", params={"theta": th_stick})
    rel_eq_st = assert_equiv("incline-stick", r_gf_st, r_raw_st, [
        ("guide.s", "rail.s"), ("guide.v", "rail.v"), ("guide.a", "rail.a"),
        ("guide.N", "N"), ("guide.f_friction", "f_friction"),
        ("guide.lossPower", "brake.lossPower"), ("cal.T", "cal.T"),
    ])
    assert_rel_close("incline-stick N", r_gf_st.read("guide.N"), m * g * math.cos(th_stick), rtol=1e-7)
    assert_rel_close("incline-stick f", r_gf_st.read("guide.f_friction"), m * g * math.sin(th_stick), rtol=1e-7)
    assert_rel_close("incline-stick s", r_gf_st.read("guide.s"), s0, rtol=1e-9, scale=s0)
    assert np.all(np.round(r_gf_st.read("guide.mode")) == 0)
    assert float(np.max(np.abs(r_gf_st.read("guide.lossPower")))) <= 1e-12

    # 1b. Slip side: tan(theta) = 0.613 > mu_s = 0.45
    th_slip = 0.55
    r_gf_sl = build.run(
        "inc_slip_gf", model="InclineGF", params={"theta": th_slip},
        witness={"guide.N": lambda p: (m * g * math.cos(p["theta"]), 1e-6 * m * g)},
    )
    r_raw_sl = build.run("inc_slip_raw", model="InclineRaw", params={"theta": th_slip})
    rel_eq_sl = assert_equiv("incline-slip", r_gf_sl, r_raw_sl, [
        ("guide.s", "rail.s"), ("guide.v", "rail.v"), ("guide.a", "rail.a"),
        ("guide.N", "N"), ("guide.f_friction", "f_friction"),
        ("guide.lossPower", "brake.lossPower"), ("cal.T", "cal.T"),
    ])
    t = r_gf_sl.time
    a_exp = -g * (math.sin(th_slip) - mu_k * math.cos(th_slip))
    N_exp = m * g * math.cos(th_slip)
    f_exp = mu_k * N_exp
    v_exp = a_exp * t
    s_exp = s0 + 0.5 * a_exp * t**2
    P_exp = f_exp * np.abs(v_exp)
    Q_exp = 0.5 * f_exp * abs(a_exp) * t**2
    r_N = assert_rel_close("incline-slip N", r_gf_sl.read("guide.N"), N_exp, rtol=1e-7)
    r_f = assert_rel_close("incline-slip f", r_gf_sl.read("guide.f_friction"), f_exp, rtol=1e-7)
    r_a = assert_rel_close("incline-slip a", r_gf_sl.read("guide.a")[t > 1e-6], a_exp, rtol=1e-7)
    r_s = assert_rel_close("incline-slip s", r_gf_sl.read("guide.s"), s_exp, rtol=1e-6)
    r_v = assert_rel_close("incline-slip v", r_gf_sl.read("guide.v"), v_exp, rtol=1e-6)
    r_P = assert_rel_close("incline-slip lossPower", r_gf_sl.read("guide.lossPower"), P_exp, rtol=1e-6)
    r_Q = assert_rel_close("incline-slip heat", r_gf_sl.read("cal.T") - 300.0, Q_exp, rtol=1e-6)
    assert np.all(np.round(r_gf_sl.read("guide.mode")[t > 1e-3]) == -1)

    # 1c. Right-side support invariance: r = {-1, 0}, supportSide = -1 produces identical world motion & N
    r_right = build.run("inc_right_gf", model="InclineRightSideGF", params={"theta": th_slip})
    rel_world = assert_equiv("incline-right-side-world", r_right, r_gf_sl, [
        ("blockBody.r[1]", "blockBody.r[1]"),
        ("blockBody.r[2]", "blockBody.r[2]"),
        ("guide.N", "guide.N"),
        ("guide.lossPower", "guide.lossPower"),
        ("cal.T", "cal.T"),
    ])
    # Flipped local coordinates: s_right == -s_left, v_right == -v_left, f_right == -f_left
    assert_rel_close("right-side flipped s", r_right.read("guide.s"), -s_exp, rtol=1e-6)
    assert_rel_close("right-side flipped f", r_right.read("guide.f_friction"), -f_exp, rtol=1e-7)

    # 1d. Locate theta* = atan(mu_s) using runtime -override
    counter = [0]
    def probe_theta(th):
        counter[0] += 1
        return build.run(
            f"inc_loc_{counter[0]}", model="InclineGF", params={"theta": th},
            observables=("guide.s", "guide.v"),
            witness={"guide.N": lambda p: (m * g * math.cos(p["theta"]), 1e-6 * m * g)},
        )

    loc = locate(
        probe_theta, 0.35, 0.50,
        expect_low=lambda r: abs(float(r.data["guide.s"][-1]) - s0) < 1e-5,
        expect_high=lambda r: float(r.data["guide.s"][-1]) - s0 < -1e-3,
        tol=1e-4,
    )
    assert loc.low <= theta_crit <= loc.high, f"theta_crit={theta_crit} outside [{loc.low}, {loc.high}]"
    print(
        f"  [PASS] stick eq={rel_eq_st:.2e}, slip eq={rel_eq_sl:.2e}, right-side world eq={rel_world:.2e}; "
        f"oracle rel<=max({max(r_N, r_f, r_a, r_s, r_v, r_P, r_Q):.2e}); "
        f"locate theta* in [{loc.low:.6f}, {loc.high:.6f}] (exact {theta_crit:.6f}, {loc.runs} runs)"
    )

    # 1e. energy_ledger closure (with HeatCapacitor)
    with open_model("GuideFrictionSuite.InclineGF", [SUITE], out / "led_inc") as mod:
        inst = export_energy_instance(mod, "GuideFrictionSuite.InclineGF", out / "inc.instance.json")
        mod.setSimulationOptions(stopTime=0.8, stepSize=0.002, tolerance=1e-10)
        mat = out / "inc_led.mat"
        mod.simulate(resultfile=str(mat))
    led = energy_ledger(mat, inst, energy_tol=1e-5)
    assert led.audited_equations == ()
    print(f"  [PASS] InclineGF energy_ledger max|res|={np.max(np.abs(led.residual)):.2e} J, Q={led.thermal[-1]:.4f} J")


def check_moving_wedge(build, out):
    print("\n=== 2. Moving Free Wedge: Closed-Form Oracle, Equivalence & Ledger ===")
    M, m, g, th, mu_k = 4.0, 1.5, 9.81, 0.60, 0.20
    r_gf = build.run("wedge_gf", model="MovingWedgeGF")
    r_raw = build.run("wedge_raw", model="MovingWedgeRaw")
    rel_eq = assert_equiv("moving-wedge", r_gf, r_raw, [
        ("wedgeRail.s", "wedgeRail.s"), ("wedgeRail.v", "wedgeRail.v"),
        ("slopeGuide.s", "slopeRail.s"), ("slopeGuide.v", "slopeRail.v"),
        ("slopeGuide.N", "N"), ("slopeGuide.f_friction", "f_friction"),
        ("slopeGuide.lossPower", "brake.lossPower"),
    ])
    t = r_gf.time
    D_w = M + m * math.sin(th) * (math.sin(th) - mu_k * math.cos(th))
    N_exp = M * m * g * math.cos(th) / D_w
    A_w_exp = -m * g * math.cos(th) * (math.sin(th) - mu_k * math.cos(th)) / D_w
    a_rel_exp = g * (math.sin(th) - mu_k * math.cos(th)) * (M + m) / D_w
    f_exp = -mu_k * N_exp

    mask = t > 1e-6
    r_N = assert_rel_close("wedge N", r_gf.read("slopeGuide.N")[mask], N_exp, rtol=1e-7)
    r_Aw = assert_rel_close("wedge A_w", r_gf.read("wedgeRail.a")[mask], A_w_exp, rtol=1e-7)
    r_ar = assert_rel_close("wedge a_rel", r_gf.read("slopeGuide.a")[mask], a_rel_exp, rtol=1e-7)
    r_f = assert_rel_close("wedge f_friction", r_gf.read("slopeGuide.f_friction")[mask], f_exp, rtol=1e-7)
    r_sr = assert_rel_close("wedge s_rel", r_gf.read("slopeGuide.s"), 0.5 * a_rel_exp * t**2, rtol=1e-6)
    # Horizontal linear momentum conservation: M * v_wx + m * v_bx == 0
    P_x = M * r_gf.read("wedgeBody.v[1]") + m * r_gf.read("blockBody.v[1]")
    p_scale = m * abs(a_rel_exp) * float(t[-1])
    r_Px = assert_rel_close("wedge P_x", P_x, 0.0, rtol=1e-8, scale=p_scale)

    with open_model("GuideFrictionSuite.MovingWedgeGF", [SUITE], out / "led_wedge") as mod:
        inst = export_energy_instance(mod, "GuideFrictionSuite.MovingWedgeGF", out / "wedge.instance.json")
        mod.setSimulationOptions(stopTime=0.8, stepSize=0.002, tolerance=1e-10)
        mat = out / "wedge_led.mat"
        mod.simulate(resultfile=str(mat))
    led = energy_ledger(mat, inst, energy_tol=1e-5)
    assert led.audited_equations == ()
    print(
        f"  [PASS] eq={rel_eq:.2e}; oracle rel<=max({max(r_N, r_Aw, r_ar, r_f, r_sr, r_Px):.2e}); "
        f"N={N_exp:.4f} N, A_w={A_w_exp:.4f} m/s^2, a_rel={a_rel_exp:.4f} m/s^2; "
        f"ledger max|res|={np.max(np.abs(led.residual)):.2e} J"
    )


def check_rotating_guide(build):
    print("\n=== 3. Rotating Planar Guide: Live Normal, Closed-Form Exponential Oracle & Equivalence ===")
    omega, mu_k, m, r0, v0 = 2.0, 0.25, 1.5, 0.5, 0.4
    r_gf = build.run("rot_gf", model="RotatingGuideGF")
    r_raw = build.run("rot_raw", model="RotatingGuideRaw")
    rel_eq = assert_equiv("rotating-guide", r_gf, r_raw, [
        ("arm.s", "arm.s"), ("arm.v", "arm.v"), ("arm.a", "arm.a"),
        ("arm.N", "N"), ("arm.f_friction", "f_friction"),
        ("arm.lossPower", "brake.lossPower"),
        ("bead.r[1]", "bead.r[1]"), ("bead.r[2]", "bead.r[2]"),
    ])
    t = r_gf.time
    phi = r_gf.read("hub.phi")
    assert float(phi[-1]) > math.pi / 2.0, f"Expected guide to rotate > 90 deg, got {math.degrees(phi[-1]):.1f} deg"
    # Exact solution of r_ddot + 2*mu_k*omega*r_dot - omega^2*r = 0
    lam1 = omega * (-mu_k + math.sqrt(mu_k**2 + 1.0))
    lam2 = omega * (-mu_k - math.sqrt(mu_k**2 + 1.0))
    c1 = (v0 - lam2 * r0) / (lam1 - lam2)
    c2 = (lam1 * r0 - v0) / (lam1 - lam2)
    r_exp = c1 * np.exp(lam1 * t) + c2 * np.exp(lam2 * t)
    v_exp = c1 * lam1 * np.exp(lam1 * t) + c2 * lam2 * np.exp(lam2 * t)
    N_exp = 2.0 * m * omega * v_exp
    f_exp = -mu_k * N_exp

    r_r = assert_rel_close("rot r(t)", r_gf.read("arm.s"), r_exp, rtol=1e-6)
    r_v = assert_rel_close("rot v(t)", r_gf.read("arm.v"), v_exp, rtol=1e-6)
    r_N = assert_rel_close("rot N(t)", r_gf.read("arm.N"), N_exp, rtol=1e-6)
    r_f = assert_rel_close("rot f(t)", r_gf.read("arm.f_friction"), f_exp, rtol=1e-6)
    # Check live unit normal vector n0 == (-sin(phi), cos(phi))
    assert_rel_close("rot n0[1]", r_gf.read("arm.n0[1]"), -np.sin(phi), rtol=1e-9, scale=1.0)
    assert_rel_close("rot n0[2]", r_gf.read("arm.n0[2]"), np.cos(phi), rtol=1e-9, scale=1.0)
    print(
        f"  [PASS] rotated to {math.degrees(float(phi[-1])):.1f} deg; eq={rel_eq:.2e}; "
        f"oracle rel<=max({max(r_r, r_v, r_N, r_f):.2e}); r_end={r_exp[-1]:.4f} m, N_end={N_exp[-1]:.4f} N"
    )


def check_block_on_plank(build, out):
    print("\n=== 4. Block on Plank (Two Interfaces): Stick-Plank, Dual-Slip->Lock->Arrest, Equivalence & Ledger ===")
    g = 9.81

    # 4a. Dual-slip -> lock -> arrest (default params: M=1, m=2, mu1=0.12/0.10, mu2=0.50/0.50, v0=3.0)
    M, m, mu_k1, mu_k2, v0 = 1.0, 2.0, 0.10, 0.50, 3.0
    r_gf = build.run("plank_dual_gf", model="BlockOnPlankGF")
    r_raw = build.run("plank_dual_raw", model="BlockOnPlankRaw")
    t_lock = M * v0 / ((M + m) * (mu_k2 - mu_k1) * g)
    a_plank1 = (mu_k2 * m - mu_k1 * (M + m)) * g / M
    a_block1 = -mu_k2 * g
    v_lock = a_plank1 * t_lock
    t_rest = t_lock + v_lock / (mu_k1 * g)

    rel_eq = assert_equiv(
        "plank-dual", r_gf, r_raw,
        [
            ("floorGuide.s", "floorRail.s"), ("floorGuide.v", "floorRail.v"),
            ("topGuide.s", "topRail.s"), ("topGuide.v", "topRail.v"),
            ("floorGuide.N", "N1"), ("topGuide.N", "N2"),
            ("floorGuide.f_friction", "f1"), ("topGuide.f_friction", "f2"),
        ],
        exclude_windows=[(t_lock - 0.005, t_lock + 0.005), (t_rest - 0.005, t_rest + 0.005)],
    )
    t = r_gf.time
    p1 = (t > 0.01) & (t < t_lock - 0.01)
    p2 = (t > t_lock + 0.01) & (t < t_rest - 0.01)
    p3 = t > t_rest + 0.02
    assert np.count_nonzero(p1) > 10 and np.count_nonzero(p2) > 10 and np.count_nonzero(p3) > 10

    r_n1 = assert_rel_close("plank N1", r_gf.read("floorGuide.N"), (M + m) * g, rtol=1e-7)
    r_n2 = assert_rel_close("plank N2", r_gf.read("topGuide.N"), m * g, rtol=1e-7)
    r_a1 = assert_rel_close("plank p1 a_plank", r_gf.read("floorGuide.a")[p1], a_plank1, rtol=1e-6)
    r_a2 = assert_rel_close("plank p1 a_block", r_gf.read("topBlock.a[1]")[p1], a_block1, rtol=1e-6)
    r_vp2 = assert_rel_close("plank p2 v_common", r_gf.read("floorGuide.v")[p2], v_lock - mu_k1 * g * (t[p2] - t_lock), rtol=1e-5, scale=v0)
    assert np.all(np.round(r_gf.read("topGuide.mode")[p2]) == 0)
    assert np.all(np.round(r_gf.read("floorGuide.mode")[p2]) == 1)
    r_srel = assert_rel_close("plank locked s_rel", r_gf.read("topGuide.s")[p3], 0.5 * v0 * t_lock, rtol=1e-5)
    assert float(np.max(np.abs(r_gf.read("floorGuide.v")[p3]))) <= 1e-6 * v0
    assert float(np.max(np.abs(r_gf.read("topGuide.v")[p3]))) <= 1e-6 * v0

    # 4b. High floor friction: plank stays stuck while block decelerates to rest on plank
    r_st_gf = build.run("plank_stick_gf", model="BlockOnPlankGF", params={"M_plank": 2.0, "m_block": 1.0, "mu_s1": 0.40, "mu_k1": 0.30, "mu_s2": 0.40, "mu_k2": 0.40, "v0": 2.0})
    r_st_raw = build.run("plank_stick_raw", model="BlockOnPlankRaw", params={"M_plank": 2.0, "m_block": 1.0, "mu_s1": 0.40, "mu_k1": 0.30, "mu_s2": 0.40, "mu_k2": 0.40, "v0": 2.0})
    t_stop = 2.0 / (0.40 * g)
    rel_eq_st = assert_equiv(
        "plank-stick", r_st_gf, r_st_raw,
        [("floorGuide.s", "floorRail.s"), ("topGuide.s", "topRail.s"), ("topGuide.v", "topRail.v"), ("floorGuide.f_friction", "f1")],
        exclude_windows=[(t_stop - 0.005, t_stop + 0.005)],
    )
    assert np.all(np.round(r_st_gf.read("floorGuide.mode")) == 0)
    assert_rel_close("plank-stick final s", r_st_gf.read("topGuide.s")[-1], 2.0**2 / (2.0 * 0.40 * g), rtol=1e-5)

    # 4c. energy_ledger across BOTH GuideFriction instances (all initial KE -> heat)
    with open_model("GuideFrictionSuite.BlockOnPlankGF", [SUITE], out / "led_plank") as mod:
        inst = export_energy_instance(mod, "GuideFrictionSuite.BlockOnPlankGF", out / "plank.instance.json")
        mod.setSimulationOptions(stopTime=2.2, stepSize=0.001, tolerance=1e-10)
        mat = out / "plank_led.mat"
        mod.simulate(resultfile=str(mat))
    led = energy_ledger(mat, inst, energy_tol=5e-4)
    assert led.audited_equations == ()
    KE0 = 0.5 * m * v0**2
    r_heat = assert_rel_close("plank total heat == KE0", led.heat[-1], KE0, rtol=1e-4)
    print(
        f"  [PASS] dual eq={rel_eq:.2e}, stick-plank eq={rel_eq_st:.2e}; "
        f"t_lock={t_lock:.4f} s, t_rest={t_rest:.4f} s; oracle rel<=max({max(r_n1, r_n2, r_a1, r_a2, r_vp2, r_srel, r_heat):.2e}); "
        f"2-interface ledger max|res|={np.max(np.abs(led.residual)):.2e} J, Q={led.heat[-1]:.4f}/{KE0:.4f} J"
    )


def check_ceiling_right_side(build):
    print("\n=== 5. Right-Side Support Sign (Ceiling Pressed Block): Oracle & Equivalence ===")
    m, g, F_up, mu_k, v0 = 1.0, 9.81, 25.0, 0.25, 4.0
    r_gf = build.run("ceil_gf", model="CeilingPressGF")
    r_raw = build.run("ceil_raw", model="CeilingPressRaw")
    N_exp = F_up - m * g
    a_exp = -mu_k * N_exp / m
    t_stop = v0 / abs(a_exp)
    rel_eq = assert_equiv(
        "ceiling-press", r_gf, r_raw,
        [("guide.s", "rail.s"), ("guide.v", "rail.v"), ("guide.N", "N"), ("guide.f_friction", "f_friction")],
        exclude_windows=[(t_stop - 0.005, t_stop + 0.005)],
    )
    t = r_gf.time
    slip = (t > 1e-4) & (t < t_stop - 0.01)
    r_N = assert_rel_close("ceiling N", r_gf.read("guide.N"), N_exp, rtol=1e-7)
    r_a = assert_rel_close("ceiling a", r_gf.read("guide.a")[slip], a_exp, rtol=1e-6)
    r_f = assert_rel_close("ceiling f", r_gf.read("guide.f_friction")[slip], -mu_k * N_exp, rtol=1e-6)
    assert_rel_close("ceiling n0", r_gf.read("guide.n0[2]"), -1.0, rtol=1e-12, scale=1.0)
    print(
        f"  [PASS] eq={rel_eq:.2e}; N={N_exp:.4f} N (downward n0={{0,-1}}), a={a_exp:.4f} m/s^2; "
        f"oracle rel<=max({max(r_N, r_a, r_f):.2e})"
    )


def check_rough_to_smooth(build, out):
    print("\n=== 6. Rough -> Smooth Switch (Time Step & Position Trigger): Oracle, Equivalence & Ledger ===")
    # 6a. Time-triggered BooleanStep
    m, g, mu_k, v0, t_sw = 2.0, 9.81, 0.25, 5.0, 0.5
    r_gf = build.run("r2s_step_gf", model="RoughToSmoothStepGF")
    r_raw = build.run("r2s_step_raw", model="RoughToSmoothStepRaw")
    rel_eq_t = assert_equiv(
        "rough-to-smooth-step", r_gf, r_raw,
        [("guide.s", "rail.s"), ("guide.v", "rail.v"), ("guide.N", "N"),
         ("guide.f_friction", "f_friction"), ("guide.lossPower", "brake.lossPower")],
        exclude_windows=[(t_sw - 0.005, t_sw + 0.005)],
    )
    t = r_gf.time
    pre = t < t_sw - 0.005
    post = t > t_sw + 0.005
    v_sw = v0 - mu_k * g * t_sw
    s_sw = v0 * t_sw - 0.5 * mu_k * g * t_sw**2
    r_vpre = assert_rel_close("r2s pre v", r_gf.read("guide.v")[pre], v0 - mu_k * g * t[pre], rtol=1e-6, scale=v0)
    r_vpost = assert_rel_close("r2s post v", r_gf.read("guide.v")[post], v_sw, rtol=1e-6, scale=v0)
    r_spost = assert_rel_close("r2s post s", r_gf.read("guide.s")[post], s_sw + v_sw * (t[post] - t_sw), rtol=1e-6)
    assert_rel_close("r2s N", r_gf.read("guide.N"), m * g, rtol=1e-7)
    assert float(np.max(np.abs(r_gf.read("guide.f_friction")[post]))) <= 1e-12
    assert float(np.max(np.abs(r_gf.read("guide.lossPower")[post]))) <= 1e-12
    assert np.all(np.round(r_gf.read("guide.mode")[post]) == 2)

    # 6b. Position-triggered on incline
    th, mu_k_p, L_r = 0.55, 0.20, 1.2
    a1 = g * (math.sin(th) - mu_k_p * math.cos(th))
    a2 = g * math.sin(th)
    t_pos_sw = math.sqrt(2.0 * L_r / a1)
    r_pg = build.run("r2s_pos_gf", model="RoughToSmoothPosGF")
    r_pr = build.run("r2s_pos_raw", model="RoughToSmoothPosRaw")
    rel_eq_p = assert_equiv(
        "rough-to-smooth-pos", r_pg, r_pr,
        [("guide.s", "rail.s"), ("guide.v", "rail.v"), ("guide.N", "N"),
         ("guide.f_friction", "f_friction"), ("guide.lossPower", "brake.lossPower")],
        exclude_windows=[(t_pos_sw - 0.005, t_pos_sw + 0.005)],
    )
    tp = r_pg.time
    pre_p = (tp > 1e-4) & (tp < t_pos_sw - 0.01)
    post_p = tp > t_pos_sw + 0.01
    r_a1p = assert_rel_close("r2s-pos a1", r_pg.read("guide.a")[pre_p], a1, rtol=1e-6)
    r_a2p = assert_rel_close("r2s-pos a2", r_pg.read("guide.a")[post_p], a2, rtol=1e-6)
    assert np.all(np.round(r_pg.read("guide.mode")[post_p]) == 2)
    assert float(np.max(np.abs(r_pg.read("guide.lossPower")[post_p]))) <= 1e-12

    # 6c. energy_ledger closure for BooleanStep rough -> smooth (zero audited equations)
    with open_model("GuideFrictionSuite.RoughToSmoothStepGF", [SUITE], out / "led_r2s") as mod:
        inst = export_energy_instance(mod, "GuideFrictionSuite.RoughToSmoothStepGF", out / "r2s.instance.json")
        mod.setSimulationOptions(stopTime=1.0, stepSize=0.001, tolerance=1e-10)
        mat = out / "r2s_led.mat"
        mod.simulate(resultfile=str(mat))
    led = energy_ledger(mat, inst, energy_tol=1e-4)
    assert led.audited_equations == ()
    print(
        f"  [PASS] step eq={rel_eq_t:.2e}, pos eq={rel_eq_p:.2e}; "
        f"oracle rel<=max({max(r_vpre, r_vpost, r_spost, r_a1p, r_a2p):.2e}); "
        f"t_pos_sw={t_pos_sw:.4f} s; ledger max|res|={np.max(np.abs(led.residual)):.2e} J"
    )


def check_liftoff(build):
    print("\n=== 7. Lift-Off Refusal (Init, Runtime Assert, Terminate, Indicator Equivalence) ===")
    t_lo_exp = 9.81 / 20.0

    # 7a. Init refusal (supportSide=-1 under gravity alone)
    r_init = build.run("lo_init", model="LiftOffInitGF", allow_fail=True)
    assert r_init.returncode != 0, "Expected non-zero exit on init lift-off refusal"
    assert "initLiftGuide" in r_init.log, f"Missing instance name in init refusal log:\n{r_init.log}"

    # 7b. Runtime fail-closed assert (default)
    r_assert = build.run("lo_assert", model="LiftOffAssertGF", allow_fail=True)
    assert r_assert.returncode != 0, "Expected non-zero exit on runtime lift-off assert"
    assert "rampLiftGuide" in r_assert.log, f"Missing instance name in runtime refusal log:\n{r_assert.log}"

    # 7c. Runtime clean terminate (stopOnRefusal = true)
    r_term = build.run("lo_term", model="LiftOffTermGF", event="termLiftGuide")
    r_tlo = assert_rel_close("liftoff term time", r_term.stop_time, t_lo_exp, rtol=1e-5)

    # 7d. Indicator-only mode matches hand-wired Brake (mode == Free, f == 0) past lift-off
    r_ind = build.run("lo_ind_gf", model="LiftOffIndicatorGF")
    r_raw = build.run("lo_ind_raw", model="LiftOffIndicatorRaw")
    rel_eq = assert_equiv(
        "liftoff-indicator", r_ind, r_raw,
        [("indLiftGuide.s", "rail.s"), ("indLiftGuide.v", "rail.v"),
         ("indLiftGuide.N", "N"), ("indLiftGuide.f_friction", "f_friction"),
         ("indLiftGuide.lossPower", "brake.lossPower")],
        exclude_windows=[(t_lo_exp - 0.005, t_lo_exp + 0.005)],
    )
    assert int(round(r_ind.read("indLiftGuide.liftOff")[-1])) == 1
    assert int(round(r_ind.read("indLiftGuide.refusedLiftOff")[-1])) == 1
    assert_rel_close("liftoff indicator t_liftOff", r_ind.read("indLiftGuide.t_liftOff")[-1], t_lo_exp, rtol=1e-5)
    post = r_ind.time > t_lo_exp + 0.01
    assert np.all(np.round(r_ind.read("indLiftGuide.mode")[post]) == 2)
    assert float(np.max(np.abs(r_ind.read("indLiftGuide.f_friction")[post]))) <= 1e-12
    print(
        f"  [PASS] init assert (rc={r_init.returncode}, names initLiftGuide), "
        f"runtime assert (rc={r_assert.returncode}, names rampLiftGuide), "
        f"terminate t={r_term.stop_time:.6f} s (rel={r_tlo:.2e}, names termLiftGuide), "
        f"indicator eq={rel_eq:.2e}"
    )


def main():
    out = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="guide-friction-qual-"))
    out.mkdir(parents=True, exist_ok=True)
    print("Qualification scratch directory:", out, flush=True)

    # Build fast-horizon models (stop = 1.0 s) and longer block-on-plank models (stop = 2.2 s)
    fast_specs = [
        ("GuideFrictionSuite.InclineGF", "InclineGF"),
        ("GuideFrictionSuite.InclineRaw", "InclineRaw"),
        ("GuideFrictionSuite.InclineRightSideGF", "InclineRightSideGF"),
        ("GuideFrictionSuite.MovingWedgeGF", "MovingWedgeGF"),
        ("GuideFrictionSuite.MovingWedgeRaw", "MovingWedgeRaw"),
        ("GuideFrictionSuite.RotatingGuideGF", "RotatingGuideGF"),
        ("GuideFrictionSuite.RotatingGuideRaw", "RotatingGuideRaw"),
        ("GuideFrictionSuite.CeilingPressGF", "CeilingPressGF"),
        ("GuideFrictionSuite.CeilingPressRaw", "CeilingPressRaw"),
        ("GuideFrictionSuite.RoughToSmoothStepGF", "RoughToSmoothStepGF"),
        ("GuideFrictionSuite.RoughToSmoothStepRaw", "RoughToSmoothStepRaw"),
        ("GuideFrictionSuite.RoughToSmoothPosGF", "RoughToSmoothPosGF"),
        ("GuideFrictionSuite.RoughToSmoothPosRaw", "RoughToSmoothPosRaw"),
        ("GuideFrictionSuite.LiftOffAssertGF", "LiftOffAssertGF"),
        ("GuideFrictionSuite.LiftOffTermGF", "LiftOffTermGF"),
        ("GuideFrictionSuite.LiftOffInitGF", "LiftOffInitGF"),
        ("GuideFrictionSuite.LiftOffIndicatorGF", "LiftOffIndicatorGF"),
        ("GuideFrictionSuite.LiftOffIndicatorRaw", "LiftOffIndicatorRaw"),
    ]
    plank_specs = [
        ("GuideFrictionSuite.BlockOnPlankGF", "BlockOnPlankGF"),
        ("GuideFrictionSuite.BlockOnPlankRaw", "BlockOnPlankRaw"),
    ]
    b_fast = build_models(fast_specs, [SUITE], out=out / "fast", stop=1.0, intervals=500, tol=1e-10)
    b_plank = build_models(plank_specs, [SUITE], out=out / "plank", stop=2.2, intervals=1100, tol=1e-10)

    check_incline(b_fast, out)
    check_moving_wedge(b_fast, out)
    check_rotating_guide(b_fast)
    check_block_on_plank(b_plank, out)
    check_ceiling_right_side(b_fast)
    check_rough_to_smooth(b_fast, out)
    check_liftoff(b_fast)

    print("\nALL 7 GUIDE-FRICTION QUALIFICATION SUITES PASSED!")


if __name__ == "__main__":
    main()
