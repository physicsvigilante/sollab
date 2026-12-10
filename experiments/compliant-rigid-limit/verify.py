"""Self-cleaning native OMC 1.28-dev qualification suite for compliant contact & rigid-limit convergence.

Covers:
  tools/compliant_contact.py (exact clipped KV calibration + 3-gate rigid-limit auditor)
  Sollab.Mechanics.CompliantStop1D (untouched)
  CurvedContactV1C.SplineRollerCoaster2D (untouched, qualified externally)

Suites:
  0. Adversarial Unit Regressions for tools/compliant_contact.py:
     - Extreme-scale & near-elastic calibration (1e-200, nextafter(1,0), 1e308, 2e180, ElastoGap 1e5).
     - Onset-bracket pulse coverage & present-only scheduled interior counts.
     - Sub-grid _window_impulse integration, missing-signal & NaN-tolerance refusals.
     - Gate 1 confounded-refinement refusal & event-signature flip detection.
     - Gate 2 slow power-law (c^-0.1), logarithmic divergence, oscillation, growth, unequal-ratio
       O(c^-0.5) pass, and unbudgeted-contact / typo-curvature refusals.
     - Gate 3 three-way unresolved separation (INCONCLUSIVE_WITHIN_PATH_UNCERTAINTY), cross-gate
       tolerance refusal (PATH_UNQUALIFIED), and single-path multi-contact guard (RATIO_UNEXPLORED).

  1. Isolated & Constrained Restitution Calibration (+ MSL ElastoGap Contrast):
     - Isolated 1-D CompliantStop1D impact across underdamped (zeta=0.25, interior N_max),
       crossover (zeta=0.50), critical (zeta=1.0, e=e^-2), and overdamped (zeta=3.0, onset N_max),
       verifying e, t_force_release, t_clearance = t_force_release + 2*zeta/omega0, delta_max,
       delta_sep, N_max, impulse, and clipped-unloading heat 0.5*c*delta_sep^2 (exact sampled
       conservation + <1% interpolated match to analytical release energy).
     - Near-critical Taylor seam continuity & small positive restitution inverse calibration.
     - Constrained hinged-rod impact calibrated via OMC operating_point -> mobility -> m_eff = 1/W_nn,
       verifying both achieved restitution and impulse J = m_eff*(1 + e)*v0.
     - MSL ElastoGap (n=1, symmetric clamp |f_d| <= |f_c|) native contrast at zeta=10.
     - External-load validity diagnostic on a low-speed gravity impact.

  2. Problem 76 (ThreeDisksThread) — Multi-Path Constitutive Comparison & Native Composition:
     - Built from reusable Sollab components (PointCirclePort + PointCirclePort(inside=true, R=L) +
       CompliantStop1D; zero hand-coded impulse algebra). Preserves both published singular targets
       (sequential elastic and simultaneous inextensible) as distinct physical idealizations without
       calling either "the" unique rigid answer, and evaluates 5 finite constitutive paths:
         (P_seq_el)  Finite disk-dominated elastic path (kT/kc = 1e-4, zc=zt=0) approaching the
                     published Problem 76 sequential elastic target (vyA=0, t_align=0.353553 s,
                     AB=AC=0.50 m at R->0, slack).
         (P_sim_el)  Finite thread-dominated path (kT/kc = 1e3, zc=0, zt=0.5) approaching the
                     simultaneous inextensible-thread target of ThreeDisksThread.mo (vyA=-2/7,
                     t_align=0.485940 s, AB=0.91197 m, AC=0.38781 m at R->0, taut, K/K0=1),
                     cross-checked against operating_point mobility & mech_sb.
         (P_seq_pl)  Finite disk-dominated damped-thread path (kT/kc = 1e-4, zc=0, zt=2.0, finite
                     isolated e~0.048) approaching the sequential plastic-thread target (K/K0=0.75).
         (P_eq_el)   Equal-stiffness elastic (kT/kc = 1, zt=0): converges to neither extreme (slack).
         (P_eq_dp)   Equal-stiffness damped (kT/kc = 1, zt=0.5): slack-and-resnap (K/K0=0.9023).
     - Finite-radius analytical correction at R_phys = 0.096 m and small-radius check at R_small =
       0.005 m (explicitly asserting delta_ab / R_small < 1%).
     - Gate 1-3 auditor independently qualifies each path (using Gate-1-checked finest records)
       and assigns CONVERGED_PATH_DEPENDENT across the 5 constitutive paths.
     - Plastic-plastic uniqueness control: full Gates 1-3 across kappa in {1e-3, 1, 1e3} at zeta=16
       returning CONVERGED_RIGID_LIKE on vyA, plus zeta=8->16 tightening against plastic_projection
       and mech_sb (exact vyA = 3*v0/7 = 0.857143 m/s).
     - Separate native ideal-thread comparator (PlanarRope + PointCirclePort + UnilateralStop1D(e=1, tau))
       refined in tau (1e-4 -> 1e-5 -> 1e-6), asserting rebound and ~10x O(tau) error reduction.

  3. SplineRollerCoaster2D — External Qualification of Unmodified Showcase & Ratio Sensitivity:
     - Verifies SplineRollerCoaster2D.mo is unmodified.
     - Negative control 1 (Gate 1): default cNorm=5e4, dt=0.004 vs dt=0.0005 fails pulse resolution
       (pair12 peak penetration shifts 11.4%: 4.23 -> 4.77 mm).
     - Negative control 2 (Gate 2): default cNorm=5e4 fails penetration budget (5.97% R > 2% R) and
       flips final disk ordering relative to stiff runs (c >= 1e6).
     - Negative control 3 (Gate 2): late multi-bounce ball1.r[1](2.0) fails tight ±0.01 m convergence
       with EVENT_REGIME_FLIP and signed-difference reversal, while coarser ordering b2 > b1 holds.
     - Companion ratio harness verified equivalent to unmodified SplineRollerCoaster2D at ratio=1.0
       (events, Px_tot, E_tot, penetrations, curvature-penetrations, and observables).
     - Gates 1-3 across cPair/cTrack in {0.25, 1.0, 2.5} (min(cTrack, cPair) in {1e6, 4e6, 1.6e7})
       with consistent causal windows across all gates and matched min_pulse_impulse=0.05: pre-strike
       approach t_pair12 (window [0.80, t_pair12 - 1e-4]) -> CONVERGED_RIGID_LIKE (at tol=8 ms);
       overlapping bowl-pinch [0.95, 1.20] J_pair12_1 & topology -> CONVERGED_PATH_DEPENDENT.

Follows assessments/STORAGE-RETENTION-POLICY.md: runs strictly inside tempfile.TemporaryDirectory()
with redirected TEMP/TMP so 0 generated build/MAT bytes remain on disk.
"""
from __future__ import annotations

import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
WORKSPACE = REPO.parent
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(WORKSPACE / "shared"))
sys.path.insert(0, str(WORKSPACE / ".assessment-refs" / "mech_sb" / "src"))

import compliant_contact as cc  # noqa: E402
import native_toolchain as nt  # noqa: E402
import sollab_analysis as sa  # noqa: E402
import unilateral_impact as ui  # noqa: E402
from sollab_scene_core import OmcResult  # noqa: E402
from physics_sandbox.impact import solve_constraint_activation_impulse  # noqa: E402

OMC = nt.OM / "bin" / "omc.exe"
SOLLAB_PKG = (REPO / "Sollab" / "package.mo").as_posix()
PM_PKG = nt.PM.as_posix()
RC_PKG = (REPO / "experiments" / "curved-contact-v1c" / "CurvedContactV1C" / "package.mo").as_posix()
RC_MO = REPO / "experiments" / "curved-contact-v1c" / "CurvedContactV1C" / "SplineRollerCoaster2D.mo"


def build_exe(
    td: Path,
    mo_code: str | None,
    model_name: str,
    prefix: str,
    *,
    extra_files: list[str] | None = None,
    stop_time: float = 1.0,
    intervals: int = 500,
    tolerance: float = 1e-10,
) -> Path:
    sub_tmp = td / f"tmp_{prefix}"
    sub_tmp.mkdir(exist_ok=True)
    env = nt.environment()
    env["TEMP"] = str(sub_tmp)
    env["TMP"] = str(sub_tmp)
    lines = [
        'loadModel(Modelica, {"4.1.0"});',
        f'loadFile("{PM_PKG}");',
        f'loadFile("{SOLLAB_PKG}");',
    ]
    for ef in extra_files or []:
        lines.append(f'loadFile("{ef}");')
    if mo_code is not None:
        mo_path = td / f"{prefix}.mo"
        mo_path.write_text(mo_code, encoding="utf-8")
        lines.append(f'loadFile("{mo_path.as_posix()}");')
    lines.append(
        f'buildModel({model_name}, stopTime={stop_time}, numberOfIntervals={intervals}, '
        f'tolerance={tolerance}, fileNamePrefix="{prefix}", outputFormat="mat");'
    )
    lines.append("getErrorString();")
    mos = td / f"{prefix}.mos"
    mos.write_text("\n".join(lines), encoding="utf-8")
    p = subprocess.run([str(OMC), str(mos)], cwd=str(td), env=env, capture_output=True, text=True, timeout=180)
    exe = td / f"{prefix}.exe"
    assert p.returncode == 0 and exe.exists(), f"buildModel {prefix} failed:\n{p.stdout}\n{p.stderr}"
    return exe


def run_exe(
    td: Path,
    exe: Path,
    *,
    tag: str = "res",
    overrides: dict[str, float] | None = None,
    start_time: float | None = None,
    stop_time: float | None = None,
    step_size: float | None = None,
    tolerance: float | None = None,
) -> Path:
    sub_tmp = td / f"run_{exe.stem}_{tag}"
    sub_tmp.mkdir(exist_ok=True)
    env = nt.environment()
    env["TEMP"] = str(sub_tmp)
    env["TMP"] = str(sub_tmp)
    mat_name = f"{exe.stem}_{tag}.mat"
    cmd = [str(exe), f"-r={mat_name}"]
    if start_time is not None:
        cmd.append(f"-startTime={start_time:.16g}")
    if stop_time is not None:
        cmd.append(f"-stopTime={stop_time:.16g}")
    if step_size is not None:
        cmd.append(f"-stepSize={step_size:.16g}")
    if tolerance is not None:
        cmd.append(f"-tolerance={tolerance:.16g}")
    if overrides:
        all_ov = [f"{k}={v:.16g}" if isinstance(v, float) else f"{k}={v}" for k, v in overrides.items()]
        cmd.append("-override=" + ",".join(all_ov))
    r = subprocess.run(cmd, cwd=str(td), env=env, capture_output=True, text=True, timeout=180)
    log = r.stdout + "\n" + r.stderr
    assert r.returncode == 0 and "The simulation finished successfully." in log, (
        f"Simulation {exe.stem} ({tag}) failed (rc={r.returncode}):\n{log[-1500:]}"
    )
    return td / mat_name


def scheduled_grid(t0: float, t1: float, dt: float) -> np.ndarray:
    n = int(round((t1 - t0) / dt))
    return np.linspace(t0, t1, n + 1)


# =============================================================================
# SUITE 0: Adversarial Unit Regressions for tools/compliant_contact.py
# =============================================================================

def run_suite_0_adversarial() -> None:
    print("\n=== SUITE 0: Adversarial Unit Regressions (tools/compliant_contact.py) ===")
    # Extreme-scale & near-elastic calibration
    c1 = cc.damping_for_restitution(0.5, 1e-200, 1e-200)
    assert c1["d"] > 0.0 and math.isfinite(c1["d"]), c1
    c2 = cc.damping_for_restitution(math.nextafter(1.0, 0.0), 1.0, 1.0)
    assert c2["d"] > 0.0 and c2["zeta"] > 0.0, c2
    assert math.isfinite(cc.log_restitution_clipped_kv(1e308))
    p_big = cc.predict_clipped_kv_impact(1.0, 2e180, 1.0, 1.0)
    assert 4.9e-181 < p_big["delta_max"] < 5.1e-181 and 4.9e-181 < p_big["delta_sep"] < 5.1e-181, p_big
    p_hi = cc.predict_clipped_kv_impact(1e-320, 2e-220, 1e-140, 1e220)
    assert math.isfinite(p_hi["delta_max"]) and 4.9e299 < p_hi["delta_max"] < 5.1e299, p_hi
    assert math.isfinite(p_hi["delta_sep"]) and 4.9e299 < p_hi["delta_sep"] < 5.1e299, p_hi
    assert math.isfinite(p_hi["energy_in"]) and math.isfinite(p_hi["stored_at_force_release"]), p_hi
    eg_1e5 = cc.restitution_elastogap(1e5)
    assert abs(eg_1e5 - cc.elastogap_large_beta_asymptote(1e5)) / eg_1e5 < 1e-8
    assert abs(cc.restitution_elastogap(1.0) - math.exp(-4.0 / 3.0)) < 1e-15
    assert abs(cc.restitution_elastogap(1.0 - 1.0001e-3) - cc.restitution_elastogap(1.0 - 0.9999e-3)) < 1e-7
    assert abs(cc.restitution_elastogap(1.0 + 0.9999e-3) - cc.restitution_elastogap(1.0 + 1.0001e-3)) < 1e-7
    eg_max = cc.restitution_elastogap(1e308)
    assert eg_max > 0.0 and abs(eg_max - (0.5 / math.sqrt(2.0)) / 1e308) <= 1e-320

    # Onset-bracket pulse coverage, present-only & distinct scheduled timestamps
    ep_b = cc.extract_contact_episodes(
        "c1", [0, 100, 101, 102, 103, 104, 105], [0, 1, 1, 1, 1, 1, 0], [0, 1, 1, 1, 1, 1, 0],
        scheduled_times=[0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 101, 102, 103, 104, 105],
    )
    fe = ep_b["force_episodes"][0]
    assert fe["max_dt_fraction"] > 0.90 and fe["n_scheduled_interior"] == 5 and fe["onset_bracket_dt"] == 100.0, fe
    ep_dup_s = cc.extract_contact_episodes(
        "c1", [0.0, 1.0 - 4e-12, 1.0, 1.0 + 4e-12, 2.0], [0.0, 1.0, 1.0, 1.0, 0.0], [0.0, 1.0, 1.0, 1.0, 0.0],
        scheduled_times=[1.0],
    )
    assert ep_dup_s["force_episodes"][0]["n_scheduled_interior"] == 1, ep_dup_s["force_episodes"][0]

    # Sub-grid & duplicate-boundary _window_impulse + fail-closed extract_event_sequence validations
    assert abs(cc._window_impulse(np.array([0.0, 1.0]), np.array([1.0, 1.0]), 0.2, 0.8) - 0.6) < 1e-15
    assert abs(cc._window_impulse(np.array([1.0, 1.01]), np.array([1000.0, 1000.0]), 1.001, 1.002) - 1.0) < 1e-12
    assert abs(cc._window_impulse(np.array([0.0, 0.0, 1.0, 1.0]), np.array([0.0, 1.0, 1.0, 0.0]), 0.0, 1.0) - 1.0) < 1e-15
    assert abs(cc._window_impulse(np.array([0.0, 1.0, 1.0, 2.0, 2.0]), np.array([0.0, 0.0, 10.0, 10.0, 0.0]), 1.0, 2.0) - 10.0) < 1e-15
    for bad_call in (
        lambda: cc.extract_event_sequence({"a": ep_b}, min_overlap_impulse=0.1),
        lambda: cc.extract_event_sequence({"a": ep_b}, min_impulse=float("nan")),
        lambda: cc.extract_contact_episodes("a", [0.0, 1.0], [0.0, 0.0], [0.0, 1.0], active=[0.0, 0.0]),
    ):
        try:
            bad_call()
            raise AssertionError("expected ValueError")
        except ValueError:
            pass

    # Gate 1: confounded refinement refusal & event-signature flip detection
    sig1 = ((("c1",),), ())
    sig2 = ((("c1", "c2"),), (("c1", "c2"),))
    base = {"tolerance": 1e-8, "step_size": 1e-3, "observables": {"q": 1.0}, "episodes": {"c1": {"force_episodes": []}}, "event_sequence": {"signature": sig1}}
    both = {"tolerance": 5e-9, "step_size": 5e-4, "observables": {"q": 1.0}, "episodes": {"c1": {"force_episodes": []}}, "event_sequence": {"signature": sig1}}
    try:
        cc.audit_numerical_refinement(base, both, both, {"q": 0.1})
        raise AssertionError("expected ValueError on confounded Gate 1 refinement")
    except ValueError:
        pass
    tol_r = {**base, "tolerance": 1e-9, "event_sequence": {"signature": sig2}}
    grd_r = {**base, "step_size": 5e-4}
    assert not cc.audit_numerical_refinement(base, tol_r, grd_r, {"q": 0.1})["passed"]
    comb_ok = {**base, "tolerance": 1e-9, "step_size": 5e-4}
    comb_bad = {**comb_ok, "observables": {"q": 1.5}}
    assert cc.audit_numerical_refinement(base, {**base, "tolerance": 1e-9}, grd_r, {"q": 0.1}, combined_refined=comb_ok, check_pulse_coverage_on="combined_refined")["passed"]
    assert not cc.audit_numerical_refinement(base, {**base, "tolerance": 1e-9}, grd_r, {"q": 0.1}, combined_refined=comb_bad)["passed"]

    # Gate 2: slow power law, divergence, oscillation, growth, unequal-ratio exact pass & extreme ratios, sign reversal, unbudgeted refusal
    def mk_lvs(scales, vals):
        return [{"stiffness_scale": sc, "observables": {"q": v}, "event_sequence": {"signature": sig1}, "max_delta_by_contact": {"c1": 1e-4}}
                for sc, v in zip(scales, vals)]
    assert not cc.audit_stiffness_convergence(mk_lvs([1, 4, 16], [1.0, 4**-0.1, 16**-0.1]), {"q": 0.4}, {"c1": 1.0}, damping_policy="p")["passed"]
    assert not cc.audit_stiffness_convergence(mk_lvs([10, 40, 160], [0.01*math.sqrt(math.log(c)) for c in (10, 40, 160)]), {"q": 0.01}, {"c1": 1.0}, damping_policy="p")["passed"]
    assert not cc.audit_stiffness_convergence(mk_lvs([1, 100, 200], [0.01*math.log(c) for c in (1, 100, 200)]), {"q": 0.02}, {"c1": 1.0}, damping_policy="p")["passed"]
    assert not cc.audit_stiffness_convergence(mk_lvs([1, 4, 16], [1.0, 1.05, 1.0476]), {"q": 0.01}, {"c1": 1.0}, damping_policy="p")["passed"]
    assert not cc.audit_stiffness_convergence(mk_lvs([1, 2, 4], [1.0, 1.0 + 1e-7, 1.0 + 9.9e-4]), {"q": 0.01}, {"c1": 1.0}, damping_policy="p")["passed"]
    # Sign reversal: both resolved -> fail; sub-noise second increment -> pass
    g2_rev_fail = cc.audit_stiffness_convergence(mk_lvs([1, 4, 16], [0.0, 0.1, 0.05]), {"q": 1.0}, {"c1": 1.0}, damping_policy="p")
    assert not g2_rev_fail["passed"] and "signed_difference_reversal_above_noise" in g2_rev_fail["observable_details"]["q"]["notes"]
    g2_rev_ok = cc.audit_stiffness_convergence(mk_lvs([1, 4, 16], [0.0, 0.4, 0.399]), {"q": 1.0}, {"c1": 1.0}, damping_policy="p", noise_floor_by_obs={"q": 0.01})
    assert g2_rev_ok["passed"], g2_rev_ok
    g2_u = cc.audit_stiffness_convergence(mk_lvs([1, 2, 8], [1.0 + 0.01/math.sqrt(c) for c in (1, 2, 8)]), {"q": 0.01}, {"c1": 1.0}, damping_policy="p")
    assert g2_u["passed"] and abs(g2_u["observable_details"]["q"]["p_empirical"] - 0.5) < 1e-10
    # _solve_empirical_order near lim0 and extreme ratios (no ValueError/OverflowError)
    assert math.isfinite(cc._solve_empirical_order(0.5 * (1.0 + 1e-13), 1.0, 2.0, 4.0))
    assert math.isfinite(cc._solve_empirical_order(0.5 * (1.0 - 1e-13), 1.0, 2.0, 4.0))
    assert math.isfinite(cc._solve_empirical_order(1e300, 1.0, 1e10, 2.0))
    assert math.isfinite(cc._solve_empirical_order(1e-300, 1.0, 2.0, 1e10))
    try:
        lvs_bad = mk_lvs([1, 4, 16], [1.0, 0.5, 0.25])
        lvs_bad[-1]["max_delta_by_contact"]["extra"] = 0.9
        cc.audit_stiffness_convergence(lvs_bad, {"q": 0.5}, {"c1": 1.0}, damping_policy="p")
        raise AssertionError("expected ValueError for unbudgeted contact")
    except ValueError:
        pass

    # Gate 3: three-way separation, cross-gate & missing tolerance checks, failed Gate 2 u_stiff=inf, duplicate-path & single-path guards
    def mk_rep(val, u_n, u_s, tol_u=1.0, n_c=1, ratio=1.0, dp="p"):
        pens = {f"c{i}": {"pen_ratio": 1e-3} for i in range(n_c)}
        return {
            "ratio": ratio, "damping_policy": dp,
            "numerical": {"passed": True, "status": "PASS", "observable_tols": {"q": tol_u}, "u_num": {"q": u_n}, "failures": []},
            "stiffness": {"passed": True, "status": "PASS", "observable_tols": {"q": tol_u}, "u_stiff": {"q": u_s}, "penetration_details": pens, "failures": []},
            "observables": {"q": val}, "signature": sig1 if n_c == 1 else sig2,
        }
    assert cc.audit_ratio_sensitivity({"p1": mk_rep(0.0, 0.4, 0.4, 1.0, ratio=1.0), "p2": mk_rep(1.5, 0.4, 0.4, 1.0, ratio=2.0)}, {"q": 1.0})["verdict"] == "INCONCLUSIVE_WITHIN_PATH_UNCERTAINTY"
    assert cc.audit_ratio_sensitivity({"p1": mk_rep(1.0, 0.009, 0.009, 0.01, ratio=1.0), "p2": mk_rep(1.035, 0.009, 0.009, 0.01, ratio=2.0)}, {"q": 0.01})["verdict"] == "INCONCLUSIVE_WITHIN_PATH_UNCERTAINTY"
    assert cc.audit_ratio_sensitivity({"p1": mk_rep(1.0, 0.001, 0.001, 10.0, ratio=1.0), "p2": mk_rep(1.0, 0.001, 0.001, 10.0, ratio=2.0)}, {"q": 0.01})["verdict"] == "PATH_UNQUALIFIED"
    # Duplicate path submitted under two names (identical, "1.0" vs 1.0, or omitted ratio) cannot bypass single-path guard
    dup_rep = mk_rep(1.0, 0.0, 0.0, 0.01, n_c=2, ratio=1.0, dp="p")
    dup_str = mk_rep(1.0, 0.0, 0.0, 0.01, n_c=2, ratio="1.0", dp="p")
    dup_omit = mk_rep(1.0, 0.0, 0.0, 0.01, n_c=2, ratio=None, dp="p")
    assert cc.audit_ratio_sensitivity({"copy_a": dup_rep, "copy_b": dup_rep}, {"q": 0.01})["verdict"] == "RATIO_UNEXPLORED"
    assert cc.audit_ratio_sensitivity({"copy_a": dup_rep, "copy_b": dup_str}, {"q": 0.01})["verdict"] == "RATIO_UNEXPLORED"
    assert cc.audit_ratio_sensitivity({"copy_a": dup_rep, "copy_b": dup_omit}, {"q": 0.01})["verdict"] == "RATIO_UNEXPLORED"
    assert cc.audit_ratio_sensitivity({"p1": dup_rep, "p2": mk_rep(1.0, 0.0, 0.0, 0.01, n_c=2, ratio=2.0, dp="p"), "p3": dup_omit}, {"q": 0.01})["verdict"] == "PATH_UNQUALIFIED"
    # Failed Gate 2 report with u_stiff = inf returns PATH_UNQUALIFIED instead of raising ValueError
    g2_div = cc.audit_stiffness_convergence(mk_lvs([1, 4, 16], [0.0, 1.0, 3.0]), {"q": 1.0}, {"c1": 1.0}, damping_policy="p")
    assert not g2_div["passed"] and math.isinf(g2_div["u_stiff"]["q"])
    rep_div = {
        "ratio": 2.0, "damping_policy": "p",
        "numerical": {"passed": True, "status": "PASS", "observable_tols": {"q": 1.0}, "u_num": {"q": 0.0}, "failures": []},
        "stiffness": g2_div, "observables": {"q": 3.0}, "signature": sig1,
    }
    assert cc.audit_ratio_sensitivity({"p1": mk_rep(0.0, 0.0, 0.0, 1.0, ratio=1.0), "p2": rep_div}, {"q": 1.0})["verdict"] == "PATH_UNQUALIFIED"
    # Missing Gate 1 observable_tols returns PATH_UNQUALIFIED even with declared_ratio_only=True
    rep_no_tols = mk_rep(1.0, 0.0, 0.0, 0.01, n_c=2)
    del rep_no_tols["numerical"]["observable_tols"]
    assert cc.audit_ratio_sensitivity({"only": rep_no_tols}, {"q": 0.01}, declared_ratio_only=True)["verdict"] == "PATH_UNQUALIFIED"
    assert cc.audit_ratio_sensitivity({"only": mk_rep(1.0, 0.001, 0.001, 0.01, n_c=2)}, {"q": 0.01})["verdict"] == "RATIO_UNEXPLORED"
    assert cc.audit_ratio_sensitivity({"only": mk_rep(1.0, 0.001, 0.001, 0.01, n_c=2)}, {"q": 0.01}, declared_ratio_only=True)["verdict"] == "CONVERGED_DECLARED_RATIO"
    assert cc.audit_ratio_sensitivity({"only": mk_rep(1.0, 0.001, 0.001, 0.01, n_c=1)}, {"q": 0.01}, isolated_single_contact=True)["verdict"] == "CONVERGED_RIGID_LIKE"
    print("  [0] All Astra & Neon High adversarial regressions PASS")


# =============================================================================
# SUITE 1: Isolated & Constrained Restitution Calibration + ElastoGap Contrast
# =============================================================================

ISO_1D_MO = """
model IsolatedCompliantImpact1D
  import T = Modelica.Mechanics.Translational;
  import SM = Sollab.Mechanics;
  parameter Real m = 2.0;
  parameter Real c = 1e5;
  parameter Real d = 100.0;
  parameter Real v0 = 3.0;
  parameter Real gExt = 0.0;
  parameter Real gap0 = 0.003;
  T.Components.Mass ball(m = m, s(start = gap0, fixed = true), v(start = -v0, fixed = true));
  T.Sources.ConstantForce extLoad(f_constant = -m*gExt);
  SM.CompliantStop1D stop(c = c, d = d);
equation
  connect(ball.flange_a, stop.flange);
  connect(extLoad.flange, ball.flange_b);
end IsolatedCompliantImpact1D;
"""

ELASTOGAP_1D_MO = """
model IsolatedElastoGap1D
  import T = Modelica.Mechanics.Translational;
  parameter Real m = 2.0;
  parameter Real c = 1e5;
  parameter Real d = 100.0;
  parameter Real v0 = 3.0;
  parameter Real gap0 = 0.003;
  T.Components.Fixed wall(s0 = 0.0);
  T.Components.Mass ball(m = m, s(start = gap0, fixed = true), v(start = -v0, fixed = true));
  T.Components.ElastoGap gap(c = c, d = d, s_rel0 = 0.0, n = 1.0);
equation
  connect(wall.flange, gap.flange_a);
  connect(gap.flange_b, ball.flange_a);
end IsolatedElastoGap1D;
"""

HINGED_ROD_IMPACT_MO = """
model HingedRodCompliantStrike
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;
  parameter Real mRod = 3.0;
  parameter Real L = 1.0;
  parameter Real lHit = 0.8;
  parameter Real mBall = 1.0;
  parameter Real v0 = 2.0;
  parameter Real c = 2e6;
  parameter Real d = 100.0;
  parameter Real gap0 = 0.002;
  inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
  PM.Parts.Fixed pivotFix(r = {0, 0});
  PM.Joints.Revolute hinge(animate = false, phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true), stateSelect = StateSelect.always);
  PM.Parts.FixedTranslation toCm(r = {L/2, 0}, animate = false);
  PM.Parts.Body rod(m = mRod, I = mRod*L^2/12.0, animate = false);
  PM.Parts.FixedTranslation toHit(r = {lHit, 0}, animate = false);
  PM.Parts.FixedRotation flipNormal(alpha = Modelica.Constants.pi, animate = false);
  PM.Parts.Fixed railFix(r = {lHit, 0});
  PM.Joints.Prismatic ballRail(r = {0, 1}, animate = false,
    s(start = -gap0, fixed = true), v(start = v0, fixed = true), stateSelect = StateSelect.always);
  PM.Parts.Body ball(m = mBall, I = 1e-3, animate = false);
  SM.PointLinePort port(animate = false);
  SM.CompliantStop1D stop(c = c, d = d);
equation
  connect(pivotFix.frame, hinge.frame_a);
  connect(hinge.frame_b, toCm.frame_a);
  connect(toCm.frame_b, rod.frame_a);
  connect(hinge.frame_b, toHit.frame_a);
  connect(toHit.frame_b, flipNormal.frame_a);
  connect(flipNormal.frame_b, port.line);
  connect(railFix.frame, ballRail.frame_a);
  connect(ballRail.frame_b, ball.frame_a);
  connect(ball.frame_a, port.point);
  connect(port.normal, stop.flange);
end HingedRodCompliantStrike;
"""

HINGED_ROD_PROBE_MO = """
model HingedRodMobilityProbe
  import PM = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;
  import SM = Sollab.Mechanics;
  parameter Real mRod = 3.0;
  parameter Real L = 1.0;
  parameter Real lHit = 0.8;
  parameter Real mBall = 1.0;
  input Real fProbe;
  output Real gapRate;
  inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
  PM.Parts.Fixed pivotFix(r = {0, 0});
  PM.Joints.Revolute hinge(animate = false, phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true), stateSelect = StateSelect.always);
  PM.Parts.FixedTranslation toCm(r = {L/2, 0}, animate = false);
  PM.Parts.Body rod(m = mRod, I = mRod*L^2/12.0, animate = false);
  PM.Parts.FixedTranslation toHit(r = {lHit, 0}, animate = false);
  PM.Parts.FixedRotation flipNormal(alpha = Modelica.Constants.pi, animate = false);
  PM.Parts.Fixed railFix(r = {lHit, 0});
  PM.Joints.Prismatic ballRail(r = {0, 1}, animate = false,
    s(start = 0.0, fixed = true), v(start = 2.0, fixed = true), stateSelect = StateSelect.always);
  PM.Parts.Body ball(m = mBall, I = 1e-3, animate = false);
  SM.PointLinePort port(animate = false);
  T.Sources.Force probeF;
equation
  connect(pivotFix.frame, hinge.frame_a);
  connect(hinge.frame_b, toCm.frame_a);
  connect(toCm.frame_b, rod.frame_a);
  connect(hinge.frame_b, toHit.frame_a);
  connect(toHit.frame_b, flipNormal.frame_a);
  connect(flipNormal.frame_b, port.line);
  connect(railFix.frame, ballRail.frame_a);
  connect(ballRail.frame_b, ball.frame_a);
  connect(ball.frame_a, port.point);
  connect(probeF.flange, port.normal);
  probeF.f = fProbe;
  gapRate = port.normalSpeed;
end HingedRodMobilityProbe;
"""


def run_suite_1(td: Path) -> None:
    print("\n=== SUITE 1: Isolated & Constrained Restitution Calibration (+ ElastoGap Contrast) ===")
    # 1a. Pure-math near-critical seam, exact elastic endpoint, small positive restitution, fail-closed checks
    for z in [0.0, 0.9989, 0.999, 0.99999, 1.0, 1.00001, 1.001, 1.0011, 1e9]:
        assert math.isfinite(cc.half_release_phase(z)) and cc.half_release_phase(z) > 0.0
    assert abs(cc.half_release_phase(1.0 - 1.00001e-3) - cc.half_release_phase(1.0 - 0.99999e-3)) < 1e-8
    assert abs(cc.half_release_phase(1.0 + 0.99999e-3) - cc.half_release_phase(1.0 + 1.00001e-3)) < 1e-8
    assert abs(cc.restitution_clipped_kv(1.0) - math.exp(-2.0)) < 1e-15
    for e_t in [1.0, 0.85, 0.5, math.exp(-2.0), 0.02, 1e-6]:
        cal = cc.damping_for_restitution(e_t, c=1e5, m_eff=2.0)
        assert abs(cal["e_achieved"] - e_t) <= 1e-12 * max(1.0, e_t)
    for bad_e in [0.0, -0.5, 1.0001, float("nan")]:
        try:
            cc.damping_for_restitution(bad_e, 1e5, 2.0)
            raise AssertionError(f"expected ValueError for e={bad_e}")
        except ValueError:
            pass
    print("  [1a] Analytical near-critical kernel & inverse calibration checks PASS")

    # 1b. Native OMC isolated 1-D CompliantStop1D across all 4 regimes (zeta = 0.25, 0.50, 1.0, 3.0)
    exe_iso = build_exe(td, ISO_1D_MO, "IsolatedCompliantImpact1D", "iso1d", stop_time=0.05, intervals=2000, tolerance=1e-11)
    m_iso, c_iso, v0_iso, gap0 = 2.0, 1e5, 3.0, 0.003
    t_hit_exact = gap0 / v0_iso
    for label, zeta in [("underdamped", 0.25), ("crossover", 0.50), ("critical", 1.00), ("overdamped", 3.00)]:
        d_val = 2.0 * zeta * math.sqrt(c_iso * m_iso)
        pred = cc.predict_clipped_kv_impact(c_iso, d_val, m_iso, v0_iso)
        # Verify inverse calibration round-trip
        cal = cc.damping_for_restitution(pred["e"], c_iso, m_iso)
        assert abs(cal["d"] - d_val) / max(1.0, d_val) < 1e-12
        t_stop = t_hit_exact + pred["t_clearance"] + 0.015
        dt = pred["t_force_release"] / 80.0
        mat = run_exe(td, exe_iso, tag=f"z_{label}", overrides={"m": m_iso, "c": c_iso, "d": d_val, "v0": v0_iso, "gExt": 0.0},
                      stop_time=t_stop, step_size=dt, tolerance=1e-11)
        res = OmcResult(mat)
        try:
            t = res.trajectory("time")
            h = res.trajectory("stop.h")
            act = res.trajectory("stop.active")
            delta = cc.reconstruct_active_delta(h, act)
            N = res.trajectory("stop.N")
            gr = res.trajectory("stop.gapRate")
            heat = res.trajectory("stop.heat")
            stored = res.trajectory("stop.storedEnergy")
            work = res.trajectory("stop.work")
            ep = cc.extract_contact_episodes("stop", t, delta, N, gap_rate=gr, active=act)
            assert len(ep["force_episodes"]) == 1 and len(ep["compression_episodes"]) == 1
            fe = ep["force_episodes"][0]
            ce = ep["compression_episodes"][0]
            e_sim = float(res.trajectory("ball.v")[-1]) / v0_iso
            t_frel_sim = fe["t_off"] - fe["t_on"]
            t_clear_sim = ce["t_off"] - ce["t_on"]
            # Check heat at force release vs heat at final clearance (clipped unloading check!)
            idx_frel = min(len(t) - 1, fe["index_end"] + 1)
            stored_frel_sim = float(stored[idx_frel])
            heat_frel_sim = float(heat[idx_frel])
            heat_end_sim = float(heat[-1])
            heat_unload_sim = heat_end_sim - heat_frel_sim
            # Exact energy balance: work + stored + heat == 0
            ebal = float(np.max(np.abs(work + stored + heat)))
            assert ebal < 1e-8, f"energy balance {ebal}"
            assert abs(e_sim - pred["e"]) < 1e-6, (label, e_sim, pred["e"])
            # Force-release and clearance times bracketed within one output step dt
            assert abs(t_frel_sim - pred["t_force_release"]) <= 1.2 * dt, (label, t_frel_sim, pred["t_force_release"], dt)
            assert abs(t_clear_sim - pred["t_clearance"]) <= 1.2 * dt, (label, t_clear_sim, pred["t_clearance"], dt)
            assert abs(fe["delta_max"] - pred["delta_max"]) / pred["delta_max"] < 1e-3
            assert abs(fe["impulse"] - pred["impulse"]) / pred["impulse"] < 2e-3
            assert abs(heat_end_sim - pred["heat_total"]) / pred["heat_total"] < 1e-5
            # Exact clipped-unloading identity on sampled post-release row: all elastic energy remaining converts to heat!
            assert abs(heat_unload_sim - stored_frel_sim) < 1e-8, (label, heat_unload_sim, stored_frel_sim)
            # And compare interpolated unloading heat at exact analytical release instant t_on + t_force_release (< 1%)
            t_frel_exact = fe["t_on"] + pred["t_force_release"]
            heat_at_exact_frel = float(np.interp(t_frel_exact, t, heat))
            heat_unload_exact_t = heat_end_sim - heat_at_exact_frel
            assert abs(heat_unload_exact_t - pred["heat_clipped_unloading"]) <= max(5e-4, 1e-2 * pred["heat_clipped_unloading"]), (
                label, heat_unload_exact_t, pred["heat_clipped_unloading"]
            )
            if not pred["N_max_at_onset"]:
                assert abs(fe["N_max"] - pred["N_max"]) / pred["N_max"] < 1e-3
            else:
                # For zeta >= 0.5, N(0+) = d*v0 is the right-hand onset limit; check sampled max is close to or <= d*v0
                assert fe["N_max"] <= pred["N_max"] * (1.0 + 1e-5) and fe["N_max"] >= pred["N_max"] * 0.95
            print(f"  [1b] {label:11s} (zeta={zeta:.2f}): e={e_sim:.6f} (pred {pred['e']:.6f}), "
                  f"t_N0={t_frel_sim*1e3:.3f}ms, t_clr={t_clear_sim*1e3:.3f}ms (pred {pred['t_clearance']*1e3:.3f}ms), "
                  f"Q_unload={heat_unload_sim:.5f}J (pred {pred['heat_clipped_unloading']:.5f}J)")
        finally:
            res.close()

    # 1c. External-load validity diagnostic (low-speed gravity impact with strong damping -> long clearance!)
    d_grav = cc.damping_for_restitution(0.05, c=1e4, m_eff=2.0)["d"]
    pred_grav = cc.predict_clipped_kv_impact(1e4, d_grav, 2.0, v0=0.5, external_normal_force=2.0 * 9.81)
    assert pred_grav["external_impulse_ratio_rebound"] > 0.5, pred_grav
    mat_g = run_exe(td, exe_iso, tag="grav_warn",
                    overrides={"m": 2.0, "c": 1e4, "d": d_grav, "v0": 0.5, "gExt": 9.81, "gap0": 1e-4},
                    stop_time=0.08, step_size=1e-4, tolerance=1e-11)
    res_g = OmcResult(mat_g)
    try:
        v_max_after = float(np.max(res_g.trajectory("ball.v")))
        # Because gravity pulls against the small rebound (ratio > 0.5), body never achieves 0.05*0.5 = 0.025 m/s rebound!
        assert v_max_after < 0.020, f"expected gravity to suppress small rebound; got v_max={v_max_after}"
        print(f"  [1c] External-load diagnostic PASS: ext_imp/(m*e*v0)={pred_grav['external_impulse_ratio_rebound']:.2f} "
              f"correctly flagged breakdown (achieved v_rebound={v_max_after:.5f} vs zero-load {0.05*0.5:.5f})")
    finally:
        res_g.close()

    # 1d. MSL ElastoGap (n=1, symmetric clamp) native contrast at zeta=10 (beta=20)
    exe_eg = build_exe(td, ELASTOGAP_1D_MO, "IsolatedElastoGap1D", "eg1d", stop_time=0.05, intervals=2000, tolerance=1e-11)
    zeta_eg = 10.0
    d_eg = 2.0 * zeta_eg * math.sqrt(c_iso * m_iso)
    mat_eg = run_exe(td, exe_eg, tag="z10", overrides={"m": m_iso, "c": c_iso, "d": d_eg, "v0": v0_iso},
                     stop_time=0.04, step_size=2e-5, tolerance=1e-11)
    res_eg = OmcResult(mat_eg)
    try:
        e_eg_sim = float(res_eg.trajectory("ball.v")[-1]) / v0_iso
        e_eg_pred = cc.restitution_elastogap(zeta_eg)
        e_eg_asym = cc.elastogap_large_beta_asymptote(zeta_eg)
        e_cs_pred = cc.restitution_clipped_kv(zeta_eg)
        assert abs(e_eg_sim - e_eg_pred) < 2e-5, (e_eg_sim, e_eg_pred)
        assert abs(e_eg_sim - e_eg_asym) / e_eg_asym < 0.02
        assert e_eg_sim > 10.0 * e_cs_pred
        print(f"  [1d] MSL ElastoGap contrast (zeta=10, beta=20) PASS: ElastoGap={e_eg_sim:.6f} "
              f"(1/(sqrt2*beta)={e_eg_asym:.6f}) vs CompliantStop1D={e_cs_pred:.6f}")
    finally:
        res_eg.close()

    # 1e. Constrained hinged-rod calibration via OMC operating_point -> mobility -> m_eff = 1/W_nn
    probe_mo = td / "HingedRodMobilityProbe.mo"
    probe_mo.write_text(HINGED_ROD_PROBE_MO, encoding="utf-8")
    with sa.open_model("HingedRodMobilityProbe", [probe_mo], td / "op_hinged") as om:
        op = sa.operating_point(om, {}, ["gapRate"])
    W_hr, u_hr = ui.mobility(op, ["fProbe"], ["gapRate"], feedthrough_tol=1e-12)
    m_eff_omc = 1.0 / float(W_hr[0, 0])
    # Exact analytical: I_pivot = mRod*L^2/3 = 1.0 kg.m^2, W_nn = 1/mBall + lHit^2/I_pivot = 1 + 0.64 = 1.64 -> m_eff = 1/1.64
    m_eff_exact = 1.0 / (1.0 / 1.0 + 0.8**2 / (3.0 * 1.0**2 / 3.0))
    assert abs(m_eff_omc - m_eff_exact) < 1e-10, (m_eff_omc, m_eff_exact)

    e_target = 0.6
    c_hr = 5e6
    cal_hr = cc.damping_for_restitution(e_target, c_hr, m_eff_omc)
    pred_hr = cc.predict_clipped_kv_impact(c_hr, cal_hr["d"], m_eff_omc, v0=2.0)
    exe_hr = build_exe(td, HINGED_ROD_IMPACT_MO, "HingedRodCompliantStrike", "hr_imp", stop_time=0.02, intervals=2000, tolerance=1e-11)
    mat_hr = run_exe(td, exe_hr, tag="e06", overrides={"c": c_hr, "d": cal_hr["d"]},
                     stop_time=0.01, step_size=1e-5, tolerance=1e-11)
    res_hr = OmcResult(mat_hr)
    try:
        t = res_hr.trajectory("time")
        delta = cc.reconstruct_active_delta(res_hr.trajectory("stop.h"), res_hr.trajectory("stop.active"))
        ep = cc.extract_contact_episodes("hr", t, delta, res_hr.trajectory("stop.N"),
                                         gap_rate=res_hr.trajectory("stop.gapRate"),
                                         active=res_hr.trajectory("stop.active"))
        assert len(ep["force_episodes"]) == 1
        fe = ep["force_episodes"][0]
        v_ball_after = float(res_hr.trajectory("ballRail.v")[-1])
        w_rod_after = float(res_hr.trajectory("hinge.w")[-1])
        # Outgoing normal opening speed = lHit*w_rod_after - v_ball_after
        v_rel_after = 0.8 * w_rod_after - v_ball_after
        e_achieved_hr = v_rel_after / 2.0
        # Independent impulse check: J = m_ball*(v0 - v_ball_after) = (I_pivot/lHit)*w_rod_after = m_eff*(1+e)*v0
        J_mom = 1.0 * (2.0 - v_ball_after)
        J_ang = (1.0 / 0.8) * w_rod_after
        assert abs(e_achieved_hr - e_target) < 5e-4, (e_achieved_hr, e_target)
        assert abs(J_mom - pred_hr["impulse"]) / pred_hr["impulse"] < 5e-4
        assert abs(J_ang - pred_hr["impulse"]) / pred_hr["impulse"] < 5e-4
        assert abs(fe["impulse"] - pred_hr["impulse"]) / pred_hr["impulse"] < 2e-3
        print(f"  [1e] Constrained hinged-rod calibration PASS: m_eff={m_eff_omc:.6f} (exact {m_eff_exact:.6f}), "
              f"e={e_achieved_hr:.6f} (target {e_target}), J_mom={J_mom:.6f} vs pred {pred_hr['impulse']:.6f}")
    finally:
        res_hr.close()


# =============================================================================
# SUITE 2: Problem 76 (ThreeDisksThread) — All 5 Physical Limits & Gate 1-3 Audit
# =============================================================================

THREE_DISKS_COMPLIANT_MO = """
model ThreeDisksCompliant
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;
  parameter Real m = 1.0;
  parameter Real L = 1.0;
  parameter Real v0 = 2.0;
  parameter Real Rcontact = 0.005;
  parameter Real gap0 = 0.002;
  parameter Real kc = 1e6;
  parameter Real dc = 0.0;
  parameter Real kt = 1e6;
  parameter Real dt = 0.0;
  constant Real s = sqrt(0.5);
  inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
  PM.Parts.Body A(m = m, I = 1e-3, animate = false, stateSelect = StateSelect.always,
    r(start = {0.0, -Rcontact - gap0}, each fixed = true),
    v(start = {0.0, v0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  PM.Parts.Body B(m = m, I = 1e-3, animate = false, stateSelect = StateSelect.always,
    r(start = {0.0, 0.0}, each fixed = true),
    v(start = {0.0, 0.0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  PM.Parts.Body C(m = m, I = 1e-3, animate = false, stateSelect = StateSelect.always,
    r(start = {-L*s, -L*s}, each fixed = true),
    v(start = {0.0, 0.0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  // Reusable Sollab contact ports: A-B disk contact (outside) and B-C unilateral thread (inside radius L)
  SM.PointCirclePort abPort(R = Rcontact, inside = false, animate = false);
  SM.PointCirclePort bcThread(R = L, inside = true, animate = false);
  SM.CompliantStop1D abStop(c = kc, d = dc);
  SM.CompliantStop1D bcStop(c = kt, d = dt);
  Real xDiffBC = B.r[1] - C.r[1];
  Real dBC = sqrt((B.r[1] - C.r[1])^2 + (B.r[2] - C.r[2])^2);
  Real E_kin = 0.5*m*(A.v*A.v + B.v*B.v + C.v*C.v);
  Real E_tot = E_kin + abStop.storedEnergy + bcStop.storedEnergy + abStop.heat + bcStop.heat;
  Real Px = m*(A.v[1] + B.v[1] + C.v[1]);
  Real Py = m*(A.v[2] + B.v[2] + C.v[2]);
  Real J_ab(start = 0.0, fixed = true);
  Real J_bc(start = 0.0, fixed = true);
equation
  der(J_ab) = abStop.N;
  der(J_bc) = bcStop.N;
  connect(B.frame_a, abPort.circle);
  connect(A.frame_a, abPort.point);
  connect(abPort.normal, abStop.flange);
  connect(C.frame_a, bcThread.circle);
  connect(B.frame_a, bcThread.point);
  connect(bcThread.normal, bcStop.flange);
end ThreeDisksCompliant;
"""

THREE_DISKS_IDEAL_THREAD_MO = """
model ThreeDisksIdealRopeUnilateral
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;
  import SR = Sollab.Ropes;
  parameter Real m = 1.0;
  parameter Real L = 1.0;
  parameter Real v0 = 2.0;
  parameter Real Rcontact = 0.005;
  parameter Real gap0 = 0.002;
  parameter Real tau = 1e-5;
  constant Real s = sqrt(0.5);
  inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
  PM.Parts.Body A(m = m, I = 1e-3, animate = false, stateSelect = StateSelect.always,
    r(start = {0.0, -Rcontact - gap0}, each fixed = true),
    v(start = {0.0, v0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  PM.Parts.Body B(m = m, I = 1e-3, animate = false,
    r(start = {0.0, 0.0}, each fixed = true),
    v(start = {0.0, 0.0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  PM.Parts.Body C(m = m, I = 1e-3, animate = false,
    r(start = {-L*s, -L*s}, each fixed = true),
    v(start = {0.0, 0.0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  // Ideal inextensible thread via PlanarRope (zero-tension coast allowed before strike)
  SR.PlanarRope thread(nPulleys = 0, allowZeroTension = true, animate = false);
  SM.PointCirclePort abPort(R = Rcontact, inside = false, animate = false);
  SM.UnilateralStop1D abStop(e = 1.0, tau = tau);
  Real xDiffBC = B.r[1] - C.r[1];
  Real dBC = sqrt((B.r[1] - C.r[1])^2 + (B.r[2] - C.r[2])^2);
  Real E_kin = 0.5*m*(A.v*A.v + B.v*B.v + C.v*C.v);
equation
  connect(B.frame_a, thread.frame_start);
  connect(C.frame_a, thread.frame_end);
  connect(B.frame_a, abPort.circle);
  connect(A.frame_a, abPort.point);
  connect(abPort.normal, abStop.flange);
end ThreeDisksIdealRopeUnilateral;
"""

THREE_DISKS_MOBILITY_PROBE_MO = """
model ThreeDisksMobilityProbe
  import PM = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;
  import SM = Sollab.Mechanics;
  parameter Real m = 1.0;
  parameter Real L = 1.0;
  parameter Real v0 = 2.0;
  parameter Real Rcontact = 0.005;
  constant Real s = sqrt(0.5);
  input Real fAB;
  input Real fBC;
  output Real uAB;
  output Real uBC;
  inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
  PM.Parts.Body A(m = m, I = 1e-3, animate = false, stateSelect = StateSelect.always,
    r(start = {0.0, -Rcontact}, each fixed = true), v(start = {0.0, v0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  PM.Parts.Body B(m = m, I = 1e-3, animate = false, stateSelect = StateSelect.always,
    r(start = {0.0, 0.0}, each fixed = true), v(start = {0.0, 0.0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  PM.Parts.Body C(m = m, I = 1e-3, animate = false, stateSelect = StateSelect.always,
    r(start = {-L*s, -L*s}, each fixed = true), v(start = {0.0, 0.0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  SM.PointCirclePort abPort(R = Rcontact, inside = false, animate = false);
  SM.PointCirclePort bcThread(R = L, inside = true, animate = false);
  T.Sources.Force srcAB;
  T.Sources.Force srcBC;
equation
  connect(B.frame_a, abPort.circle);
  connect(A.frame_a, abPort.point);
  connect(C.frame_a, bcThread.circle);
  connect(B.frame_a, bcThread.point);
  connect(srcAB.flange, abPort.normal);
  connect(srcBC.flange, bcThread.normal);
  srcAB.f = fAB;
  srcBC.f = fBC;
  uAB = abPort.normalSpeed;
  uBC = bcThread.normalSpeed;
end ThreeDisksMobilityProbe;
"""


def _exact_p76_targets(Rcontact: float, mode: str) -> dict[str, float]:
    """Exact analytical targets for Problem 76 accounting for finite A-B center separation Rcontact."""
    m, L, v0 = 1.0, 1.0, 2.0
    s = math.sqrt(0.5)
    if mode == "seq_elastic":
        # Published Problem 76: sequential elastic A-B, then sequential elastic B-C thread
        t_al = L / (math.sqrt(2.0) * v0)  # 0.35355339 s
        rA = np.array([0.0, -Rcontact])
        rB = np.array([-1.0 * t_al, 1.0 * t_al])
        rC = np.array([-L * s + 1.0 * t_al, -L * s + 1.0 * t_al])
        return {
            "vyA": 0.0,
            "t_align": t_al,
            "AB": float(np.linalg.norm(rA - rB)),
            "AC": float(np.linalg.norm(rA - rC)),
            "dBC_align": s * L,
            "K_ratio": 1.0,
        }
    elif mode == "sim_elastic":
        # Simultaneous inextensible-thread elastic limit (ThreeDisksThread.mo idealization)
        J = 8.0 * m * v0 / 7.0
        v_cm_y = J / (2.0 * m)
        w = J * s / (m * L)
        t_al = math.pi / (4.0 * w)
        r_cm = np.array([-L * s / 2.0, -L * s / 2.0 + v_cm_y * t_al])
        rB = r_cm + np.array([0.0, L / 2.0])
        rC = r_cm + np.array([0.0, -L / 2.0])
        rA = np.array([0.0, -Rcontact + (v0 - J / m) * t_al])
        return {
            "vyA": v0 - J / m,
            "t_align": t_al,
            "AB": float(np.linalg.norm(rA - rB)),
            "AC": float(np.linalg.norm(rA - rC)),
            "dBC_align": L,
            "K_ratio": 1.0,
        }
    elif mode == "seq_plastic":
        # Sequential elastic A-B, then plastic/inelastic B-C thread jerk
        w = s * v0 / L
        v_cm_y = v0 / 2.0
        t_al = math.pi / (4.0 * w)
        r_cm = np.array([-L * s / 2.0, -L * s / 2.0 + v_cm_y * t_al])
        rB = r_cm + np.array([0.0, L / 2.0])
        rC = r_cm + np.array([0.0, -L / 2.0])
        rA = np.array([0.0, -Rcontact])
        return {
            "vyA": 0.0,
            "t_align": t_al,
            "AB": float(np.linalg.norm(rA - rB)),
            "AC": float(np.linalg.norm(rA - rC)),
            "dBC_align": L,
            "K_ratio": 0.75,
        }
    raise ValueError(mode)


def _extract_p76_run(
    mat: Path,
    *,
    t_strike_nom: float,
    step_size: float,
    tol: float,
    t_stop: float,
    has_compliant_stops: bool = True,
) -> dict[str, Any]:
    res = OmcResult(mat)
    try:
        t = res.trajectory("time")
        xDiff = res.trajectory("xDiffBC")
        # First zero-crossing of xDiffBC from positive to negative after strike
        post = np.nonzero(t >= t_strike_nom)[0]
        cross_idx = None
        for idx in post:
            if xDiff[idx] <= 0.0 and idx > 0 and xDiff[idx - 1] > 0.0:
                cross_idx = int(idx)
                break
        assert cross_idx is not None, f"BC never reached vertical alignment in {mat.name}"
        i0, i1 = cross_idx - 1, cross_idx
        frac = float(xDiff[i0] / (xDiff[i0] - xDiff[i1])) if (xDiff[i0] - xDiff[i1]) != 0.0 else 0.0
        t_vert = float(t[i0] + frac * (t[i1] - t[i0]))

        def interp(name: str) -> float:
            arr = res.trajectory(name)
            return float(arr[i0] + frac * (arr[i1] - arr[i0]))

        rA = np.array([interp("A.r[1]"), interp("A.r[2]")])
        rB = np.array([interp("B.r[1]"), interp("B.r[2]")])
        rC = np.array([interp("C.r[1]"), interp("C.r[2]")])
        AB = float(np.linalg.norm(rA - rB))
        AC = float(np.linalg.norm(rA - rC))
        dBC_al = float(np.linalg.norm(rB - rC))
        vyA_al = interp("A.v[2]")
        K_al = interp("E_kin")
        K0 = float(res.trajectory("E_kin")[0])
        dBC_min = float(np.min(res.trajectory("dBC")[post[0] : cross_idx + 1]))

        out: dict[str, Any] = {
            "tolerance": tol,
            "step_size": step_size,
            "observables": {
                "vyA": vyA_al,
                "t_align": t_vert - t_strike_nom,
                "AB": AB,
                "AC": AC,
                "dBC_align": dBC_al,
                "K_ratio": K_al / K0,
            },
            "dBC_min": dBC_min,
            "t_vert": t_vert,
        }
        if has_compliant_stops:
            # Verify energy & momentum closure
            e_tot = res.trajectory("E_tot")
            px = res.trajectory("Px")
            py = res.trajectory("Py")
            assert float(np.max(np.abs(e_tot - e_tot[0]))) < 1e-5, f"E_tot drift {np.max(np.abs(e_tot-e_tot[0]))}"
            assert float(np.max(np.abs(px - px[0]))) < 1e-8
            assert float(np.max(np.abs(py - py[0]))) < 1e-8

            sched = scheduled_grid(0.0, t_stop, step_size)
            d_ab = cc.reconstruct_active_delta(res.trajectory("abStop.h"), res.trajectory("abStop.active"))
            d_bc = cc.reconstruct_active_delta(res.trajectory("bcStop.h"), res.trajectory("bcStop.active"))
            n_ab = res.trajectory("abStop.N")
            n_bc = res.trajectory("bcStop.N")
            # Restrict event extraction to alignment window [0, t_vert]
            m_al = t <= t_vert + 1e-12
            t_w = t[m_al]
            ep_ab = cc.extract_contact_episodes(
                "ab", t_w, d_ab[m_al], n_ab[m_al],
                gap_rate=res.trajectory("abStop.gapRate")[m_al],
                active=res.trajectory("abStop.active")[m_al],
                scheduled_times=sched,
            )
            ep_bc = cc.extract_contact_episodes(
                "bc", t_w, d_bc[m_al], n_bc[m_al],
                gap_rate=res.trajectory("bcStop.gapRate")[m_al],
                active=res.trajectory("bcStop.active")[m_al],
                scheduled_times=sched,
            )
            seq = cc.extract_event_sequence(
                {"ab": ep_ab, "bc": ep_bc},
                signals_by_contact={"ab": (t_w, n_ab[m_al]), "bc": (t_w, n_bc[m_al])},
                time_tol=2e-3,
                min_impulse=1e-3,
                max_omitted_impulse_total=5e-3,
                min_overlap_impulse=0.02,
            )
            # Use actual onset of ab contact for t_align!
            t_onset = ep_ab["force_episodes"][0]["t_on"]
            out["observables"]["t_align"] = t_vert - t_onset
            out["episodes"] = {"ab": ep_ab, "bc": ep_bc}
            out["event_sequence"] = seq
            out["max_delta_by_contact"] = {"ab": ep_ab["max_delta"], "bc": ep_bc["max_delta"]}
            out["t_onset"] = t_onset
            out["J_ab_total"] = ep_ab["total_impulse"]
            out["J_bc_total"] = ep_bc["total_impulse"]
        else:
            ab_mode = res.trajectory("abStop.mode")
            out["ab_modes"] = sorted(set(int(round(x)) for x in ab_mode))
            out["n_ab_pulses"] = int(np.sum((ab_mode[:-1] < 1.5) & (ab_mode[1:] > 1.5)))
        return out
    finally:
        res.close()


def run_suite_2(td: Path) -> None:
    print("\n=== SUITE 2: Problem 76 (ThreeDisksThread) — 5 Physical Limits & Gate 1-3 Audit ===")
    R_phys = 0.096   # Physical 2*R disk separation from ThreeDisksThread.mo (R = 0.048 m) -> delta_max << R_phys
    R_small = 0.005  # Small-radius point-contact limit (delta_max << R_small << L = 1 m)
    gap0 = 0.002
    v0 = 2.0
    t_strike_nom = gap0 / v0  # 0.001 s

    # 2a. Independent mobility + mech_sb oracle for simultaneous elastic & simultaneous plastic limits
    probe_mo = td / "ThreeDisksMobilityProbe.mo"
    probe_mo.write_text(THREE_DISKS_MOBILITY_PROBE_MO, encoding="utf-8")
    with sa.open_model("ThreeDisksMobilityProbe", [probe_mo], td / "op_p76") as om:
        op = sa.operating_point(om, {}, ["uAB", "uBC"])
    W_p76, u_p76 = ui.mobility(op, ["fAB", "fBC"], ["uAB", "uBC"], feedthrough_tol=1e-12)
    # Analytical 2x2 mobility:
    # row 0 (AB along +y on B, -y on A): W00 = 2/m = 2.0
    # row 1 (BC along -t on B, +t on C, opening = -(vB-vC).t): W11 = 2/m = 2.0
    # coupling W01 = -(1/m)*(y.t) = -1/sqrt(2)
    s = math.sqrt(0.5)
    W_exact = np.array([[2.0, -s], [-s, 2.0]])
    assert np.allclose(W_p76, W_exact, atol=1e-10), (W_p76, W_exact)
    # Simultaneous plastic projection (unilateral_impact + mech_sb independent check)
    pl_proj = ui.plastic_projection(W_p76, u_p76, velocity_tol=1e-9, impulse_tol=1e-9)
    J_pl_exact = np.array([8.0 / 7.0, 2.0 * math.sqrt(2.0) / 7.0])
    assert pl_proj.identifiable and np.allclose(pl_proj.J, J_pl_exact, atol=1e-10), pl_proj
    # Independent mech_sb check with 6-DOF planar mass matrix [xA, yA, xB, yB, xC, yC]
    M6 = np.eye(6)
    J_rows = np.array([
        [0.0, -1.0, 0.0, 1.0, 0.0, 0.0],       # AB gap rate = vyB - vyA
        [0.0, 0.0, -s, -s, s, s],              # BC gap rate = -(vB - vC).t
    ])
    v_minus = np.array([0.0, v0, 0.0, 0.0, 0.0, 0.0])
    msb = solve_constraint_activation_impulse(M6.tolist(), J_rows.tolist(), v_minus.tolist(), restitution=0.0)
    assert np.allclose(msb.multipliers, J_pl_exact, atol=1e-10)
    assert abs(msb.post_velocity[1] - 3.0 * v0 / 7.0) < 1e-10
    print("  [2a] OMC operating_point mobility + plastic_projection + mech_sb oracle PASS")

    # 2b. Compliant ThreeDisksThread across ALL 5 physical paths (using reusable Sollab ports + CompliantStop1D)
    exe_c = build_exe(td, THREE_DISKS_COMPLIANT_MO, "ThreeDisksCompliant", "p76_comp",
                      stop_time=0.65, intervals=2000, tolerance=1e-10)

    # Path definitions: (name, ratio_desc, damping_policy, levels=[(alpha, kc, kt, zc, zt, dt_base)], exact_mode)
    # Note: dt_base chosen so pulse coverage passes Gate 1 even on the sharpest pulse of each path!
    # For P_seq_el (kappa=1e-4): kc = 1e8 -> 4e8 -> 1.6e9, kt = 1e4 -> 4e4 -> 1.6e5 (both -> inf with timescale separation!)
    # For P_sim_el (kappa=1e3): kc = 1e5 -> 4e5 -> 1.6e6, kt = 1e8 -> 4e8 -> 1.6e9
    # For P_seq_pl (kappa=1e-4, zt=2.0): kc = 4e8 -> 1.6e9 -> 6.4e9, kt = 4e4 -> 1.6e5 -> 6.4e5 (slow clearance 2*zt/wT = 4/sqrt(1.28e6)=3.5ms << 555ms!)
    # For P_eq_el  (kappa=1, zt=0.0): kc = kt = 1e5 -> 4e5 -> 1.6e6
    # For P_eq_dp  (kappa=1, zt=0.5): kc = kt = 1e5 -> 4e5 -> 1.6e6
    path_specs = [
        ("P_seq_el", 1e-4, "zero damping (zc=0, zt=0), both kc,kt->inf at kT/kc=1e-4",
         [(1e4, 1e8, 1e4, 0.0, 0.0), (4e4, 4e8, 4e4, 0.0, 0.0), (1.6e5, 1.6e9, 1.6e5, 0.0, 0.0)],
         "seq_elastic", 0.45),
        ("P_sim_el", 1e3, "elastic disks (zc=0), fixed zt=0.5, both kc,kt->inf at kT/kc=1e3",
         [(1e5, 1e5, 1e8, 0.0, 0.5), (4e5, 4e5, 4e8, 0.0, 0.5), (1.6e6, 1.6e6, 1.6e9, 0.0, 0.5)],
         "sim_elastic", 0.55),
        ("P_seq_pl", 1e-4, "elastic disks (zc=0), overdamped thread (zt=2.0), both kc,kt->inf at kT/kc=1e-4",
         [(4e4, 4e8, 4e4, 0.0, 2.0), (1.6e5, 1.6e9, 1.6e5, 0.0, 2.0), (6.4e5, 6.4e9, 6.4e5, 0.0, 2.0)],
         "seq_plastic", 0.65),
        ("P_eq_el", 1.0, "zero damping (zc=0, zt=0), equal stiffness kT=kc->inf",
         [(1e5, 1e5, 1e5, 0.0, 0.0), (4e5, 4e5, 4e5, 0.0, 0.0), (1.6e6, 1.6e6, 1.6e6, 0.0, 0.0)],
         None, 0.45),
        ("P_eq_dp", 1.0, "elastic disks (zc=0), damped thread (zt=0.5), equal stiffness kT=kc->inf",
         [(1e5, 1e5, 1e5, 0.0, 0.5), (4e5, 4e5, 4e5, 0.0, 0.5), (1.6e6, 1.6e6, 1.6e6, 0.0, 0.5)],
         None, 0.58),
    ]

    obs_tols = {"vyA": 5e-3, "t_align": 5e-3, "AB": 5e-3, "AC": 5e-3, "dBC_align": 5e-3, "K_ratio": 5e-3}
    geom_scales = {"ab": R_phys, "bc": 1.0}
    path_reports: dict[str, dict[str, Any]] = {}

    for pname, ratio_val, dpol, lv_specs, exact_mode, t_stop in path_specs:
        levels = []
        # Run levels 0..n-2; level n-1 uses the exact Gate-1-checked finest record rb below!
        for idx, (alpha, kc, kt, zc, zt) in enumerate(lv_specs[:-1]):
            dc = 2.0 * zc * math.sqrt(kc * 0.5)
            dt_damp = 2.0 * zt * math.sqrt(kt * 0.5)
            step = 1e-4
            mat = run_exe(
                td, exe_c, tag=f"{pname}_l{idx}",
                overrides={"Rcontact": R_phys, "gap0": gap0, "kc": kc, "dc": dc, "kt": kt, "dt": dt_damp},
                stop_time=t_stop, step_size=step, tolerance=1e-10,
            )
            rec = _extract_p76_run(mat, t_strike_nom=t_strike_nom, step_size=step, tol=1e-10, t_stop=t_stop)
            rec["stiffness_scale"] = alpha
            levels.append(rec)

        alpha_f, kc_f, kt_f, zc_f, zt_f = lv_specs[-1]
        dc_f = 2.0 * zc_f * math.sqrt(kc_f * 0.5)
        dt_f = 2.0 * zt_f * math.sqrt(kt_f * 0.5)
        step_base = 1e-4
        mat_b = run_exe(
            td, exe_c, tag=f"{pname}_g1b",
            overrides={"Rcontact": R_phys, "gap0": gap0, "kc": kc_f, "dc": dc_f, "kt": kt_f, "dt": dt_f},
            stop_time=t_stop, step_size=step_base, tolerance=1e-10,
        )
        mat_t = run_exe(
            td, exe_c, tag=f"{pname}_g1t",
            overrides={"Rcontact": R_phys, "gap0": gap0, "kc": kc_f, "dc": dc_f, "kt": kt_f, "dt": dt_f},
            stop_time=t_stop, step_size=step_base, tolerance=1e-11,
        )
        mat_g = run_exe(
            td, exe_c, tag=f"{pname}_g1g",
            overrides={"Rcontact": R_phys, "gap0": gap0, "kc": kc_f, "dc": dc_f, "kt": kt_f, "dt": dt_f},
            stop_time=t_stop, step_size=step_base / 2.0, tolerance=1e-10,
        )
        rb = _extract_p76_run(mat_b, t_strike_nom=t_strike_nom, step_size=step_base, tol=1e-10, t_stop=t_stop)
        rt = _extract_p76_run(mat_t, t_strike_nom=t_strike_nom, step_size=step_base, tol=1e-11, t_stop=t_stop)
        rg = _extract_p76_run(mat_g, t_strike_nom=t_strike_nom, step_size=step_base / 2.0, tol=1e-10, t_stop=t_stop)
        rb["stiffness_scale"] = alpha_f
        levels.append(rb)

        # When the A-B impact pulse is sub-100us (kc_f > 1e7, as in P_seq_el / P_seq_pl), run a short
        # zoomed impact-window Gate 1 check to resolve A-B pulse coverage (delta_max, N_max, impulse).
        if kc_f > 1e7:
            tau_ab = math.pi / math.sqrt(2.0 * kc_f)
            dt_zoom = tau_ab / 12.0
            t_fast_win = t_strike_nom + 10.0 * tau_ab
            m_zb = run_exe(td, exe_c, tag=f"{pname}_zb",
                           overrides={"Rcontact": R_phys, "gap0": gap0, "kc": kc_f, "dc": dc_f, "kt": kt_f, "dt": dt_f},
                           stop_time=t_fast_win, step_size=dt_zoom * 2.0, tolerance=1e-10)
            m_zt = run_exe(td, exe_c, tag=f"{pname}_zt",
                           overrides={"Rcontact": R_phys, "gap0": gap0, "kc": kc_f, "dc": dc_f, "kt": kt_f, "dt": dt_f},
                           stop_time=t_fast_win, step_size=dt_zoom * 2.0, tolerance=1e-11)
            m_zg = run_exe(td, exe_c, tag=f"{pname}_zg",
                           overrides={"Rcontact": R_phys, "gap0": gap0, "kc": kc_f, "dc": dc_f, "kt": kt_f, "dt": dt_f},
                           stop_time=t_fast_win, step_size=dt_zoom, tolerance=1e-10)
            def _zoom_ab(mpath: Path, step_z: float) -> dict[str, Any]:
                rz = OmcResult(mpath)
                try:
                    tz = rz.trajectory("time")
                    sz = scheduled_grid(0.0, t_fast_win, step_z)
                    dz = cc.reconstruct_active_delta(rz.trajectory("abStop.h"), rz.trajectory("abStop.active"))
                    return cc.extract_contact_episodes("ab", tz, dz, rz.trajectory("abStop.N"),
                                                       active=rz.trajectory("abStop.active"), scheduled_times=sz)
                finally:
                    rz.close()
            rb["episodes"]["ab"] = _zoom_ab(m_zb, dt_zoom * 2.0)
            rt["episodes"]["ab"] = _zoom_ab(m_zt, dt_zoom * 2.0)
            rg["episodes"]["ab"] = _zoom_ab(m_zg, dt_zoom)
            levels[-1]["max_delta_by_contact"]["ab"] = rg["episodes"]["ab"]["max_delta"]

        g1 = cc.audit_numerical_refinement(
            rb, rt, rg, obs_tols,
            pulse_rel_tol=0.05,
            min_pulse_impulse=0.05,
            min_scheduled_interior=3,
            max_dt_fraction=0.45,
        )
        assert g1["passed"], f"{pname} Gate 1 failed: {g1['failures']}"

        g2 = cc.audit_stiffness_convergence(
            levels, obs_tols, geom_scales,
            damping_policy=dpol,
            max_pen_ratio=0.02,
            noise_floor_by_obs=g1["u_num"],
        )
        assert g2["passed"], f"{pname} Gate 2 failed: {g2['failures']}"

        fin = levels[-1]["observables"]
        if exact_mode is not None:
            tgt = _exact_p76_targets(R_phys, exact_mode)
            for k in ("vyA", "t_align", "AB", "AC", "dBC_align", "K_ratio"):
                tol_k = 0.015 if (exact_mode == "seq_plastic" and k in ("vyA", "K_ratio", "t_align", "AB", "AC")) else 0.006
                err_k = abs(fin[k] - tgt[k])
                assert err_k <= tol_k, f"{pname} vs exact {exact_mode} {k}: {fin[k]:.5f} vs {tgt[k]:.5f} (err={err_k:.5f})"
        if pname == "P_eq_dp":
            assert levels[-1]["dBC_min"] < 0.985, f"expected mid-flight slack on P_eq_dp; min|BC|={levels[-1]['dBC_min']}"
            assert fin["dBC_align"] > 0.999, f"expected taut re-snap by alignment on P_eq_dp; |BC|={fin['dBC_align']}"
        if pname == "P_eq_el":
            assert fin["dBC_align"] < 0.82, f"expected slack thread at alignment on P_eq_el; |BC|={fin['dBC_align']}"

        path_reports[pname] = {
            "ratio": ratio_val,
            "damping_policy": dpol,
            "numerical": g1,
            "stiffness": g2,
            "observables": fin,
            "signature": g2["finest_signature"],
        }
        print(f"  [2b] {pname:8s} (ratio={ratio_val:7.1g}) G1/G2 PASS: vyA={fin['vyA']:+.4f}, "
              f"t_al={fin['t_align']:.5f}s, AB={fin['AB']:.4f}, AC={fin['AC']:.4f}, "
              f"|BC|={fin['dBC_align']:.4f}, K/K0={fin['K_ratio']:.4f}")

    # Gate 3 across all 5 paths -> MUST classify as CONVERGED_PATH_DEPENDENT!
    g3 = cc.audit_ratio_sensitivity(path_reports, obs_tols)
    assert g3["verdict"] == "CONVERGED_PATH_DEPENDENT", g3
    for key in ("vyA", "t_align", "AB", "AC", "dBC_align", "K_ratio"):
        assert key in g3["shifted_observables"], f"expected {key} in shifted_observables: {g3['shifted_observables']}"
    print(f"  [2c] Gate 3 verdict = {g3['verdict']} (shifted: {g3['shifted_observables']}, topology_differs={g3['topology_differs']})")

    # 2d. Small-radius point-contact limit check (delta_max << R_small = 0.005 m << L = 1 m) on P_seq_el
    mat_r5 = run_exe(
        td, exe_c, tag="p_seq_el_r005",
        overrides={"Rcontact": R_small, "gap0": gap0, "kc": 1.6e9, "dc": 0.0, "kt": 1.6e5, "dt": 0.0},
        stop_time=0.45, step_size=1e-4, tolerance=1e-10,
    )
    r5 = _extract_p76_run(mat_r5, t_strike_nom=t_strike_nom, step_size=1e-4, tol=1e-10, t_stop=0.45)
    # Pulse-resolved zoom check confirming delta_ab << R_small (< 1%)
    tau_r5 = math.pi / math.sqrt(2.0 * 1.6e9)
    mat_r5z = run_exe(
        td, exe_c, tag="p_seq_el_r005_z",
        overrides={"Rcontact": R_small, "gap0": gap0, "kc": 1.6e9, "dc": 0.0, "kt": 1.6e5, "dt": 0.0},
        stop_time=t_strike_nom + 6.0 * tau_r5, step_size=tau_r5 / 12.0, tolerance=1e-10,
    )
    rz5 = OmcResult(mat_r5z)
    try:
        pen_r5 = float(np.max(cc.reconstruct_active_delta(rz5.trajectory("abStop.h"), rz5.trajectory("abStop.active"))))
    finally:
        rz5.close()
    assert pen_r5 / R_small < 0.01, f"expected delta_ab/R_small < 1%; got {pen_r5/R_small:.4f}"
    tgt_r5 = _exact_p76_targets(R_small, "seq_elastic")
    tgt_r0 = _exact_p76_targets(0.0, "seq_elastic")
    tgt_r96 = _exact_p76_targets(R_phys, "seq_elastic")
    assert abs(r5["observables"]["t_align"] - tgt_r0["t_align"]) < 0.004
    assert abs(r5["observables"]["AB"] - tgt_r5["AB"]) < 0.004
    assert abs(r5["observables"]["AC"] - tgt_r5["AC"]) < 0.004
    assert abs(r5["observables"]["AB"] - 0.5) < 0.006 and abs(r5["observables"]["AC"] - 0.5) < 0.006
    assert abs(tgt_r96["AB"] - 0.5) > 0.06  # finite physical radius visibly shifts center distances
    print(f"  [2d] Finite-radius -> point-contact limit PASS: R=0.096 -> AB={path_reports['P_seq_el']['observables']['AB']:.4f} "
          f"(pred {tgt_r96['AB']:.4f}); R=0.005 (pen={pen_r5/R_small*100:.2f}%R) -> AB={r5['observables']['AB']:.4f}, "
          f"AC={r5['observables']['AC']:.4f} (R->0 exact 0.5000)")

    # 2e. Plastic-plastic uniqueness control: full Gates 1-3 across kappa in {1e-3, 1, 1e3} at zeta=16
    # PLUS zeta=8 -> 16 restitution-surrogate tightening against plastic_projection & mech_sb (vyA = 3*v0/7)!
    vyA_pl_exact = 3.0 * v0 / 7.0
    t_win_pl = 0.03

    def _run_pl_record(tag: str, kc_p: float, kt_p: float, zeta_pl: float, step_p: float, tol_p: float) -> dict[str, Any]:
        dc_p = 2.0 * zeta_pl * math.sqrt(kc_p * 0.5)
        dt_p = 2.0 * zeta_pl * math.sqrt(kt_p * 0.5)
        mat_p = run_exe(
            td, exe_c, tag=tag,
            overrides={"Rcontact": R_phys, "gap0": gap0, "kc": kc_p, "dc": dc_p, "kt": kt_p, "dt": dt_p},
            stop_time=t_win_pl, step_size=step_p, tolerance=tol_p,
        )
        rp = OmcResult(mat_p)
        try:
            tp = rp.trajectory("time")
            vyA_p = float(rp.trajectory("A.v[2]")[-1])
            v_ab_end = float(rp.trajectory("B.v[2]")[-1] - rp.trajectory("A.v[2]")[-1])
            v_bc_end = float((rp.trajectory("B.v[1]")[-1] - rp.trajectory("C.v[1]")[-1]) * s
                             + (rp.trajectory("B.v[2]")[-1] - rp.trajectory("C.v[2]")[-1]) * s)
            Jab = float(rp.trajectory("J_ab")[-1])
            Jbc = float(rp.trajectory("J_bc")[-1])
            sched_p = scheduled_grid(0.0, t_win_pl, step_p)
            d_ab = cc.reconstruct_active_delta(rp.trajectory("abStop.h"), rp.trajectory("abStop.active"))
            d_bc = cc.reconstruct_active_delta(rp.trajectory("bcStop.h"), rp.trajectory("bcStop.active"))
            n_ab = rp.trajectory("abStop.N")
            n_bc = rp.trajectory("bcStop.N")
            ep_ab = cc.extract_contact_episodes("ab", tp, d_ab, n_ab, active=rp.trajectory("abStop.active"), scheduled_times=sched_p)
            ep_bc = cc.extract_contact_episodes("bc", tp, d_bc, n_bc, active=rp.trajectory("bcStop.active"), scheduled_times=sched_p)
            # Macroscopic impulse-cluster topology (ab and bc both act inside initial cluster, zero overlap distinction needed for vyA)
            seq_p = cc.extract_event_sequence(
                {"ab": ep_ab, "bc": ep_bc},
                signals_by_contact={"ab": (tp, n_ab), "bc": (tp, n_bc)},
                time_tol=5e-3, min_impulse=0.05, max_omitted_impulse_total=0.10, min_overlap_impulse=0.0,
            )
            return {
                "tolerance": tol_p, "step_size": step_p,
                "observables": {"vyA": vyA_p},
                "v_ab_end": v_ab_end, "v_bc_end": v_bc_end, "Jab": Jab, "Jbc": Jbc,
                "episodes": {"ab": ep_ab, "bc": ep_bc},
                "event_sequence": seq_p,
                "max_delta_by_contact": {"ab": ep_ab["max_delta"], "bc": ep_bc["max_delta"]},
            }
        finally:
            rp.close()

    # Check zeta=8 vs zeta=16 tightening across all 3 ratios
    for zeta_pl in (8.0, 16.0):
        vyA_by_k = {}
        Jab_by_k = {}
        for kname, kc_p, kt_p in [("k1e-3", 1e8, 1e5), ("k1", 1e6, 1e6), ("k1e3", 1e5, 1e8)]:
            rec_p = _run_pl_record(f"pl_z{int(zeta_pl)}_{kname}", kc_p, kt_p, zeta_pl, 2e-5, 1e-10)
            vyA_by_k[kname] = rec_p["observables"]["vyA"]
            Jab_by_k[kname] = rec_p["Jab"]
            tol_v = 0.025 if zeta_pl == 8.0 else 0.012
            assert abs(rec_p["observables"]["vyA"] - vyA_pl_exact) < tol_v
            assert abs(rec_p["Jab"] - J_pl_exact[0]) < 0.03
            assert abs(rec_p["Jbc"] - J_pl_exact[1]) < 0.05
            assert abs(rec_p["v_ab_end"]) < 0.03 and abs(rec_p["v_bc_end"]) < 0.05
        spread_pl = max(vyA_by_k.values()) - min(vyA_by_k.values())
        assert spread_pl < (0.015 if zeta_pl == 8.0 else 0.008), (zeta_pl, vyA_by_k)
        print(f"  [2e] Plastic-plastic tightening (zeta={zeta_pl:4.1f}) PASS: vyA={vyA_by_k} "
              f"(spread={spread_pl:.5f}, exact={vyA_pl_exact:.5f}, J_ab={Jab_by_k})")

    # Run full Gates 1-3 on plastic-plastic control at zeta=16 across kappa in {1e-3, 1, 1e3}
    pl_obs_tols = {"vyA": 0.01}
    pl_path_specs = [
        ("pl_k1e-3", 1e-3, [(2.5e3, 2.5e6, 2.5e3), (1e4, 1e7, 1e4), (4e4, 4e7, 4e4)]),
        ("pl_k1",    1.0,  [(2.5e4, 2.5e4, 2.5e4), (1e5, 1e5, 1e5), (4e5, 4e5, 4e5)]),
        ("pl_k1e3",  1e3,  [(2.5e3, 2.5e3, 2.5e6), (1e4, 1e4, 1e7), (4e4, 4e4, 4e7)]),
    ]
    pl_reports: dict[str, dict[str, Any]] = {}
    for pl_name, pl_ratio, pl_lvs in pl_path_specs:
        lvs_pl = []
        # Resolve exponential onset decay timescale tau_decay = 1 / ((zeta + sqrt(zeta^2-1)) * w0)
        a_f, kc_pf, kt_pf = pl_lvs[-1]
        k_slow_f = min(kc_pf, kt_pf)
        tau_dec_slow = 1.0 / ((16.0 + math.sqrt(16.0**2 - 1.0)) * math.sqrt(2.0 * k_slow_f))
        step_pl_base = min(2e-5, tau_dec_slow / 6.0)
        for lidx, (a_p, kc_p, kt_p) in enumerate(pl_lvs[:-1]):
            r_lv = _run_pl_record(f"{pl_name}_l{lidx}", kc_p, kt_p, 16.0, step_pl_base, 1e-10)
            r_lv["stiffness_scale"] = a_p
            lvs_pl.append(r_lv)
        rb_p = _run_pl_record(f"{pl_name}_g1b", kc_pf, kt_pf, 16.0, step_pl_base, 1e-10)
        rt_p = _run_pl_record(f"{pl_name}_g1t", kc_pf, kt_pf, 16.0, step_pl_base, 1e-11)
        rg_p = _run_pl_record(f"{pl_name}_g1g", kc_pf, kt_pf, 16.0, step_pl_base / 2.0, 1e-10)
        rb_p["stiffness_scale"] = a_f
        lvs_pl.append(rb_p)
        # Zoomed pulse check on fast overdamped A-B pulse when kc_pf > 1e6
        if kc_pf > 1e6:
            w0_ab = math.sqrt(2.0 * kc_pf)
            tau_dec_ab = 1.0 / ((16.0 + math.sqrt(16.0**2 - 1.0)) * w0_ab)
            t_n0_ab = cc.predict_clipped_kv_impact(kc_pf, 2.0 * 16.0 * math.sqrt(kc_pf * 0.5), 0.5, v0)["t_force_release"]
            dt_z = tau_dec_ab / 8.0
            t_zw = t_strike_nom + 4.0 * t_n0_ab
            dc_pf = 2.0 * 16.0 * math.sqrt(kc_pf * 0.5)
            dt_pf = 2.0 * 16.0 * math.sqrt(kt_pf * 0.5)
            def _z_ab(tag_z: str, step_z: float, tol_z: float) -> dict[str, Any]:
                mz = run_exe(td, exe_c, tag=tag_z,
                             overrides={"Rcontact": R_phys, "gap0": gap0, "kc": kc_pf, "dc": dc_pf, "kt": kt_pf, "dt": dt_pf},
                             stop_time=t_zw, step_size=step_z, tolerance=tol_z)
                rz = OmcResult(mz)
                try:
                    tz = rz.trajectory("time")
                    dz = cc.reconstruct_active_delta(rz.trajectory("abStop.h"), rz.trajectory("abStop.active"))
                    return cc.extract_contact_episodes("ab", tz, dz, rz.trajectory("abStop.N"),
                                                       active=rz.trajectory("abStop.active"),
                                                       scheduled_times=scheduled_grid(0.0, t_zw, step_z))
                finally:
                    rz.close()
            rb_p["episodes"]["ab"] = _z_ab(f"{pl_name}_zb", dt_z * 2.0, 1e-10)
            rt_p["episodes"]["ab"] = _z_ab(f"{pl_name}_zt", dt_z * 2.0, 1e-11)
            rg_p["episodes"]["ab"] = _z_ab(f"{pl_name}_zg", dt_z, 1e-10)
            rb_p["max_delta_by_contact"]["ab"] = rg_p["episodes"]["ab"]["max_delta"]
        g1_p = cc.audit_numerical_refinement(
            rb_p, rt_p, rg_p, pl_obs_tols,
            pulse_rel_tol=0.05, min_pulse_impulse=0.05, min_scheduled_interior=3, max_dt_fraction=0.45,
        )
        assert g1_p["passed"], f"{pl_name} Gate 1 failed: {g1_p['failures']}"
        g2_p = cc.audit_stiffness_convergence(
            lvs_pl, pl_obs_tols, geom_scales,
            damping_policy=f"plastic surrogate zeta=16, kT/kc={pl_ratio}",
            max_pen_ratio=0.02, noise_floor_by_obs=g1_p["u_num"],
        )
        assert g2_p["passed"], f"{pl_name} Gate 2 failed: {g2_p['failures']}"
        pl_reports[pl_name] = {
            "ratio": pl_ratio, "damping_policy": f"plastic surrogate zeta=16, kT/kc={pl_ratio}",
            "numerical": g1_p, "stiffness": g2_p,
            "observables": rb_p["observables"],
            "signature": g2_p["finest_signature"],
        }
    g3_pl = cc.audit_ratio_sensitivity(pl_reports, pl_obs_tols)
    assert g3_pl["verdict"] == "CONVERGED_RIGID_LIKE", g3_pl
    print(f"  [2e] Plastic-plastic Gate 1-3 verdict PASS: {g3_pl['verdict']} "
          f"(vyA spread={g3_pl['observable_spreads']['vyA']['spread']:.5f}, "
          f"u_pair={g3_pl['observable_spreads']['vyA']['within_path_uncertainty_pair']:.5f})")

    # 2f. Separate native ideal-thread comparator: PlanarRope + PointCirclePort + UnilateralStop1D(e=1, tau)
    exe_ur = build_exe(td, THREE_DISKS_IDEAL_THREAD_MO, "ThreeDisksIdealRopeUnilateral", "p76_ur",
                       stop_time=0.55, intervals=2000, tolerance=1e-10)
    tgt_sim = _exact_p76_targets(R_small, "sim_elastic")
    errs_ur = []
    for tau in (1e-4, 1e-5, 1e-6):
        mat_u = run_exe(td, exe_ur, tag=f"tau_{tau:.0e}", overrides={"Rcontact": R_small, "gap0": gap0, "tau": tau},
                        stop_time=0.55, step_size=1e-4, tolerance=1e-10)
        ru = _extract_p76_run(mat_u, t_strike_nom=t_strike_nom, step_size=1e-4, tol=1e-10, t_stop=0.55, has_compliant_stops=False)
        assert 2 in ru["ab_modes"] and 1 not in ru["ab_modes"], f"expected elastic rebound, got modes {ru['ab_modes']}"
        err_t = abs(ru["observables"]["t_align"] - tgt_sim["t_align"])
        err_v = abs(ru["observables"]["vyA"] - tgt_sim["vyA"])
        errs_ur.append((tau, err_v, err_t, ru["observables"]))
        print(f"  [2f] PlanarRope+UnilateralStop1D(e=1, tau={tau:.0e}): vyA={ru['observables']['vyA']:.6f} "
              f"(err={err_v:.2e}), t_al={ru['observables']['t_align']:.6f} (err={err_t:.2e}), modes={ru['ab_modes']}")
    assert errs_ur[-1][1] < 2e-5 and errs_ur[-1][2] < 2e-5
    # Explicitly assert ~10x O(tau) convergence rate across 1e-4 -> 1e-5 -> 1e-6!
    assert errs_ur[0][1] / errs_ur[1][1] > 8.0 and errs_ur[1][1] / errs_ur[2][1] > 8.0, f"expected ~10x O(tau) on vyA: {errs_ur}"
    assert errs_ur[0][2] / errs_ur[1][2] > 8.0 and errs_ur[1][2] / errs_ur[2][2] > 8.0, f"expected ~10x O(tau) on t_align: {errs_ur}"


# =============================================================================
# SUITE 3: SplineRollerCoaster2D — External Qualification & Ratio Sensitivity
# =============================================================================

def _build_coaster_companion_mo() -> str:
    src = RC_MO.read_text(encoding="utf-8")
    return (
        src
        .replace("within CurvedContactV1C;\r\n", "")
        .replace("within CurvedContactV1C;\n", "")
        .replace("model SplineRollerCoaster2D", "model CoasterRatioHarness")
        .replace("end SplineRollerCoaster2D;", "end CoasterRatioHarness;")
        .replace("parameter Boolean animate = true", "parameter Boolean animate = false")
        .replace(
            'parameter Real cNorm(unit = "N/m", min = 1e4, max = 2e5) = 5e4 "Normal contact stiffness";',
            'parameter Real cTrack(unit = "N/m", min = 1e3) = 1e6 "Track contact stiffness";\n'
            '  parameter Real cPair(unit = "N/m", min = 1e3) = 1e6 "Ball-ball contact stiffness";',
        )
        .replace(
            'parameter Real dNorm(unit = "N.s/m", min = 5.0, max = 200.0) = 45.0 "Normal contact damping";',
            'parameter Real dTrack(unit = "N.s/m", min = 0.0) = 201.2461179749811 "Track contact damping";\n'
            '  parameter Real dPair(unit = "N.s/m", min = 0.0) = 201.2461179749811 "Ball-ball contact damping";',
        )
        .replace("s1Spline(c = cNorm, d = dNorm", "s1Spline(c = cTrack, d = dTrack")
        .replace("s1Catch(c = cNorm, d = dNorm", "s1Catch(c = cTrack, d = dTrack")
        .replace("s2Spline(c = cNorm, d = dNorm", "s2Spline(c = cTrack, d = dTrack")
        .replace("s2Catch(c = cNorm, d = dNorm", "s2Catch(c = cTrack, d = dTrack")
        .replace("sPair12(c = cNorm, d = dNorm)", "sPair12(c = cPair, d = dPair)")
    )


def _extract_coaster_run(
    mat: Path,
    *,
    step_size: float,
    tol: float,
    t_stop: float,
    expected_c_track: float,
    expected_d_track: float,
    expected_c_pair: float,
    expected_d_pair: float,
    event_window_start: float = 0.0,
) -> dict[str, Any]:
    res = OmcResult(mat)
    try:
        # Verify realized parameters!
        cT_r = float(res.trajectory("s1Spline.c")[0])
        dT_r = float(res.trajectory("s1Spline.d")[0])
        cP_r = float(res.trajectory("sPair12.c")[0])
        dP_r = float(res.trajectory("sPair12.d")[0])
        assert abs(cT_r - expected_c_track) <= 1e-6 * max(1.0, expected_c_track), (cT_r, expected_c_track)
        assert abs(dT_r - expected_d_track) <= 1e-6 * max(1.0, expected_d_track), (dT_r, expected_d_track)
        assert abs(cP_r - expected_c_pair) <= 1e-6 * max(1.0, expected_c_pair), (cP_r, expected_c_pair)
        assert abs(dP_r - expected_d_pair) <= 1e-6 * max(1.0, expected_d_pair), (dP_r, expected_d_pair)

        t = res.trajectory("time")
        e_tot = res.trajectory("E_tot")
        px = res.trajectory("Px_tot")
        dE = float(np.max(np.abs(e_tot - e_tot[0])))
        dPx = float(np.max(np.abs(px - px[0])))
        assert dE < 1e-4, f"coaster E_tot drift {dE}"
        assert dPx < 1e-6, f"coaster Px_tot drift {dPx}"

        sched = scheduled_grid(0.0, t_stop, step_size)
        m_ev = t >= event_window_start - 1e-12
        t_ev = t[m_ev]
        eps: dict[str, Any] = {}
        eps_ev: dict[str, Any] = {}
        sigs_ev: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        raw_channels: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray | None]] = {}
        max_delta: dict[str, float] = {}
        max_curv_pen: dict[str, float] = {}

        for cname, stop, port in [
            ("b1Spline", "s1Spline", "b1Spline"),
            ("b1Catch", "s1Catch", "b1Catch"),
            ("b2Catch", "s2Catch", "b2Catch"),
            ("pair12", "sPair12", "pair12"),
        ]:
            act = res.trajectory(f"{stop}.active")
            h = res.trajectory(f"{stop}.h")
            delta = cc.reconstruct_active_delta(h, act)
            N = res.trajectory(f"{stop}.N")
            gr = res.trajectory(f"{stop}.gapRate")
            avail = res.trajectory(f"{port}.available") if cname != "pair12" else None
            raw_channels[cname] = (delta, N, gr, act, avail)
            eps[cname] = cc.extract_contact_episodes(
                cname, t, delta, N, gap_rate=gr, available=avail, active=act, scheduled_times=sched
            )
            eps_ev[cname] = cc.extract_contact_episodes(
                cname, t_ev, delta[m_ev], N[m_ev],
                gap_rate=gr[m_ev], available=(avail[m_ev] if avail is not None else None),
                active=act[m_ev], scheduled_times=sched,
            )
            sigs_ev[cname] = (t_ev, N[m_ev])
            max_delta[cname] = eps[cname]["max_delta"]
            if cname in ("b1Spline", "b1Catch", "b2Catch"):
                kappa_arr = np.abs(res.trajectory(f"{port}.qr.kappa"))
                max_curv_pen[cname] = float(np.max(delta * kappa_arr))

        seq = cc.extract_event_sequence(
            eps_ev,
            signals_by_contact=sigs_ev,
            time_tol=2e-3,
            min_impulse=0.05,
            max_omitted_impulse_total=0.20,
            min_overlap_impulse=0.05,
        )
        p12_list = eps["pair12"]["force_episodes"]
        assert len(p12_list) >= 1, f"no pair12 impact in {mat.name}"
        p0 = p12_list[0]
        # Consistent post-launch pre-strike approach window [0.80, t_pair12 - 1e-4] across ALL 4 contacts
        # (used in Gates 1, 2, AND 3; earlier [0.0, 0.76] contains a genuine stiffness-dependent b2Catch Zeno
        # settling cascade at 0.08-0.525 s plus a 0.18 ms cart-jolt micro-lift at 0.7558 s when cTrack = 1.6e7).
        m_pre = (t >= 0.80) & (t <= p0["t_on"] - 1e-4)
        t_pre = t[m_pre]
        eps_pre: dict[str, Any] = {}
        sigs_pre: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        for cname, (delta, N, gr, act, avail) in raw_channels.items():
            eps_pre[cname] = cc.extract_contact_episodes(
                cname, t_pre, delta[m_pre], N[m_pre],
                gap_rate=gr[m_pre], available=(avail[m_pre] if avail is not None else None),
                active=act[m_pre], scheduled_times=sched,
            )
            sigs_pre[cname] = (t_pre, N[m_pre])
        seq_pre = cc.extract_event_sequence(
            eps_pre,
            signals_by_contact=sigs_pre,
            time_tol=2e-3,
            min_impulse=0.05,
            max_omitted_impulse_total=0.20,
            min_overlap_impulse=0.05,
        )
        # Post-first-strike observables at t = 1.15 s (or end if t_stop < 1.15)
        t_eval = min(1.15, t_stop)
        idx_eval = int(np.searchsorted(t, t_eval))
        idx_eval = min(idx_eval, len(t) - 1)
        vb1_115 = float(res.trajectory("ball1.v[1]")[idx_eval])
        vb2_115 = float(res.trajectory("ball2.v[1]")[idx_eval])
        b1x_end = float(res.trajectory("ball1.r[1]")[-1])
        b2x_end = float(res.trajectory("ball2.r[1]")[-1])
        cx_end = float(res.trajectory("cart.r[1]")[-1])

        return {
            "tolerance": tol,
            "step_size": step_size,
            "dE": dE,
            "dPx": dPx,
            "E_tot_0": float(e_tot[0]),
            "E_tot_end": float(e_tot[-1]),
            "Px_tot_0": float(px[0]),
            "Px_tot_end": float(px[-1]),
            "episodes": eps,
            "episodes_window": eps_ev,
            "episodes_pre": eps_pre,
            "event_sequence": seq,
            "event_sequence_pre": seq_pre,
            "max_delta_by_contact": max_delta,
            "max_curvature_pen_by_contact": max_curv_pen,
            "n_pair12": len(p12_list),
            "observables": {
                "t_pair12": p0["t_on"],
                "J_pair12_1": p0["impulse"],
                "vb1_115": vb1_115,
                "vb2_115": vb2_115,
                "b1x_end": b1x_end,
                "b2x_end": b2x_end,
                "dx_b2_b1_end": b2x_end - b1x_end,
                "cx_end": cx_end,
            },
        }
    finally:
        res.close()


def run_suite_3(td: Path) -> None:
    print("\n=== SUITE 3: SplineRollerCoaster2D — External Qualification & Ratio Sensitivity ===")
    # 3a. Confirm SplineRollerCoaster2D.mo is unmodified vs git HEAD
    gdiff = subprocess.run(
        ["git", "-C", str(REPO), "diff", "--", str(RC_MO)],
        capture_output=True, text=True, check=True,
    )
    assert gdiff.stdout.strip() == "", "SplineRollerCoaster2D.mo must remain unmodified!"

    exe_orig = build_exe(
        td, None, "CurvedContactV1C.SplineRollerCoaster2D", "rc_orig",
        extra_files=[RC_PKG], stop_time=2.0, intervals=500, tolerance=1e-8,
    )
    exe_har = build_exe(
        td, _build_coaster_companion_mo(), "CoasterRatioHarness", "rc_har",
        stop_time=1.20, intervals=6000, tolerance=1e-10,
    )

    # 3b. Negative control 1 & 2: default cNorm=5e4, dt=0.004 fails Gate 1 (pulse resolution) AND Gate 2 (penetration)
    mat_5e4_c = run_exe(td, exe_orig, tag="5e4_c", overrides={"cNorm": 5e4, "dNorm": 45.0},
                        stop_time=2.0, step_size=0.004, tolerance=1e-8)
    mat_5e4_t = run_exe(td, exe_orig, tag="5e4_t", overrides={"cNorm": 5e4, "dNorm": 45.0},
                        stop_time=2.0, step_size=0.004, tolerance=1e-10)
    mat_5e4_g = run_exe(td, exe_orig, tag="5e4_g", overrides={"cNorm": 5e4, "dNorm": 45.0},
                        stop_time=2.0, step_size=0.0005, tolerance=1e-8)
    r5c = _extract_coaster_run(mat_5e4_c, step_size=0.004, tol=1e-8, t_stop=2.0,
                               expected_c_track=5e4, expected_d_track=45.0, expected_c_pair=5e4, expected_d_pair=45.0)
    r5t = _extract_coaster_run(mat_5e4_t, step_size=0.004, tol=1e-10, t_stop=2.0,
                               expected_c_track=5e4, expected_d_track=45.0, expected_c_pair=5e4, expected_d_pair=45.0)
    r5g = _extract_coaster_run(mat_5e4_g, step_size=0.0005, tol=1e-8, t_stop=2.0,
                               expected_c_track=5e4, expected_d_track=45.0, expected_c_pair=5e4, expected_d_pair=45.0)
    g1_neg = cc.audit_numerical_refinement(
        r5c, r5t, r5g, {"t_pair12": 1e-3, "b1x_end": 1e-2},
        pulse_rel_tol=0.02, min_pulse_impulse=0.2, min_scheduled_interior=4, max_dt_fraction=0.35,
        check_pulse_coverage_on="baseline",
    )
    assert not g1_neg["passed"] and g1_neg["status"] == "NUMERICAL_UNRESOLVED", g1_neg
    pen_5e4_R = r5g["max_delta_by_contact"]["pair12"] / 0.08
    assert pen_5e4_R > 0.05, f"expected >5% R penetration at 5e4; got {pen_5e4_R}"
    assert r5g["observables"]["dx_b2_b1_end"] < -0.20, "expected b1 > b2 ordering at cNorm=5e4"
    print(f"  [3a] Negative controls (cNorm=5e4, dt=0.004) PASS: Gate 1 refused ({len(g1_neg['failures'])} issues; "
          f"pair12 peak {r5c['max_delta_by_contact']['pair12']*1e3:.3f}->{r5g['max_delta_by_contact']['pair12']*1e3:.3f} mm), "
          f"penetration={pen_5e4_R*100:.2f}%R, b2-b1={r5g['observables']['dx_b2_b1_end']:+.4f} m")

    # 3c. Negative control 3: late t=2.0s tight position refusal on unmodified SplineRollerCoaster2D
    late_levels = []
    for cN in (1e6, 4e6, 1.6e7):
        dN = 45.0 * math.sqrt(cN / 5e4)
        mat_l = run_exe(td, exe_orig, tag=f"late_{cN:.0e}", overrides={"cNorm": cN, "dNorm": dN},
                        stop_time=2.0, step_size=0.0005, tolerance=1e-10)
        rl = _extract_coaster_run(mat_l, step_size=0.0005, tol=1e-10, t_stop=2.0,
                                  expected_c_track=cN, expected_d_track=dN, expected_c_pair=cN, expected_d_pair=dN)
        rl["stiffness_scale"] = cN
        late_levels.append(rl)
    # Confirm b2 > b1 ordering flips and stays positive >= +0.15 m for all c >= 1e6
    for lv in late_levels:
        assert lv["observables"]["dx_b2_b1_end"] > 0.15, lv["observables"]
    g2_late_tight = cc.audit_stiffness_convergence(
        late_levels, {"b1x_end": 0.01}, {"pair12": 0.08, "b1Spline": 0.08, "b1Catch": 0.08, "b2Catch": 0.08},
        damping_policy="fixed d/sqrt(c) = 45/sqrt(5e4) (original model)", max_pen_ratio=0.02, max_curvature_pen=0.02,
    )
    assert not g2_late_tight["passed"] and g2_late_tight["status"] == "EVENT_REGIME_FLIP", g2_late_tight
    assert "signed_difference_reversal_above_noise" in g2_late_tight["observable_details"]["b1x_end"]["notes"], g2_late_tight
    print(f"  [3b] Late t=2.0s multi-bounce negative control PASS: Gate 2 refused ±0.01 m on b1x_end "
          f"({g2_late_tight['status']} + sign reversal: {[round(v['observables']['b1x_end'], 4) for v in late_levels]}), "
          f"while ordering b2-b1={[round(v['observables']['dx_b2_b1_end'], 4) for v in late_levels]} > +0.15 m")

    # 3d. Companion harness equivalence check against unmodified SplineRollerCoaster2D at ratio=1.0, c=4e6
    c_eq = 4e6
    d_eq = 45.0 * math.sqrt(c_eq / 5e4)
    mat_orig_eq = run_exe(td, exe_orig, tag="eq_orig", overrides={"cNorm": c_eq, "dNorm": d_eq},
                          stop_time=1.20, step_size=1e-4, tolerance=1e-10)
    mat_har_eq = run_exe(td, exe_har, tag="eq_har",
                         overrides={"cTrack": c_eq, "dTrack": d_eq, "cPair": c_eq, "dPair": d_eq},
                         stop_time=1.20, step_size=1e-4, tolerance=1e-10)
    ro_eq = _extract_coaster_run(mat_orig_eq, step_size=1e-4, tol=1e-10, t_stop=1.20,
                                 expected_c_track=c_eq, expected_d_track=d_eq, expected_c_pair=c_eq, expected_d_pair=d_eq)
    rh_eq = _extract_coaster_run(mat_har_eq, step_size=1e-4, tol=1e-10, t_stop=1.20,
                                 expected_c_track=c_eq, expected_d_track=d_eq, expected_c_pair=c_eq, expected_d_pair=d_eq)
    assert ro_eq["event_sequence"]["signature"] == rh_eq["event_sequence"]["signature"]
    assert abs(ro_eq["E_tot_0"] - rh_eq["E_tot_0"]) < 1e-9 and abs(ro_eq["E_tot_end"] - rh_eq["E_tot_end"]) < 1e-5
    assert abs(ro_eq["Px_tot_0"] - rh_eq["Px_tot_0"]) < 1e-12 and abs(ro_eq["Px_tot_end"] - rh_eq["Px_tot_end"]) < 1e-6
    for cname in ("b1Spline", "b1Catch", "b2Catch", "pair12"):
        assert abs(ro_eq["max_delta_by_contact"][cname] - rh_eq["max_delta_by_contact"][cname]) < 1e-6
    for cname in ("b1Spline", "b1Catch", "b2Catch"):
        assert abs(ro_eq["max_curvature_pen_by_contact"][cname] - rh_eq["max_curvature_pen_by_contact"][cname]) < 1e-6
    for obs in ("t_pair12", "J_pair12_1", "vb1_115", "vb2_115"):
        assert abs(ro_eq["observables"][obs] - rh_eq["observables"][obs]) < 1e-5, (obs, ro_eq["observables"][obs], rh_eq["observables"][obs])
    print("  [3c] Companion harness vs unmodified SplineRollerCoaster2D equivalence (ratio=1.0) PASS (E_tot/Px_tot/deltas/obs < 1e-5)")

    # 3e. Full 3-gate qualification across relative-stiffness ratios cPair/cTrack in {0.25, 1.0, 2.5}
    # Consistent causal windows per observable across Gates 1, 2, AND 3 (with min_pulse_impulse=0.05 matching event sequence):
    #   - Pre-strike approach t_pair12: window [0.80, t_pair12 - 1e-4] across all 4 contacts (tol=8 ms -> CONVERGED_RIGID_LIKE)
    #   - Bowl-pinch (J_pair12_1, vb1_115): window [0.95, 1.20] across all 4 contacts -> CONVERGED_PATH_DEPENDENT
    # Each ratio path scales from min(cTrack, cPair) in {1e6, 4e6, 1.6e7} so the softer contact is in the asymptotic O(c^-1/2) regime.
    geom_scales_rc = {"pair12": 0.08, "b1Spline": 0.08, "b1Catch": 0.08, "b2Catch": 0.08}
    obs_tols_t1 = {"t_pair12": 8e-3}
    obs_tols_pinch = {"J_pair12_1": 0.25, "vb1_115": 0.10}

    def _window_view(rec: dict[str, Any], which: str) -> dict[str, Any]:
        if which == "pre":
            return {**rec, "episodes": rec["episodes_pre"], "event_sequence": rec["event_sequence_pre"]}
        return {**rec, "episodes": rec["episodes_window"], "event_sequence": rec["event_sequence"]}

    rc_paths_t1: dict[str, dict[str, Any]] = {}
    rc_paths_pinch: dict[str, dict[str, Any]] = {}

    for ratio in (0.25, 1.0, 2.5):
        rname = f"ratio_{ratio:.2f}"
        dpol = f"fixed d/sqrt(c) = 45/sqrt(5e4), cPair/cTrack = {ratio:.2f}"
        c_track_levels = tuple(c_min / min(1.0, ratio) for c_min in (1e6, 4e6, 1.6e7))
        levels_r = []
        for cT in c_track_levels:
            cP = ratio * cT
            dT = 45.0 * math.sqrt(cT / 5e4)
            dP = 45.0 * math.sqrt(cP / 5e4)
            step_lv = 1e-4 if max(cT, cP) <= 1.6e7 else 4e-5
            mat_r = run_exe(
                td, exe_har, tag=f"{rname}_c{cT:.0e}",
                overrides={"cTrack": cT, "dTrack": dT, "cPair": cP, "dPair": dP},
                stop_time=1.20, step_size=step_lv, tolerance=1e-10,
            )
            rec = _extract_coaster_run(mat_r, step_size=step_lv, tol=1e-10, t_stop=1.20,
                                       expected_c_track=cT, expected_d_track=dT, expected_c_pair=cP, expected_d_pair=dP,
                                       event_window_start=0.95)
            rec["stiffness_scale"] = cT
            levels_r.append(rec)

        cT_f = c_track_levels[-1]
        cP_f = ratio * cT_f
        dT_f = 45.0 * math.sqrt(cT_f / 5e4)
        dP_f = 45.0 * math.sqrt(cP_f / 5e4)
        step_fine = 5e-5 if max(cT_f, cP_f) <= 1.6e7 else 4e-5
        step_base = 2.0 * step_fine
        m_b = run_exe(td, exe_har, tag=f"{rname}_g1b",
                      overrides={"cTrack": cT_f, "dTrack": dT_f, "cPair": cP_f, "dPair": dP_f},
                      stop_time=1.20, step_size=step_base, tolerance=1e-9)
        rb = _extract_coaster_run(m_b, step_size=step_base, tol=1e-9, t_stop=1.20,
                                  expected_c_track=cT_f, expected_d_track=dT_f, expected_c_pair=cP_f, expected_d_pair=dP_f,
                                  event_window_start=0.95)
        if abs(levels_r[-1]["step_size"] - step_base) < 1e-12:
            rt = levels_r[-1]
            rc_comb = None
            cov_on = "grid_refined"
        else:
            m_t = run_exe(td, exe_har, tag=f"{rname}_g1t",
                          overrides={"cTrack": cT_f, "dTrack": dT_f, "cPair": cP_f, "dPair": dP_f},
                          stop_time=1.20, step_size=step_base, tolerance=1e-10)
            rt = _extract_coaster_run(m_t, step_size=step_base, tol=1e-10, t_stop=1.20,
                                      expected_c_track=cT_f, expected_d_track=dT_f, expected_c_pair=cP_f, expected_d_pair=dP_f,
                                      event_window_start=0.95)
            rc_comb = levels_r[-1]
            cov_on = "combined_refined"
        m_g = run_exe(td, exe_har, tag=f"{rname}_g1g",
                      overrides={"cTrack": cT_f, "dTrack": dT_f, "cPair": cP_f, "dPair": dP_f},
                      stop_time=1.20, step_size=step_fine, tolerance=1e-9)
        rg_pure = _extract_coaster_run(m_g, step_size=step_fine, tol=1e-9, t_stop=1.20,
                                       expected_c_track=cT_f, expected_d_track=dT_f, expected_c_pair=cP_f, expected_d_pair=dP_f,
                                       event_window_start=0.95)

        # Gate 1 & Gate 2 on pre-strike approach window [0.80, t_pair12 - 1e-4]
        g1_t1 = cc.audit_numerical_refinement(
            _window_view(rb, "pre"), _window_view(rt, "pre"), _window_view(rg_pure, "pre"), obs_tols_t1,
            combined_refined=(_window_view(rc_comb, "pre") if rc_comb is not None else None),
            pulse_rel_tol=0.05, min_pulse_impulse=0.05, min_scheduled_interior=4, max_dt_fraction=0.35,
            check_pulse_coverage_on=cov_on,
        )
        assert g1_t1["passed"], f"{rname} Gate 1 (t_pair12) failed: {g1_t1['failures']}"

        levels_pre = [_window_view(lv, "pre") for lv in levels_r]
        g2_t1 = cc.audit_stiffness_convergence(
            levels_pre, obs_tols_t1, geom_scales_rc,
            damping_policy=dpol, max_pen_ratio=0.02, max_curvature_pen=0.02,
            noise_floor_by_obs=g1_t1["u_num"],
        )
        assert g2_t1["passed"], f"{rname} Gate 2 (t_pair12) failed: {g2_t1['failures']}"

        # Gate 1 & Gate 2 on bowl-pinch causal window [0.95, 1.20]
        g1_pinch = cc.audit_numerical_refinement(
            _window_view(rb, "win"), _window_view(rt, "win"), _window_view(rg_pure, "win"), obs_tols_pinch,
            combined_refined=(_window_view(rc_comb, "win") if rc_comb is not None else None),
            pulse_rel_tol=0.05, min_pulse_impulse=0.05, min_scheduled_interior=4, max_dt_fraction=0.35,
            check_pulse_coverage_on=cov_on,
        )
        assert g1_pinch["passed"], f"{rname} Gate 1 (pinch) failed: {g1_pinch['failures']}"

        levels_win = [_window_view(lv, "win") for lv in levels_r]
        g2_pinch = cc.audit_stiffness_convergence(
            levels_win, obs_tols_pinch, geom_scales_rc,
            damping_policy=dpol, max_pen_ratio=0.02, max_curvature_pen=0.02,
            noise_floor_by_obs=g1_pinch["u_num"],
        )
        assert g2_pinch["passed"], f"{rname} Gate 2 (pinch) failed: {g2_pinch['failures']}"

        fin = levels_r[-1]["observables"]
        curv_s = levels_r[-1]["max_curvature_pen_by_contact"]["b1Spline"]
        curv_c = max(levels_r[-1]["max_curvature_pen_by_contact"]["b1Catch"],
                     levels_r[-1]["max_curvature_pen_by_contact"]["b2Catch"])
        ov_pairs = [ov["contacts"] for ov in levels_r[-1]["event_sequence"]["overlaps"] if ov["significant"]]
        assert ("b2Catch", "pair12") in ov_pairs, f"expected significant (b2Catch, pair12) overlap; got {ov_pairs}"

        rc_paths_t1[rname] = {
            "ratio": ratio, "damping_policy": dpol,
            "numerical": g1_t1, "stiffness": g2_t1,
            "observables": fin, "signature": g2_t1["finest_signature"],
        }
        rc_paths_pinch[rname] = {
            "ratio": ratio, "damping_policy": dpol,
            "numerical": g1_pinch, "stiffness": g2_pinch,
            "observables": fin, "signature": g2_pinch["finest_signature"],
        }
        print(f"  [3d] {rname} G1/G2 PASS: t1={fin['t_pair12']:.5f}s, J1={fin['J_pair12_1']:.4f} N.s, "
              f"vb1@1.15={fin['vb1_115']:+.4f}, d*k_spl={curv_s:.4e}, d*k_catch={curv_c:.4e}")

    # Gate 3: pre-strike t_pair12 -> CONVERGED_RIGID_LIKE; bowl-pinch J1 & topology -> CONVERGED_PATH_DEPENDENT!
    g3_t1 = cc.audit_ratio_sensitivity(rc_paths_t1, obs_tols_t1)
    assert g3_t1["verdict"] == "CONVERGED_RIGID_LIKE", g3_t1
    g3_pinch = cc.audit_ratio_sensitivity(rc_paths_pinch, obs_tols_pinch)
    assert g3_pinch["verdict"] == "CONVERGED_PATH_DEPENDENT", g3_pinch
    assert "J_pair12_1" in g3_pinch["shifted_observables"] and g3_pinch["topology_differs"], g3_pinch
    vb_sp = g3_pinch["observable_spreads"]["vb1_115"]
    j1_sp = g3_pinch["observable_spreads"]["J_pair12_1"]
    assert j1_sp["status"] == "CONFIRMED_SHIFT" and vb_sp["status"] == "UNRESOLVED", (j1_sp, vb_sp)
    print(f"  [3e] Gate 3 Coaster verdicts PASS: t_pair12 -> {g3_t1['verdict']} "
          f"(spread={g3_t1['observable_spreads']['t_pair12']['spread']:.2e} s); "
          f"bowl-pinch -> {g3_pinch['verdict']} (J1 spread={j1_sp['spread']:.3f} vs u_pair={j1_sp['within_path_uncertainty_pair']:.3f} [{j1_sp['status']}], "
          f"vb1 spread={vb_sp['spread']:.3f} vs u_pair={vb_sp['within_path_uncertainty_pair']:.3f} [{vb_sp['status']}], topology_differs={g3_pinch['topology_differs']})")


def main() -> None:
    t0 = time.perf_counter()
    run_suite_0_adversarial()
    with tempfile.TemporaryDirectory(prefix="sollab_compliant_qual_") as tmp:
        td = Path(tmp)
        run_suite_1(td)
        run_suite_2(td)
        run_suite_3(td)
    print(f"\nALL SUITES (0-3) PASSED in {time.perf_counter() - t0:.1f}s (0 generated bytes left on disk)")


if __name__ == "__main__":
    main()
