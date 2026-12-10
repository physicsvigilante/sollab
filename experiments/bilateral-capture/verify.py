"""Self-cleaning native OMC 1.28-dev qualification suite for Sollab bilateral capture & constraint activation.

Covers:
  Sollab.Mechanics.BilateralLock1D
  Sollab.Mechanics.RotationalLock1D
  Sollab.Mechanics.FrameLock2D
  tools/unilateral_impact.py (check_active_set_rank, bilateral_activation)

Suites:
  1. Core swinging gravity-loaded hinged rod (Pin & Weld): O(tau) convergence, tolerance refinement,
     explicit onset/exit timestamp assertions, and matched [t0, t0+tau] pivot-impulse reconciliation
     at ALL THREE pulse widths (1e-4, 1e-5, 1e-6) against independent mech_sb + exact Phase-2 restart.
  2. Simultaneous multi-body captures & broader constraint activation:
     - SardanaII462Q51 (free rod, 2 simultaneous particles, Pin & Weld, zero duplicate bodies) vs OMC
       operating_point mobility + mech_sb; moving/spinning/gravity variant with full lock & slip assertions
     - 2 simultaneous welds on a hinged rod under gravity (8 coupled constraints, matched-window pivot impulse)
     - Colliding spinning disks (CircleCirclePort + FrameLock2D) vs mech_sb
     - Eccentric two-bar weld (FixedTranslation on frame_b, rotated moving carrier) vs mech_sb
     - Start-locked payload detachment (FrameLock2D(lockStart=true))
     - Double-pendulum knee lock/unlock + RotationalLock1D lockStart/maxTorque/negative-velocity work closure
     - Line-slide capture (PointLinePort.normal + BilateralLock1D), Prismatic lock, PlanarRope clamp
     - Bilateral capture lifting a block off a unilateral floor (FrameLock2D + UnilateralStop1D)
  3. Astra Gate 1 & Review Regressions (build-separated fail-closed guards):
     - 3a: lockStart nonzero initial speed refusal
     - 3b: Pin with maxTorque > 0 refusal
     - 3c-mid: Astra's +0.5 J midpoint coincident-impulse counterexample caught by vExitTol
     - 3c-exit: Astra's exact pulse-exit (t0 + tau) reinit counterexample caught by Hold velocity guard
     - 3d-disp: maxArrestDisp sweep refusal
     - 3d-rev: Reversing-carrier mid-pulse excursion (0 endpoint angle & speed) caught by continuous maxFrameRotation
     - 3e: Unrepresentable pulse interval (time + tau == time) refusal
     - 3f: lockStart = true initial overload (|F(0)| > maxForce) init refusal
     - 3g: lockStart = false with engage(0) == true init refusal
     - 3h: Held release = true suppresses engagement in Free mode (0 locks, 0 work)
  4. Astra Gate 2a (closed-loop capture & rank/indeterminacy checks):
     - Regular 1-DOF crank-slider closed-loop lock via BilateralLock1D & RotationalLock1D vs OMC operating_point mobility
     - Overconstrained 2-row pin on 1-DOF crank tip (rank 1/2) & Stress S1 redundant double weld (rank 3/6)
     - Indefinite counterexamples ([[1,1],[1,0]], [[1e-12,1e-3],[1e-3,1]]) rejected; mixed-scale diag(1,1e-12) &
       diag(1e-2,1e-2,1e8) accepted full-rank (cond = 1.0)
  5. Astra Gate 2b (overlapping bilateral pulse & elastic UnilateralStop1D rebound):
     - Same-DOF overlap fails closed (singular DAE), distinct-DOF overlap caught by assembly monitor,
       arbitrated engagement yields exact elastic rebound (v+ = +1.6 m/s)
  6. Astra Gate 2c (release, pure-couple maxTorque, hysteretic recapture & simultaneous dual-latch trips):
     - maxForce breakaway while engage (gap <= 0) stays continuously true (0 same-timestamp reacquisition)
     - Hysteretic re-arm recapture after genuine engage clearance
     - Pure-couple maxTorque breakaway (Fmag == 0, releaseReason == 3)
     - Simultaneous symmetric dual-latch breakaway

Follows assessments/STORAGE-RETENTION-POLICY.md: runs strictly inside tempfile.TemporaryDirectory()
with redirected TEMP/TMP so 0 generated build/MAT bytes remain on disk.
"""
from __future__ import annotations

import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
WORKSPACE = REPO.parent
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(WORKSPACE / "shared"))
sys.path.insert(0, str(WORKSPACE / ".assessment-refs" / "mech_sb" / "src"))

import native_toolchain as nt  # noqa: E402
import sollab_analysis as sa  # noqa: E402
import unilateral_impact as ui  # noqa: E402
from sollab_scene_core import OmcResult  # noqa: E402
from physics_sandbox.impact import solve_constraint_activation_impulse  # noqa: E402

OMC = nt.OM / "bin" / "omc.exe"
SOLLAB_PKG = (REPO / "Sollab" / "package.mo").as_posix()
PM_PKG = nt.PM.as_posix()


def build_exe(
    td: Path,
    mo_code: str,
    model_name: str,
    prefix: str,
    *,
    stop_time: float = 1.0,
    intervals: int = 500,
    tolerance: float = 1e-10,
) -> Path:
    sub_tmp = td / f"tmp_{prefix}"
    sub_tmp.mkdir(exist_ok=True)
    env = nt.environment()
    env["TEMP"] = str(sub_tmp)
    env["TMP"] = str(sub_tmp)
    mo_path = td / f"{prefix}.mo"
    mo_path.write_text(mo_code, encoding="utf-8")
    mos = td / f"{prefix}.mos"
    mos.write_text(
        "\n".join([
            'loadModel(Modelica, {"4.1.0"});',
            f'loadFile("{PM_PKG}");',
            f'loadFile("{SOLLAB_PKG}");',
            f'loadFile("{mo_path.as_posix()}");',
            f'buildModel({model_name}, stopTime={stop_time}, numberOfIntervals={intervals}, tolerance={tolerance}, fileNamePrefix="{prefix}", outputFormat="mat");',
            "getErrorString();",
        ]),
        encoding="utf-8",
    )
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
    expect_fail: bool = False,
) -> tuple[Path, str, int]:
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
    ov = dict(overrides or {})
    if ov:
        all_ov = [f"{k}={v:.16g}" if isinstance(v, float) else f"{k}={v}" for k, v in ov.items()]
        cmd.append("-override=" + ",".join(all_ov))
    r = subprocess.run(cmd, cwd=str(td), env=env, capture_output=True, text=True, timeout=120)
    log = r.stdout + "\n" + r.stderr
    if expect_fail:
        assert r.returncode != 0 or "The simulation finished successfully." not in log, (
            f"Expected failure for {exe.stem} ({tag}), but simulation succeeded:\n{log[-1000:]}"
        )
    else:
        assert r.returncode == 0 and "The simulation finished successfully." in log, (
            f"Simulation {exe.stem} ({tag}) failed (rc={r.returncode}):\n{log[-1500:]}"
        )
    return td / mat_name, log, r.returncode


# =============================================================================
# SUITE 1: Swinging Hinged Rod (Pin & Weld) — O(tau), Tolerance & Matched-Window Impulse
# =============================================================================
def suite_1_swinging_hinged_rod() -> None:
    print("1. Swinging Gravity-Loaded Hinged Rod (Pin & Weld) vs. mech_sb & Exact Phase-2")
    single_mo = r'''
model SwingingRodSingle
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;
  parameter Boolean isWeld = false annotation(Evaluate = true);
  parameter SI.Time tau = 1e-5;
  parameter Real mRod = 3.0;
  parameter Real L = 1.2;
  parameter Real mP = 0.5;
  parameter Real Ip = 0.04;
  parameter Real g = 9.81;

  inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, animateWorld = false, animateGravity = false);
  PM.Parts.Fixed support(r = {0, 0});
  PM.Joints.Revolute pivot(animate = false, phi(start = -0.35, fixed = true), w(start = 1.5, fixed = true));
  PM.Parts.FixedTranslation toCOM(r = {0, -L/2}, animate = false);
  PM.Parts.FixedRotation strikeFace(alpha = Modelica.Constants.pi/2, animate = false);
  PM.Parts.Body rod(m = mRod, I = mRod*L^2/12, animate = false);
  PM.Parts.Body particle(m = mP, I = Ip, animate = false,
    r(start = {-0.45, -0.75}, each fixed = true),
    v(start = {3.2, 0.8}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 8.0, fixed = true));

  // Trigger-only geometry port (normal/tangent unconnected -> zero wrench!) + atomic FrameLock2D
  SM.PointLinePort face(sMin = -L, sMax = 0.0, animate = false);
  SM.FrameLock2D lock(weld = isWeld, tau = tau, useEngage = true, useRelease = false);

  Real pivotInertia = mRod*L^2/3;
  Real H_pivot = pivotInertia*pivot.w + mP*(particle.r[1]*particle.v[2] - particle.r[2]*particle.v[1]) + Ip*particle.w;
  Real gravAngImp(start = 0, fixed = true);
  Real H_corr = H_pivot - gravAngImp;
  Real pivotImpX(start = 0, fixed = true);
  Real pivotImpY(start = 0, fixed = true);
  Real E_mech = 0.5*pivotInertia*pivot.w^2 + mRod*g*rod.r[2]
              + 0.5*mP*(particle.v*particle.v) + 0.5*Ip*particle.w^2 + mP*g*particle.r[2];
  Real E_ledger = E_mech - lock.work;
equation
  connect(support.frame, pivot.frame_a);
  connect(pivot.frame_b, toCOM.frame_a);
  connect(toCOM.frame_b, rod.frame_a);
  connect(pivot.frame_b, strikeFace.frame_a);
  connect(strikeFace.frame_b, face.line);
  connect(particle.frame_a, face.point);
  connect(strikeFace.frame_b, lock.frame_a);
  connect(particle.frame_a, lock.frame_b);
  lock.engage = face.onSurface and face.gap <= 0.0 and face.normalSpeed < 0.0;
  der(gravAngImp) = -g*(mRod*rod.r[1] + mP*particle.r[1]);
  der(pivotImpX) = pivot.frame_a.fx;
  der(pivotImpY) = pivot.frame_a.fy;
end SwingingRodSingle;
'''
    phase2_mo = r'''
model SwingingRodPhase2
  import PM = PlanarMechanics;
  parameter Boolean isWeld = false annotation(Evaluate = true);
  parameter Real mRod = 3.0;
  parameter Real L = 1.2;
  parameter Real mP = 0.5;
  parameter Real Ip = 0.04;
  parameter Real g = 9.81;
  parameter Real xLoc = 0.0;
  parameter Real yLoc = -0.8;
  parameter Real phi0 = 0.0;
  parameter Real w0 = 0.0;
  parameter Real phiRel0 = 0.0;
  parameter Real wRel0 = 0.0;

  inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, animateWorld = false, animateGravity = false);
  PM.Parts.Fixed support(r = {0, 0});
  PM.Joints.Revolute pivot(animate = false, phi(start = phi0, fixed = true), w(start = w0, fixed = true));
  PM.Parts.FixedTranslation toCOM(r = {0, -L/2}, animate = false);
  PM.Parts.Body rod(m = mRod, I = mRod*L^2/12, animate = false);
  PM.Parts.FixedTranslation toAttach(r = {xLoc, yLoc}, animate = false);
  PM.Joints.Revolute pin(animate = false, phi(start = phiRel0, fixed = true), w(start = wRel0, fixed = true)) if not isWeld;
  PM.Parts.FixedRotation weldRot(alpha = phiRel0, animate = false) if isWeld;
  PM.Parts.Body particle(m = mP, I = Ip, animate = false);
  Real pivotImpX(start = 0, fixed = true);
  Real pivotImpY(start = 0, fixed = true);
equation
  connect(support.frame, pivot.frame_a);
  connect(pivot.frame_b, toCOM.frame_a);
  connect(toCOM.frame_b, rod.frame_a);
  connect(pivot.frame_b, toAttach.frame_a);
  if not isWeld then
    connect(toAttach.frame_b, pin.frame_a);
    connect(pin.frame_b, particle.frame_a);
  else
    connect(toAttach.frame_b, weldRot.frame_a);
    connect(weldRot.frame_b, particle.frame_a);
  end if;
  der(pivotImpX) = pivot.frame_a.fx;
  der(pivotImpY) = pivot.frame_a.fy;
end SwingingRodPhase2;
'''
    with tempfile.TemporaryDirectory(prefix="bc_s1_") as tmp:
        td = Path(tmp)
        for is_weld in (False, True):
            lbl = "WELD" if is_weld else "PIN"
            mod_single = single_mo.replace("parameter Boolean isWeld = false", f"parameter Boolean isWeld = {'true' if is_weld else 'false'}")
            mod_p2 = phase2_mo.replace("parameter Boolean isWeld = false", f"parameter Boolean isWeld = {'true' if is_weld else 'false'}")
            exe_s = build_exe(td, mod_single, "SwingingRodSingle", f"s1_{lbl.lower()}", stop_time=1.5, intervals=750, tolerance=1e-11)
            exe_p2 = build_exe(td, mod_p2, "SwingingRodPhase2", f"s1_p2_{lbl.lower()}", stop_time=1.5, intervals=750, tolerance=1e-11)

            runs = {}
            for tau in (1e-4, 1e-5, 1e-6):
                mat, _, _ = run_exe(td, exe_s, tag=f"t{tau:.0e}", overrides={"tau": tau}, stop_time=1.5, step_size=0.002, tolerance=1e-11)
                res = OmcResult(mat)
                try:
                    t = res.trajectory("time")
                    mode = res.trajectory("lock.mode")
                    i2 = int(np.nonzero(np.abs(mode - 2.0) < 0.1)[0][0])
                    i1 = int(np.nonzero(np.abs(mode - 1.0) < 0.1)[0][0])
                    ip = max(0, i2 - 1)
                    lck = np.abs(mode - 1.0) < 0.1
                    t_cap = float(res.trajectory("lock.tCapture")[-1])
                    t_pre = float(t[ip])
                    t_ex = float(t[i1])
                    # Assert event-row timestamp alignment explicitly (Astra #3)
                    assert abs(t_pre - t_cap) < 1e-12, f"{lbl} tau={tau}: t_pre={t_pre} != tCap={t_cap}"
                    assert abs(t_ex - (t_cap + tau)) < 1e-12, f"{lbl} tau={tau}: t_exit={t_ex} != tCap+tau={t_cap+tau}"
                    runs[tau] = {
                        "tCap": t_cap,
                        "t_pre": t_pre,
                        "t_exit": t_ex,
                        "phi_pre": float(res.trajectory("pivot.phi")[ip]),
                        "w_pre": float(res.trajectory("pivot.w")[ip]),
                        "rp_pre": (float(res.trajectory("particle.r[1]")[ip]), float(res.trajectory("particle.r[2]")[ip])),
                        "vp_pre": (float(res.trajectory("particle.v[1]")[ip]), float(res.trajectory("particle.v[2]")[ip])),
                        "phip_pre": float(res.trajectory("particle.phi")[ip]),
                        "wp_pre": float(res.trajectory("particle.w")[ip]),
                        "w_post": float(res.trajectory("pivot.w")[i1]),
                        "wp_post": float(res.trajectory("particle.w")[i1]),
                        "Jpiv_win": (float(res.trajectory("pivotImpX")[i1] - res.trajectory("pivotImpX")[ip]),
                                     float(res.trajectory("pivotImpY")[i1] - res.trajectory("pivotImpY")[ip])),
                        "dK": float(res.trajectory("E_mech")[i1] - res.trajectory("E_mech")[ip]),
                        "phi_end": float(res.trajectory("pivot.phi")[-1]),
                        "w_end": float(res.trajectory("pivot.w")[-1]),
                        "dH": float(np.max(np.abs(res.trajectory("H_corr") - res.trajectory("H_corr")[0]))),
                        "dE_led": float(np.max(np.abs(res.trajectory("E_ledger") - res.trajectory("E_ledger")[0]))),
                        "track_err": float(np.max(res.trajectory("lock.trackError")[lck])),
                        "exit_v": float(res.trajectory("lock.exitVelError")[-1]),
                        "exit_w": float(res.trajectory("lock.exitAngVelError")[-1]),
                        "onset_off": float(res.trajectory("lock.onsetOffset")[-1]),
                        "fn_min": float(np.min(res.trajectory("lock.Fy")[lck])),
                        "fn_max": float(np.max(res.trajectory("lock.Fy")[lck])),
                        "nLocks": int(round(res.trajectory("lock.nLocks")[-1])),
                    }
                finally:
                    res.close()

            # Independent solver-tolerance check at tau = 1e-5 (1e-9 vs 1e-11)
            mat_t9, _, _ = run_exe(td, exe_s, tag="tol1e-9", overrides={"tau": 1e-5}, stop_time=1.5, step_size=0.002, tolerance=1e-9)
            res_t9 = OmcResult(mat_t9)
            try:
                tol_diff = abs(float(res_t9.trajectory("pivot.phi")[-1]) - runs[1e-5]["phi_end"])
            finally:
                res_t9.close()
            assert tol_diff < 2e-6, f"{lbl}: tolerance refinement diff too large ({tol_diff})"

            # Independent mech_sb exact instantaneous impulse solve
            d = runs[1e-6]
            mRod, L, mP, Ip = 3.0, 1.2, 0.5, 0.04
            Irod = mRod * L**2 / 12.0
            phi, w_r = d["phi_pre"], d["w_pre"]
            rx_p, ry_p = d["rp_pre"]
            vx_p, vy_p = d["vp_pre"]
            wp_0 = d["wp_pre"]
            s_p, c_p = math.sin(phi), math.cos(phi)
            vx_r, vy_r = (L / 2) * c_p * w_r, (L / 2) * s_p * w_r
            dx_a, dy_a = rx_p - (L / 2) * s_p, ry_p + (L / 2) * c_p
            M6 = np.diag([mRod, mRod, Irod, mP, mP, Ip])
            rows = [
                [1.0, 0.0, -(L / 2) * c_p, 0.0, 0.0, 0.0],
                [0.0, 1.0, -(L / 2) * s_p, 0.0, 0.0, 0.0],
                [-1.0, 0.0, dy_a, 1.0, 0.0, 0.0],
                [0.0, -1.0, -dx_a, 0.0, 1.0, 0.0],
            ]
            if is_weld:
                rows.append([0.0, 0.0, -1.0, 0.0, 0.0, 1.0])
            sb = solve_constraint_activation_impulse(M6.tolist(), rows, [vx_r, vy_r, w_r, vx_p, vy_p, wp_0], restitution=0.0)
            v_after = np.array(sb.post_velocity)
            w_ex, wp_ex = float(v_after[2]), float(v_after[5])
            # mech_sb row 0,1 multiplier = impulse on rod at pivot; pivot.frame_a.fx in PlanarMechanics = force on rod
            Jpiv_ex = (float(sb.multipliers[0]), float(sb.multipliers[1]))
            K_pre = 0.5 * float(np.array([vx_r, vy_r, w_r, vx_p, vy_p, wp_0]) @ M6 @ np.array([vx_r, vy_r, w_r, vx_p, vy_p, wp_0]))
            dK_ex = 0.5 * float(v_after @ M6 @ v_after) - K_pre

            # Exact Phase-2 native propagation to (a) t = 1.5 s and (b) matched impulse window [tCap, t_exit]!
            x_loc = c_p * rx_p + s_p * ry_p
            y_loc = -s_p * rx_p + c_p * ry_p
            p2_ov = {
                "xLoc": x_loc, "yLoc": y_loc,
                "phi0": phi, "w0": w_ex,
                "phiRel0": d["phip_pre"] - phi, "wRel0": wp_ex - w_ex,
            }
            mat2, _, _ = run_exe(td, exe_p2, tag="full", overrides=p2_ov, stop_time=1.5 - d["tCap"], step_size=0.002, tolerance=1e-11)
            res2 = OmcResult(mat2)
            try:
                phi_end_ex = float(res2.trajectory("pivot.phi")[-1])
                w_end_ex = float(res2.trajectory("pivot.w")[-1])
            finally:
                res2.close()

            # Reconcile BOTH pivot impulse components at ALL THREE pulse widths (1e-4, 1e-5, 1e-6) (Astra #3)
            j_errs = {}
            for tau in (1e-4, 1e-5, 1e-6):
                rt = runs[tau]
                dt_w = rt["t_exit"] - rt["tCap"]
                mat_win, _, _ = run_exe(td, exe_p2, tag=f"win_{tau:.0e}", overrides=p2_ov,
                                        stop_time=max(dt_w, 1e-7), step_size=max(dt_w / 4.0, 2.5e-8), tolerance=1e-11)
                res_win = OmcResult(mat_win)
                try:
                    Jpiv_smooth = (float(res_win.trajectory("pivotImpX")[-1]), float(res_win.trajectory("pivotImpY")[-1]))
                finally:
                    res_win.close()
                Jpiv_matched = (Jpiv_ex[0] + Jpiv_smooth[0], Jpiv_ex[1] + Jpiv_smooth[1])
                j_errs[tau] = (abs(rt["Jpiv_win"][0] - Jpiv_matched[0]), abs(rt["Jpiv_win"][1] - Jpiv_matched[1]))

            err_jx, err_jy = j_errs[1e-6]
            # Check strict O(tau) convergence (ratio ~10x per decade) across w_post AND matched pivot impulse scaling!
            e4 = abs(runs[1e-4]["w_post"] - w_ex)
            e5 = abs(runs[1e-5]["w_post"] - w_ex)
            e6 = abs(runs[1e-6]["w_post"] - w_ex)
            assert 8.0 < e4 / e5 < 12.0 and 8.0 < e5 / e6 < 12.0, f"{lbl}: non-O(tau) w_post scaling: {e4}, {e5}, {e6}"
            assert e6 < 5e-6 and abs(d["phi_end"] - phi_end_ex) < 1e-6, (
                f"{lbl}: e4={e4:.3e}, e5={e5:.3e}, e6={e6:.3e}, dphi={d['phi_end']-phi_end_ex:.3e}, "
                f"tCap={d['tCap']:.8f}, t_exit={d['t_exit']:.8f}, err_j=({err_jx:.3e},{err_jy:.3e})"
            )
            assert j_errs[1e-4][0] < 5e-4 and j_errs[1e-4][1] < 5e-4, f"{lbl} tau=1e-4 Jpiv err={j_errs[1e-4]}"
            assert j_errs[1e-5][0] < 5e-5 and j_errs[1e-5][1] < 5e-5, f"{lbl} tau=1e-5 Jpiv err={j_errs[1e-5]}"
            assert err_jx < 5e-6 and err_jy < 5e-6, (
                f"{lbl}: matched-window pivot impulse mismatch at tau=1e-6: err=({err_jx},{err_jy})"
            )
            assert d["dH"] < 1e-7 and d["dE_led"] < 5e-7 and d["track_err"] < 1e-8 and d["exit_v"] < 1e-7, (
                f"{lbl}: dH={d['dH']:.2e}, dE_led={d['dE_led']:.2e}, track={d['track_err']:.2e}, exit_v={d['exit_v']:.2e}, exit_w={d['exit_w']:.2e}"
            )
            assert d["nLocks"] == 1 and d["fn_min"] < -0.1 and d["fn_max"] > 0.1  # bilateral tension + compression!
            if is_weld:
                assert abs(d["wp_post"] - d["w_post"]) < 1e-8 and d["exit_w"] < 1e-9
            else:
                assert abs(d["wp_post"] - 8.0) < 1e-9

            print(
                f"  [PASS] {lbl}: O(tau) w_err={e4:.2e}->{e5:.2e}->{e6:.2e}, t=1.5s dphi={abs(d['phi_end']-phi_end_ex):.2e}, "
                f"matched-window Jpiv err=({err_jx:.2e},{err_jy:.2e}) N.s, tol_diff={tol_diff:.2e}, "
                f"bilateral Fy=[{d['fn_min']:.2f},{d['fn_max']:.2f}] N"
            )


# =============================================================================
# SUITE 2: Simultaneous Multi-Body Captures & Broader Constraint Activation
# =============================================================================
def suite_2_simultaneous_and_broad_activation() -> None:
    print("\n2. Simultaneous Multi-Body Captures & Broader Constraint Activation")
    with tempfile.TemporaryDirectory(prefix="bc_s2_") as tmp:
        td = Path(tmp)

        # 2a. SardanaII462Q51 (free rod, 2 simultaneous particles, zero duplicate bodies, Pin & Weld)
        sardana_mo = r'''
model SardanaSimultaneous
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;
  parameter Boolean isWeld = false annotation(Evaluate = true);
  parameter SI.Time tau = 1e-5;
  parameter Real m = 0.5;
  parameter Real L = 1.5;
  parameter Real v = 2.0;
  parameter Real flightTime = 0.25;
  parameter Real rodVx0 = 0.0;
  parameter Real rodVy0 = 0.0;
  parameter Real rodW0 = 0.0;
  parameter Real g = 0.0;
  parameter Real Ip = 1e-6;

  inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, animateWorld = false, animateGravity = false);
  PM.Parts.Body rod(m = 8*m, I = 8*m*L^2/12, animate = false,
    r(start = {0, 0}, each fixed = true), v(start = {rodVx0, rodVy0}, each fixed = true),
    phi(start = 0, fixed = true), w(start = rodW0, fixed = true));
  PM.Parts.Body rightP(m = m, I = Ip, animate = false,
    r(start = {L/3, 2*v*flightTime}, each fixed = true), v(start = {0, -2*v}, each fixed = true),
    phi(start = 0, fixed = true), w(start = 0, fixed = true));
  PM.Parts.Body leftP(m = 2*m, I = Ip, animate = false,
    r(start = {-L/6, -v*flightTime}, each fixed = true), v(start = {0, v}, each fixed = true),
    phi(start = 0, fixed = true), w(start = 0, fixed = true));
  PM.Parts.FixedRotation reverseFace(alpha = Modelica.Constants.pi, animate = false);
  SM.PointLinePort upper(sMin = -L/2, sMax = L/2, animate = false);
  SM.PointLinePort lower(sMin = -L/2, sMax = L/2, animate = false);
  SM.FrameLock2D lockR(weld = isWeld, tau = tau, useEngage = true, useRelease = false);
  SM.FrameLock2D lockL(weld = isWeld, tau = tau, useEngage = true, useRelease = false);

  Real Px = 8*m*rod.v[1] + m*rightP.v[1] + 2*m*leftP.v[1];
  Real Py = 8*m*rod.v[2] + m*rightP.v[2] + 2*m*leftP.v[2];
  Real Lz = (8*m*L^2/12)*rod.w + 8*m*(rod.r[1]*rod.v[2] - rod.r[2]*rod.v[1])
          + Ip*rightP.w + m*(rightP.r[1]*rightP.v[2] - rightP.r[2]*rightP.v[1])
          + Ip*leftP.w + 2*m*(leftP.r[1]*leftP.v[2] - leftP.r[2]*leftP.v[1]);
  Real E_ledger = 0.5*(8*m*(rod.v*rod.v) + (8*m*L^2/12)*rod.w^2
                     + m*(rightP.v*rightP.v) + Ip*rightP.w^2
                     + 2*m*(leftP.v*leftP.v) + Ip*leftP.w^2)
                + g*(8*m*rod.r[2] + m*rightP.r[2] + 2*m*leftP.r[2]) - lockR.work - lockL.work;
equation
  connect(rod.frame_a, upper.line);
  connect(rod.frame_a, reverseFace.frame_a); connect(reverseFace.frame_b, lower.line);
  connect(rightP.frame_a, upper.point); connect(leftP.frame_a, lower.point);
  connect(rod.frame_a, lockR.frame_a); connect(rightP.frame_a, lockR.frame_b);
  connect(rod.frame_a, lockL.frame_a); connect(leftP.frame_a, lockL.frame_b);
  lockR.engage = upper.onSurface and upper.gap <= 0.0 and upper.normalSpeed < 0.0;
  lockL.engage = lower.onSurface and lower.gap <= 0.0 and lower.normalSpeed < 0.0;
end SardanaSimultaneous;
'''
        # Offline exact verification via BOTH OMC symbolic linearization (operating_point -> mobility -> bilateral_activation)
        # AND independently assembled mech_sb (with permuted row order!)
        probe_mo = td / "SardanaProbe.mo"
        probe_mo.write_text(r'''
model SardanaProbe
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;
  import T = Modelica.Mechanics.Translational.Sources;
  parameter Real m = 0.5;
  parameter Real L = 1.5;
  parameter Real v = 2.0;
  parameter Real Ip = 1e-6;
  input Real fRx;
  input Real fRy;
  input Real fLx;
  input Real fLy;
  output Real uRx;
  output Real uRy;
  output Real uLx;
  output Real uLy;
  inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
  PM.Parts.Body rod(m = 8*m, I = 8*m*L^2/12, animate = false,
    r(start = {0, 0}, each fixed = true), v(start = {0, 0}, each fixed = true),
    phi(start = 0, fixed = true), w(start = 0, fixed = true));
  PM.Parts.Body rightP(m = m, I = Ip, animate = false,
    r(start = {L/3, 0}, each fixed = true), v(start = {0, -2*v}, each fixed = true),
    phi(start = 0, fixed = true), w(start = 0, fixed = true));
  PM.Parts.Body leftP(m = 2*m, I = Ip, animate = false,
    r(start = {-L/6, 0}, each fixed = true), v(start = {0, v}, each fixed = true),
    phi(start = 0, fixed = true), w(start = 0, fixed = true));
  PM.Parts.FixedRotation reverseFace(alpha = Modelica.Constants.pi, animate = false);
  SM.PointLinePort upper(sMin = -L/2, sMax = L/2, animate = false);
  SM.PointLinePort lower(sMin = -L/2, sMax = L/2, animate = false);
  T.Force actRx, actRy, actLx, actLy;
equation
  connect(rod.frame_a, upper.line);
  connect(rod.frame_a, reverseFace.frame_a); connect(reverseFace.frame_b, lower.line);
  connect(rightP.frame_a, upper.point); connect(leftP.frame_a, lower.point);
  connect(actRx.flange, upper.tangent); connect(actRy.flange, upper.normal);
  connect(actLx.flange, lower.tangent); connect(actLy.flange, lower.normal);
  actRx.f = fRx; actRy.f = fRy; actLx.f = fLx; actLy.f = fLy;
  uRx = der(upper.tangent.s); uRy = der(upper.normal.s);
  uLx = der(lower.tangent.s); uLy = der(lower.normal.s);
end SardanaProbe;
''', encoding="utf-8")
        efforts = ["fRx", "fRy", "fLx", "fLy"]
        rates = ["uRx", "uRy", "uLx", "uLy"]
        with sa.open_model("SardanaProbe", [probe_mo], td / "op_sard") as om:
            op = sa.operating_point(om, {}, rates)
        W_omc, u_omc = ui.mobility(op, efforts, rates, feedthrough_tol=1e-12)
        ei = [op.inputs.index(e) for e in efforts]
        ba_omc = ui.bilateral_activation(W_omc, u_omc, labels=rates, B=op.B[:, ei])
        w_omc_jump = float((op.x0 + ba_omc.state_jump)[op.states.index("rod.w")])

        m, L, v, Ip = 0.5, 1.5, 2.0, 1e-6
        M9 = np.diag([8 * m, 8 * m, 8 * m * L**2 / 12, m, m, Ip, 2 * m, 2 * m, Ip])
        J4 = np.array([
            [-1, 0, 0, 1, 0, 0, 0, 0, 0],
            [0, -1, -L / 3, 0, 1, 0, 0, 0, 0],
            [-1, 0, 0, 0, 0, 0, 1, 0, 0],
            [0, -1, +L / 6, 0, 0, 0, 0, 1, 0],
        ], dtype=float)
        v0 = np.array([0, 0, 0, 0, -2 * v, 0, 0, v, 0], dtype=float)
        sb4_a = solve_constraint_activation_impulse(M9.tolist(), J4.tolist(), v0.tolist(), restitution=0.0)
        sb4_b = solve_constraint_activation_impulse(M9.tolist(), list(reversed(J4.tolist())), v0.tolist(), restitution=0.0)
        assert ba_omc.identifiable and ba_omc.rank_audit.full_rank
        assert abs(w_omc_jump - sb4_a.post_velocity[2]) < 1e-12
        assert abs(sb4_a.post_velocity[2] - sb4_b.post_velocity[2]) < 1e-14

        for is_weld in (False, True):
            lbl = "WELD" if is_weld else "PIN"
            exe = build_exe(td, sardana_mo.replace("parameter Boolean isWeld = false", f"parameter Boolean isWeld = {'true' if is_weld else 'false'}"),
                            "SardanaSimultaneous", f"s2_sard_{lbl.lower()}", stop_time=0.8, intervals=400, tolerance=1e-10)
            mat, _, _ = run_exe(td, exe, tag="stat", overrides={"tau": 1e-6})
            res = OmcResult(mat)
            try:
                both = (np.abs(res.trajectory("lockR.mode") - 1.0) < 0.1) & (np.abs(res.trajectory("lockL.mode") - 1.0) < 0.1)
                ib = int(np.nonzero(both)[0][0])
                w_ex = -1.5 / (0.9375 + (2 * Ip if is_weld else 0.0))
                assert abs(res.trajectory("rod.w")[ib] - w_ex) < 1e-6
                assert np.max(np.abs(res.trajectory("Px") - res.trajectory("Px")[0])) < 1e-13
                assert np.max(np.abs(res.trajectory("Py") - res.trajectory("Py")[0])) < 1e-13
                assert np.max(np.abs(res.trajectory("Lz") - res.trajectory("Lz")[0])) < 1e-7
                assert np.max(np.abs(res.trajectory("E_ledger") - res.trajectory("E_ledger")[0])) < 1e-7
            finally:
                res.close()
            # Moving + spinning + gravity variant (explicitly verify BOTH locks engaged & held, Astra #3!)
            mat_m, _, _ = run_exe(td, exe, tag="mov", overrides={"tau": 1e-5, "rodVx0": 1.2, "rodVy0": -0.5, "rodW0": 0.8, "g": 9.81})
            res_m = OmcResult(mat_m)
            try:
                assert int(round(res_m.trajectory("lockR.nLocks")[-1])) == 1
                assert int(round(res_m.trajectory("lockL.nLocks")[-1])) == 1
                assert float(res_m.trajectory("lockR.tCapture")[-1]) > 0.05
                assert float(res_m.trajectory("lockL.tCapture")[-1]) > 0.05
                both_m = (np.abs(res_m.trajectory("lockR.mode") - 1.0) < 0.1) & (np.abs(res_m.trajectory("lockL.mode") - 1.0) < 0.1)
                assert int(np.sum(both_m)) > 50, f"Sardana moving {lbl}: expected both locks in Hold"
                assert np.max(np.hypot(res_m.trajectory("lockR.vxLoc")[both_m], res_m.trajectory("lockR.vyLoc")[both_m])) < 1e-7
                assert np.max(np.hypot(res_m.trajectory("lockL.vxLoc")[both_m], res_m.trajectory("lockL.vyLoc")[both_m])) < 1e-7
                assert np.max(np.abs(res_m.trajectory("Px") - res_m.trajectory("Px")[0])) < 1e-13
                dEm = float(np.max(np.abs(res_m.trajectory("E_ledger") - res_m.trajectory("E_ledger")[0])))
                assert dEm < 5e-7, f"Sardana moving {lbl} dE_ledger={dEm:.3e}"
            finally:
                res_m.close()
        print("  [PASS] 2a SardanaII462Q51 simultaneous Pin & Weld (stationary + moving/spinning/gravity) vs bilateral_activation + mech_sb")

        # 2b. 2 simultaneous welds on a HINGED rod under gravity (8 coupled constraints, matched-window impulse)
        hinged2_mo = r'''
model HingedSimultaneous2
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;
  parameter SI.Time tau = 1e-5;
  parameter Real mRod = 3.0; parameter Real L = 1.2;
  parameter Real m1 = 0.4; parameter Real m2 = 0.6;
  parameter Real r1 = 0.45; parameter Real r2 = 1.05;
  parameter Real v1 = 3.0; parameter Real v2 = -2.5;
  parameter Real tHit = 0.1; parameter Real g = 9.81;

  inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, animateWorld = false, animateGravity = false);
  PM.Parts.Fixed support(r = {0, 0});
  PM.Joints.Revolute pivot(animate = false, phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
  PM.Parts.FixedTranslation toCOM(r = {0, -L/2}, animate = false);
  PM.Parts.FixedRotation leftFace(alpha = Modelica.Constants.pi/2, animate = false);
  PM.Parts.FixedRotation rightFace(alpha = -Modelica.Constants.pi/2, animate = false);
  PM.Parts.Body rod(m = mRod, I = mRod*L^2/12, animate = false);
  PM.Parts.Body p1(m = m1, I = 0.02, animate = false,
    r(start = {-v1*tHit, -r1 - 0.5*g*tHit^2}, each fixed = true),
    v(start = {v1, g*tHit}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true));
  PM.Parts.Body p2(m = m2, I = 0.03, animate = false,
    r(start = {-v2*tHit, -r2 - 0.5*g*tHit^2}, each fixed = true),
    v(start = {v2, g*tHit}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true));
  SM.PointLinePort f1(sMin = -L, sMax = 0, animate = false);
  SM.PointLinePort f2(sMin = 0, sMax = L, animate = false);
  SM.FrameLock2D lock1(weld = true, tau = tau, useEngage = true, useRelease = false);
  SM.FrameLock2D lock2(weld = true, tau = tau, useEngage = true, useRelease = false);
  Real pivotImpX(start = 0, fixed = true);
  Real pivotImpY(start = 0, fixed = true);
equation
  connect(support.frame, pivot.frame_a);
  connect(pivot.frame_b, toCOM.frame_a); connect(toCOM.frame_b, rod.frame_a);
  connect(pivot.frame_b, leftFace.frame_a); connect(leftFace.frame_b, f1.line);
  connect(pivot.frame_b, rightFace.frame_a); connect(rightFace.frame_b, f2.line);
  connect(p1.frame_a, f1.point); connect(p2.frame_a, f2.point);
  connect(pivot.frame_b, lock1.frame_a); connect(p1.frame_a, lock1.frame_b);
  connect(pivot.frame_b, lock2.frame_a); connect(p2.frame_a, lock2.frame_b);
  lock1.engage = f1.onSurface and f1.gap <= 0.0 and f1.normalSpeed < 0.0;
  lock2.engage = f2.onSurface and f2.gap <= 0.0 and f2.normalSpeed < 0.0;
  der(pivotImpX) = pivot.frame_a.fx;
  der(pivotImpY) = pivot.frame_a.fy;
end HingedSimultaneous2;
'''
        exe_h2 = build_exe(td, hinged2_mo, "HingedSimultaneous2", "s2_h2", stop_time=0.4, intervals=200, tolerance=1e-11)
        mat_h2, _, _ = run_exe(td, exe_h2, tag="t1e-6", overrides={"tau": 1e-6}, tolerance=1e-11)
        M9h = np.diag([3.0, 3.0, 3.0 * 1.2**2 / 12, 0.4, 0.4, 0.02, 0.6, 0.6, 0.03])
        J8 = [
            [1, 0, -0.6, 0, 0, 0, 0, 0, 0],
            [0, 1, 0, 0, 0, 0, 0, 0, 0],
            [-1, 0, 0.15, 1, 0, 0, 0, 0, 0],
            [0, -1, 0, 0, 1, 0, 0, 0, 0],
            [0, 0, -1, 0, 0, 1, 0, 0, 0],
            [-1, 0, -0.45, 0, 0, 0, 1, 0, 0],
            [0, -1, 0, 0, 0, 0, 0, 1, 0],
            [0, 0, -1, 0, 0, 0, 0, 0, 1],
        ]
        sb_h2 = solve_constraint_activation_impulse(M9h.tolist(), J8, [0, 0, 0, 3.0, 0, 0, -2.5, 0, 0], restitution=0.0)
        res = OmcResult(mat_h2)
        try:
            both = (np.abs(res.trajectory("lock1.mode") - 1.0) < 0.1) & (np.abs(res.trajectory("lock2.mode") - 1.0) < 0.1)
            ib = int(np.nonzero(both)[0][0])
            ip = max(0, int(np.nonzero(res.trajectory("lock1.mode") > 0.5)[0][0]) - 1)
            dt_w = float(res.trajectory("time")[ib] - res.trajectory("time")[ip])
            w_err = abs(float(res.trajectory("pivot.w")[ib]) - sb_h2.post_velocity[2])
            jx_err = abs((res.trajectory("pivotImpX")[ib] - res.trajectory("pivotImpX")[ip]) - sb_h2.multipliers[0])
            # Smooth vertical weight + centrifugal term at phi=0: (mRod+m1+m2)*g*dt_w + (mRod*0.6+m1*0.45+m2*1.05)*w^2*dt_w
            jy_smooth = (4.0 * 9.81 + (3.0 * 0.6 + 0.4 * 0.45 + 0.6 * 1.05) * sb_h2.post_velocity[2]**2) * dt_w
            jy_meas = float(res.trajectory("pivotImpY")[ib] - res.trajectory("pivotImpY")[ip])
            assert w_err < 1e-8 and jx_err < 1e-8 and abs(jy_meas - jy_smooth) < 2e-6
        finally:
            res.close()
        print(f"  [PASS] 2b 2 simultaneous welds on hinged rod (8 constraints): w_err={w_err:.2e}, Jx_err={jx_err:.2e}, Jy_win_err={abs(jy_meas-jy_smooth):.2e}")

        # 2c. Colliding spinning disks (CircleCirclePort + FrameLock2D) + Eccentric 2-bar weld + Start-locked release + 1-D locks
        broad_mo = r'''
package BroadActivation
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;

  model TwoDisksWeld
    parameter Real R1 = 0.12; parameter Real R2 = 0.08;
    parameter Real m1 = 1.5; parameter Real m2 = 0.8;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
    PM.Parts.Body d1(m = m1, I = 0.5*m1*R1^2, animate = false,
      r(start = {0, 0}, each fixed = true), v(start = {1.0, 0.2}, each fixed = true), phi(start = 0, fixed = true), w(start = 5.0, fixed = true));
    PM.Parts.Body d2(m = m2, I = 0.5*m2*R2^2, animate = false,
      r(start = {0.5, 0.06}, each fixed = true), v(start = {-2.0, -0.3}, each fixed = true), phi(start = 0, fixed = true), w(start = -8.0, fixed = true));
    SM.CircleCirclePort pair(Ra = R1, Rb = R2, animate = false);
    SM.FrameLock2D lock(weld = true, tau = 1e-5, useEngage = true, useRelease = false);
    Real Px = m1*d1.v[1] + m2*d2.v[1]; Real Py = m1*d1.v[2] + m2*d2.v[2];
    Real Lz = d1.I*d1.w + m1*(d1.r[1]*d1.v[2]-d1.r[2]*d1.v[1]) + d2.I*d2.w + m2*(d2.r[1]*d2.v[2]-d2.r[2]*d2.v[1]);
  equation
    connect(d1.frame_a, pair.circle); connect(d2.frame_a, pair.disk);
    connect(d1.frame_a, lock.frame_a); connect(d2.frame_a, lock.frame_b);
    lock.engage = pair.gap <= 0.0 and pair.normalSpeed < 0.0;
  end TwoDisksWeld;

  model EccentricTwoBarWeld
    // Two free moving/spinning rigid bars welding eccentrically (FixedTranslation on frame_b, rotated carrier)
    parameter Real mA = 2.5; parameter Real LA = 1.4;
    parameter Real mB = 1.2; parameter Real LB = 0.9;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
    PM.Parts.Body barA(m = mA, I = mA*LA^2/12, animate = false,
      r(start = {0.0, 0.0}, each fixed = true), v(start = {0.4, -0.2}, each fixed = true),
      phi(start = 0.25, fixed = true), w(start = -0.7, fixed = true));
    PM.Parts.Body barB(m = mB, I = mB*LB^2/12, animate = false,
      r(start = {0.1, 0.75}, each fixed = true), v(start = {-0.3, -2.5}, each fixed = true),
      phi(start = -0.4, fixed = true), w(start = 2.2, fixed = true));
    PM.Parts.FixedTranslation tipB(r = {0.0, -LB/2}, animate = false);
    SM.PointLinePort faceA(sMin = -LA/2, sMax = LA/2, animate = false);
    SM.FrameLock2D lock(weld = true, tau = 1e-6, useEngage = true, useRelease = false);
    Real Px = mA*barA.v[1] + mB*barB.v[1]; Real Py = mA*barA.v[2] + mB*barB.v[2];
    Real Lz = barA.I*barA.w + mA*(barA.r[1]*barA.v[2] - barA.r[2]*barA.v[1])
            + barB.I*barB.w + mB*(barB.r[1]*barB.v[2] - barB.r[2]*barB.v[1]);
    Real E_ledger = 0.5*(mA*(barA.v*barA.v) + barA.I*barA.w^2 + mB*(barB.v*barB.v) + barB.I*barB.w^2) - lock.work;
  equation
    connect(barA.frame_a, faceA.line);
    connect(barB.frame_a, tipB.frame_a); connect(tipB.frame_b, faceA.point);
    connect(barA.frame_a, lock.frame_a); connect(tipB.frame_b, lock.frame_b);
    lock.engage = faceA.onSurface and faceA.gap <= 0.0 and faceA.normalSpeed < 0.0;
  end EccentricTwoBarWeld;

  model RotationalLockBreakawayAndSign
    // Verifies RotationalLock1D negative-velocity work/angularImpulse closure + lockStart/maxTorque breakaway!
    import R = Modelica.Mechanics.Rotational.Components;
    import RS = Modelica.Mechanics.Rotational.Sources;
    R.Inertia j1(J = 0.5, phi(start = 0, fixed = true), w(start = -4.0, fixed = true));
    SM.RotationalLock1D lk1(tau = 1e-5, useEngage = true, useRelease = false);
    R.Inertia j2(J = 0.2, phi(start = 0, fixed = true), w(start = 0.0, fixed = true));
    RS.Torque drv;
    SM.RotationalLock1D lk2(lockStart = true, maxTorque = 4.0);
  equation
    connect(j1.flange_b, lk1.flange);
    lk1.engage = time >= 0.05;
    connect(j2.flange_a, lk2.flange);
    connect(j2.flange_b, drv.flange);
    drv.tau = 10.0 * time; // crosses maxTorque = 4.0 N.m at t = 0.40 s!
  end RotationalLockBreakawayAndSign;

  model StartLockedDetachment
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed support;
    PM.Joints.Revolute pivot(animate = false, phi(start = -0.6, fixed = true), w(start = 0.0, fixed = true));
    PM.Parts.FixedTranslation toCOM(r = {0, -0.5}, animate = false);
    PM.Parts.Body arm(m = 2.0, I = 2.0/12.0, animate = false);
    PM.Parts.Body payload(m = 0.5, I = 0.01, animate = false,
      r(start = {sin(-0.6), -cos(-0.6)}, each fixed = true), v(start = {0, 0}, each fixed = true),
      phi(start = -0.6, fixed = true), w(start = 0, fixed = true));
    SM.FrameLock2D latch(weld = true, lockStart = true, useEngage = false, useRelease = true);
    Real E_arm = 0.5*(2.0/3.0)*pivot.w^2 + 2.0*9.81*arm.r[2];
    Real E_pay = 0.5*0.5*(payload.v*payload.v) + 0.5*0.01*payload.w^2 + 0.5*9.81*payload.r[2];
  equation
    connect(support.frame, pivot.frame_a);
    connect(pivot.frame_b, toCOM.frame_a); connect(toCOM.frame_b, arm.frame_a);
    connect(pivot.frame_b, latch.frame_a); connect(payload.frame_a, latch.frame_b);
    latch.release = pivot.phi >= 0.0;
  end StartLockedDetachment;

  model DoublePendulumKneeLock
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed support;
    PM.Joints.Revolute j1(animate = false, phi(start = 0.6, fixed = true), w(start = 0, fixed = true));
    PM.Parts.FixedTranslation l1a(r = {0, -0.5}, animate = false), l1b(r = {0, -0.5}, animate = false);
    PM.Parts.Body b1(m = 1.0, I = 1.0/12.0, animate = false);
    PM.Joints.Revolute j2(animate = false, useFlange = true, phi(start = -0.8, fixed = true), w(start = 0, fixed = true));
    PM.Parts.FixedTranslation l2(r = {0, -0.5}, animate = false);
    PM.Parts.Body b2(m = 1.0, I = 1.0/12.0, animate = false);
    SM.RotationalLock1D knee(tau = 1e-5, useEngage = true, useRelease = true);
  equation
    connect(support.frame, j1.frame_a);
    connect(j1.frame_b, l1a.frame_a); connect(l1a.frame_b, b1.frame_a);
    connect(l1a.frame_b, l1b.frame_a); connect(l1b.frame_b, j2.frame_a);
    connect(j2.frame_b, l2.frame_a); connect(l2.frame_b, b2.frame_a);
    connect(j2.flange_a, knee.flange);
    knee.engage = time >= 0.35;
    knee.release = time >= 0.85;
  end DoublePendulumKneeLock;

  model LineSlideAndPrismaticLock
    // Point captures onto horizontal line (normal locked via BilateralLock1D, tangent free to slide!)
    // AND a separate Prismatic(useFlange=true) slider locks and unlocks dynamically!
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed ground(r = {0, 0});
    PM.Parts.Body bead(m = 1.0, I = 0.01, animate = false,
      r(start = {0.0, 0.25}, each fixed = true), v(start = {2.0, -1.0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true));
    SM.PointLinePort track(animate = false);
    SM.BilateralLock1D normalLock(tau = 1e-5, useEngage = true, useRelease = false);
    PM.Joints.Prismatic rail(r = {1, 0}, useFlange = true, animate = false, s(start = 0, fixed = true), v(start = 3.0, fixed = true));
    PM.Parts.Body cart(m = 2.0, I = 0.1, animate = false);
    SM.BilateralLock1D railLock(tau = 1e-5, useEngage = true, useRelease = true);
  equation
    connect(ground.frame, track.line);
    connect(bead.frame_a, track.point);
    connect(track.normal, normalLock.flange);
    normalLock.engage = track.gap <= 0.0 and track.normalSpeed < 0.0;
    connect(ground.frame, rail.frame_a);
    connect(rail.frame_b, cart.frame_a);
    connect(rail.flange_a, railLock.flange);
    railLock.engage = time >= 0.15;
    railLock.release = time >= 0.40;
  end LineSlideAndPrismaticLock;

  model RopeLengthClamp
    // Dynamic clamp & release on PlanarRope(useLengthPort = true) via BilateralLock1D!
    import R = Sollab.Ropes;
    import T = Modelica.Mechanics.Translational.Components;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed anchor(r = {0, 0});
    PM.Joints.Prismatic drop(r = {0, -1}, animate = false, s(start = 0.5, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body bob(m = 1.0, I = 0.01, animate = false);
    R.PlanarRope rope(nPulleys = 0, useLengthPort = true, useInitialLength = false, L_fixed = 1.0,
      animate = false);
    T.Fixed datumGround;
    SM.BilateralLock1D clamp(tau = 1e-5, useEngage = true, useRelease = true);
  equation
    connect(anchor.frame, drop.frame_a); connect(drop.frame_b, bob.frame_a);
    connect(anchor.frame, rope.frame_start); connect(bob.frame_a, rope.frame_end);
    connect(datumGround.flange, rope.datum);
    connect(rope.slackPort, clamp.flange);
    clamp.engage = time >= 0.15;
    clamp.release = time >= 0.45;
  end RopeLengthClamp;

  model CaptureLiftsFloorBlock
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed floorFrame(r = {0, 0});
    PM.Parts.Body blk(m = 2.0, I = 0.2, animate = false,
      r(start = {0, 0}, each fixed = true), v(start = {0, 0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true));
    PM.Parts.FixedRotation sideFace(alpha = Modelica.Constants.pi/2, animate = false);
    SM.PointLinePort floorPort(animate = false);
    SM.UnilateralStop1D floorStop(contactStart = true, e = 0.0, tau = 1e-6);
    SM.PointLinePort hitFace(sMin = -0.5, sMax = 0.5, animate = false);
    PM.Parts.Body particle(m = 1.0, I = 0.05, animate = false,
      r(start = {-0.2, -0.5 + 0.5*9.81*0.01}, each fixed = true), v(start = {2.0, 5.0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true));
    SM.FrameLock2D lock(weld = true, tau = 1e-6, useEngage = true, useRelease = false);
  equation
    connect(floorFrame.frame, floorPort.line); connect(blk.frame_a, floorPort.point); connect(floorPort.normal, floorStop.flange);
    connect(blk.frame_a, sideFace.frame_a); connect(sideFace.frame_b, hitFace.line); connect(particle.frame_a, hitFace.point);
    connect(blk.frame_a, lock.frame_a); connect(particle.frame_a, lock.frame_b);
    lock.engage = hitFace.onSurface and hitFace.gap <= 0.0 and hitFace.normalSpeed < 0.0;
  end CaptureLiftsFloorBlock;
end BroadActivation;
'''
        # 2c-i: TwoDisksWeld
        e_d = build_exe(td, broad_mo, "BroadActivation.TwoDisksWeld", "s2_disks", stop_time=0.5, intervals=250)
        m_d, _, _ = run_exe(td, e_d)
        r_d = OmcResult(m_d)
        try:
            i2 = int(np.nonzero(np.abs(r_d.trajectory("lock.mode") - 2.0) < 0.1)[0][0])
            i1 = int(np.nonzero(np.abs(r_d.trajectory("lock.mode") - 1.0) < 0.1)[0][0])
            ip = max(0, i2 - 1)
            dx = float(r_d.trajectory("d2.r[1]")[ip] - r_d.trajectory("d1.r[1]")[ip])
            dy = float(r_d.trajectory("d2.r[2]")[ip] - r_d.trajectory("d1.r[2]")[ip])
            M6 = np.diag([1.5, 1.5, 0.5 * 1.5 * 0.12**2, 0.8, 0.8, 0.5 * 0.8 * 0.08**2])
            J3 = [[-1, 0, dy, 1, 0, 0], [0, -1, -dx, 0, 1, 0], [0, 0, -1, 0, 0, 1]]
            sb_d = solve_constraint_activation_impulse(M6.tolist(), J3, [1.0, 0.2, 5.0, -2.0, -0.3, -8.0], restitution=0.0)
            assert abs(float(r_d.trajectory("d1.w")[i1]) - sb_d.post_velocity[2]) < 2e-5
            assert np.max(np.abs(r_d.trajectory("Lz") - r_d.trajectory("Lz")[0])) < 1e-8
        finally:
            r_d.close()

        # 2c-i(b): EccentricTwoBarWeld (FixedTranslation on frame_b, rotated carrier) vs mech_sb
        e_eb = build_exe(td, broad_mo, "BroadActivation.EccentricTwoBarWeld", "s2_bars", stop_time=0.6, intervals=300, tolerance=1e-10)
        m_eb, _, _ = run_exe(td, e_eb)
        r_eb = OmcResult(m_eb)
        try:
            i2 = int(np.nonzero(np.abs(r_eb.trajectory("lock.mode") - 2.0) < 0.1)[0][0])
            i1 = int(np.nonzero(np.abs(r_eb.trajectory("lock.mode") - 1.0) < 0.1)[0][0])
            ip = max(0, i2 - 1)
            rA = (float(r_eb.trajectory("barA.r[1]")[ip]), float(r_eb.trajectory("barA.r[2]")[ip]))
            vA = (float(r_eb.trajectory("barA.v[1]")[ip]), float(r_eb.trajectory("barA.v[2]")[ip]))
            phiA, wA = float(r_eb.trajectory("barA.phi")[ip]), float(r_eb.trajectory("barA.w")[ip])
            rB = (float(r_eb.trajectory("barB.r[1]")[ip]), float(r_eb.trajectory("barB.r[2]")[ip]))
            vB = (float(r_eb.trajectory("barB.v[1]")[ip]), float(r_eb.trajectory("barB.v[2]")[ip]))
            phiB, wB = float(r_eb.trajectory("barB.phi")[ip]), float(r_eb.trajectory("barB.w")[ip])
            rc_x = rB[0] + math.sin(phiB) * 0.45
            rc_y = rB[1] - math.cos(phiB) * 0.45
            dxA, dyA = rc_x - rA[0], rc_y - rA[1]
            dxB, dyB = rc_x - rB[0], rc_y - rB[1]
            M6b = np.diag([2.5, 2.5, 2.5 * 1.4**2 / 12, 1.2, 1.2, 1.2 * 0.9**2 / 12])
            J3b = [[-1, 0, dyA, 1, 0, -dyB], [0, -1, -dxA, 0, 1, dxB], [0, 0, -1, 0, 0, 1]]
            sb_b = solve_constraint_activation_impulse(M6b.tolist(), J3b, [vA[0], vA[1], wA, vB[0], vB[1], wB], restitution=0.0)
            assert abs(float(r_eb.trajectory("barA.w")[i1]) - sb_b.post_velocity[2]) < 2e-6
            assert np.max(np.abs(r_eb.trajectory("Px") - r_eb.trajectory("Px")[0])) < 1e-13
            assert np.max(np.abs(r_eb.trajectory("Lz") - r_eb.trajectory("Lz")[0])) < 1e-7
            assert np.max(np.abs(r_eb.trajectory("E_ledger") - r_eb.trajectory("E_ledger")[0])) < 1e-7
        finally:
            r_eb.close()

        # 2c-i(c): RotationalLock1D negative-velocity work/angularImpulse & lockStart/maxTorque breakaway
        e_rl = build_exe(td, broad_mo, "BroadActivation.RotationalLockBreakawayAndSign", "s2_rot", stop_time=0.6, intervals=300)
        m_rl, _, _ = run_exe(td, e_rl)
        r_rl = OmcResult(m_rl)
        try:
            assert abs(float(r_rl.trajectory("lk1.work")[-1]) - (-4.0)) < 1e-7
            assert abs(float(r_rl.trajectory("lk1.angularImpulse")[-1]) - 2.0) < 1e-7
            assert abs(float(r_rl.trajectory("lk2.tRelease")[-1]) - 0.40) < 1e-4
            assert int(round(r_rl.trajectory("lk2.releaseReason")[-1])) == 3
        finally:
            r_rl.close()

        # 2c-ii: StartLockedDetachment
        e_sl = build_exe(td, broad_mo, "BroadActivation.StartLockedDetachment", "s2_detach", stop_time=1.0, intervals=500)
        m_sl, _, _ = run_exe(td, e_sl)
        r_sl = OmcResult(m_sl)
        try:
            t_rel = float(r_sl.trajectory("latch.tRelease")[-1])
            assert 0.3 < t_rel < 0.7 and int(round(r_sl.trajectory("latch.releaseReason")[-1])) == 1
            post = r_sl.trajectory("time") > t_rel + 0.005
            assert np.max(np.abs(r_sl.trajectory("E_pay")[post] - r_sl.trajectory("E_pay")[post][0])) < 1e-8
        finally:
            r_sl.close()

        # 2c-iii: DoublePendulumKneeLock
        e_kn = build_exe(td, broad_mo, "BroadActivation.DoublePendulumKneeLock", "s2_knee", stop_time=1.1, intervals=550)
        m_kn, _, _ = run_exe(td, e_kn)
        r_kn = OmcResult(m_kn)
        try:
            lck = np.abs(r_kn.trajectory("knee.mode") - 1.0) < 0.1
            assert np.sum(lck) > 200 and np.max(np.abs(r_kn.trajectory("j2.w")[lck])) < 1e-9
            assert int(round(r_kn.trajectory("knee.nLocks")[-1])) == 1 and int(round(r_kn.trajectory("knee.nReleases")[-1])) == 1
        finally:
            r_kn.close()

        # 2c-iv: LineSlideAndPrismaticLock
        e_ls = build_exe(td, broad_mo, "BroadActivation.LineSlideAndPrismaticLock", "s2_lineslide", stop_time=0.6, intervals=300)
        m_ls, _, _ = run_exe(td, e_ls)
        r_ls = OmcResult(m_ls)
        try:
            lck_n = np.abs(r_ls.trajectory("normalLock.mode") - 1.0) < 0.1
            assert np.sum(lck_n) > 50 and np.max(np.abs(r_ls.trajectory("bead.v[2]")[lck_n])) < 1e-8
            assert abs(float(r_ls.trajectory("bead.v[1]")[-1]) - 2.0) < 1e-8  # tangent free!
            lck_r = np.abs(r_ls.trajectory("railLock.mode") - 1.0) < 0.1
            assert np.sum(lck_r) > 50 and np.max(np.abs(r_ls.trajectory("rail.v")[lck_r])) < 1e-8
        finally:
            r_ls.close()

        # 2c-v: RopeLengthClamp (PlanarRope(useLengthPort=true) + BilateralLock1D)
        e_rp = build_exe(td, broad_mo, "BroadActivation.RopeLengthClamp", "s2_rope", stop_time=0.65, intervals=325)
        m_rp, _, _ = run_exe(td, e_rp)
        r_rp = OmcResult(m_rp)
        try:
            lck_rp = np.abs(r_rp.trajectory("clamp.mode") - 1.0) < 0.1
            assert np.sum(lck_rp) > 100 and np.max(np.abs(r_rp.trajectory("drop.v")[lck_rp])) < 1e-8
            assert float(r_rp.trajectory("drop.v")[-1]) > 1.0  # resumed falling after release!
        finally:
            r_rp.close()

        # 2c-vi: CaptureLiftsFloorBlock (FrameLock2D + UnilateralStop1D)
        e_fl = build_exe(td, broad_mo, "BroadActivation.CaptureLiftsFloorBlock", "s2_lift", stop_time=0.5, intervals=250)
        m_fl, _, _ = run_exe(td, e_fl)
        r_fl = OmcResult(m_fl)
        try:
            i1 = int(np.nonzero(np.abs(r_fl.trajectory("lock.mode") - 1.0) < 0.1)[0][0])
            i2 = int(np.nonzero(np.abs(r_fl.trajectory("lock.mode") - 2.0) < 0.1)[0][0])
            assert int(round(r_fl.trajectory("floorStop.mode")[i1])) == 0  # lifted off floor!
            vy_ex = float(r_fl.trajectory("particle.v[2]")[i2 - 1]) / 3.0
            assert abs(float(r_fl.trajectory("blk.v[2]")[i1]) - vy_ex) < 2e-5
        finally:
            r_fl.close()
        print("  [PASS] 2c TwoDisksWeld, EccentricTwoBarWeld, RotationalLockSign/Breakaway, StartLockedDetachment, DoublePendulumKneeLock, LineSlide/PrismaticLock, RopeLengthClamp, CaptureLiftsFloorBlock")


# =============================================================================
# SUITE 3: Astra Gate 1 — Fail-Closed Guards (Build-Separated Runtime/Init Refusals)
# =============================================================================
def suite_3_fail_closed_guards() -> None:
    print("\n3. Astra Gate 1 — Build-Separated Fail-Closed Guards")
    guards_mo = r'''
package GuardProbes
  import T = Modelica.Mechanics.Translational.Components;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;

  // 3a: lockStart with nonzero initial speed -> init refusal
  model BadLockStart
    T.Mass m(m = 1.0, s(start = 0, fixed = true), v(start = 1.0, fixed = true));
    SM.BilateralLock1D lock(lockStart = true);
  equation
    connect(m.flange_b, lock.flange);
  end BadLockStart;

  // 3b: Pin (weld=false) with maxTorque > 0 -> init refusal
  model BadPinMaxTorque
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed a;
    PM.Parts.Body b(m = 1.0, I = 0.1, animate = false, r(start={0,0}, each fixed=true), v(start={0,0}, each fixed=true), phi(start=0, fixed=true), w(start=0, fixed=true));
    SM.FrameLock2D lock(weld = false, maxTorque = 5.0, useEngage = true);
  equation
    connect(a.frame, lock.frame_a); connect(b.frame_a, lock.frame_b);
    lock.engage = false;
  end BadPinMaxTorque;

  // 3c-mid: Astra's +0.5 J midpoint coincident external impulse counterexample!
  model AstraCoincidentImpulseMid
    parameter Real tau = 1e-4;
    T.Mass m(m = 1.0, s(start = -0.1, fixed = true), v(start = 1.0, fixed = true));
    SM.BilateralLock1D lock(tau = tau, vExitTol = 1e-4, useEngage = true);
  equation
    connect(m.flange_b, lock.flange);
    lock.engage = m.s >= 0.0;
    when time >= 0.1 + 0.5*tau then
      reinit(m.v, pre(m.v) - 2.0);
    end when;
  end AstraCoincidentImpulseMid;

  // 3c-exit: Astra's EXACT pulse-exit (t0 + tau) reinit counterexample!
  // Modelica applies reinit after other when-equations in the same event iteration; the
  // settled Hold-mode residual velocity guard MUST catch it immediately on Hold entry!
  model AstraCoincidentImpulseExit
    parameter Real tau = 1e-4;
    T.Mass m(m = 1.0, s(start = -0.1, fixed = true), v(start = 1.0, fixed = true));
    SM.BilateralLock1D lock(tau = tau, vExitTol = 1e-4, useEngage = true);
  equation
    connect(m.flange_b, lock.flange);
    lock.engage = m.s >= 0.0;
    when time >= 0.1 + tau then
      reinit(m.v, pre(m.v) - 2.0);
    end when;
  end AstraCoincidentImpulseExit;

  // 3d-disp: maxArrestDisp exceeded -> runtime refusal
  model SweepExceeded
    T.Mass m(m = 1.0, s(start = -0.1, fixed = true), v(start = 10.0, fixed = true));
    SM.BilateralLock1D lock(tau = 1e-3, maxArrestDisp = 1e-3, useEngage = true);
  equation
    connect(m.flange_b, lock.flange);
    lock.engage = m.s >= 0.0;
  end SweepExceeded;

  // 3d-rev: Reversing carrier with ZERO endpoint angle and ZERO endpoint angular speed at t0 and t0+tau,
  // yet peaking at 0.08 rad > maxFrameRotation=0.05 mid-pulse -> caught by continuous Arrest excursion guard!
  model ReversingCarrierExcursion
    parameter Real tau = 1e-3;
    parameter Real pi = Modelica.Constants.pi;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed ground(r = {0, 0});
    PM.Joints.Revolute drive(useFlange = true, animate = false);
    Modelica.Mechanics.Rotational.Sources.Position pos(exact = true);
    PM.Parts.Body b(m = 1.0, I = 0.1, animate = false,
      r(start = {0.2, 0.0}, each fixed = true), v(start = {0.0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true));
    SM.FrameLock2D lock(weld = true, tau = tau, maxFrameRotation = 0.05, useEngage = true);
    Real u = (time - 0.1) / tau;
  equation
    connect(ground.frame, drive.frame_a);
    connect(pos.flange, drive.flange_a);
    pos.phi_ref = if time > 0.1 and time < 0.1 + tau then 0.08 * sin(pi * u)^2 else 0.0;
    connect(drive.frame_b, lock.frame_a);
    connect(b.frame_a, lock.frame_b);
    lock.engage = time >= 0.1;
  end ReversingCarrierExcursion;

  // 3e: Unrepresentable pulse interval (time + tau == time at t = 1e12, tau = 1e-5) -> runtime refusal
  model UnrepresentablePulse
    T.Mass m(m = 1.0, s(start = 0.0, fixed = true), v(start = 1.0, fixed = true));
    SM.BilateralLock1D lock(tau = 1e-5, useEngage = true);
  equation
    connect(m.flange_b, lock.flange);
    lock.engage = time >= 1.0e12 + 0.5;
  end UnrepresentablePulse;

  // 3f: lockStart = true with initial overload |F(0)| > maxForce -> init refusal (Neon #1)
  model InitialOverloadLockStart
    T.Mass m(m = 1.0, s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Sources.ConstantForce f(f_constant = -10.0);
    SM.BilateralLock1D lock(lockStart = true, maxForce = 5.0);
  equation
    connect(m.flange_a, lock.flange);
    connect(m.flange_b, f.flange);
  end InitialOverloadLockStart;

  // 3g: lockStart = false with engage(0) == true -> init refusal (Neon #1)
  model EngageTrueAtZero
    T.Mass m(m = 1.0, s(start = 0.0, fixed = true), v(start = -2.0, fixed = true));
    SM.BilateralLock1D lock(lockStart = false, useEngage = true);
  equation
    connect(m.flange_b, lock.flange);
    lock.engage = m.s <= 0.0;
  end EngageTrueAtZero;

  // 3h: Held release = true suppresses engagement in Free mode (0 locks, 0 work, Neon #2)
  model ReleaseSuppressesEngage
    T.Mass m(m = 1.0, s(start = 0.0, fixed = true), v(start = 2.0, fixed = true));
    SM.BilateralLock1D lock(lockStart = false, useEngage = true, useRelease = true);
  equation
    connect(m.flange_b, lock.flange);
    lock.engage = time >= 0.05;
    lock.release = true;
  end ReleaseSuppressesEngage;
end GuardProbes;
'''
    with tempfile.TemporaryDirectory(prefix="bc_s3_") as tmp:
        td = Path(tmp)
        for cls, tag, expected_substr, start_t, stop_t in [
            ("GuardProbes.BadLockStart", "3a", "consistent zero initial relative velocity", 0.0, 0.1),
            ("GuardProbes.BadPinMaxTorque", "3b", "maxTorque > 0 requires weld = true", 0.0, 0.1),
            ("GuardProbes.AstraCoincidentImpulseMid", "3c_mid", "unresolved residual velocity", 0.0, 0.2),
            ("GuardProbes.AstraCoincidentImpulseExit", "3c_exit", "Hold mode violated residual velocity", 0.0, 0.2),
            ("GuardProbes.SweepExceeded", "3d_disp", "maxArrestDisp", 0.0, 0.2),
            ("GuardProbes.ReversingCarrierExcursion", "3d_rev", "exceeded bound", 0.0, 0.2),
            ("GuardProbes.UnrepresentablePulse", "3e", "not representable", 1e12, 1e12 + 1.0),
            ("GuardProbes.InitialOverloadLockStart", "3f", "initial load limit", 0.0, 0.1),
            ("GuardProbes.EngageTrueAtZero", "3g", "engage = true at t = 0", 0.0, 0.1),
        ]:
            exe = build_exe(td, guards_mo, cls, f"s3_{tag}", stop_time=stop_t, intervals=200)
            _, log, _ = run_exe(
                td, exe, tag="fail",
                start_time=start_t if start_t > 0 else None,
                stop_time=stop_t if start_t > 0 else None,
                step_size=(stop_t - start_t) / 200.0 if start_t > 0 else None,
                expect_fail=True,
            )
            assert expected_substr in log, f"{tag}: expected {expected_substr!r} in failure log:\n{log[-1000:]}"
            print(f"  [PASS] {tag} ({cls.split('.')[-1]}): compiled cleanly, failed closed with {expected_substr!r}")

        # 3h positive control: held release = true cleanly prevents engagement in Free mode
        exe_3h = build_exe(td, guards_mo, "GuardProbes.ReleaseSuppressesEngage", "s3_3h", stop_time=0.2, intervals=100)
        mat_3h, _, _ = run_exe(td, exe_3h)
        res_3h = OmcResult(mat_3h)
        try:
            assert int(round(res_3h.trajectory("lock.nLocks")[-1])) == 0
            assert abs(float(res_3h.trajectory("lock.work")[-1])) < 1e-12
            assert abs(float(res_3h.trajectory("m.v")[-1]) - 2.0) < 1e-12
        finally:
            res_3h.close()
        print("  [PASS] 3h (ReleaseSuppressesEngage): held release=true prevented Arrest/Hold (nLocks=0, work=0, v=2.0)")


# =============================================================================
# SUITE 4: Astra Gate 2a — Closed-Loop Capture & Rank/Indeterminacy Checks
# =============================================================================
def suite_4_closed_loop_and_rank() -> None:
    print("\n4. Astra Gate 2a — Closed-Loop Capture & Rank-Deficiency Detection")
    # 4a: Regular 1-DOF crank-slider closed loop locked via BilateralLock1D (slider) AND RotationalLock1D (crank),
    # cross-checked against OMC symbolic linearization (operating_point -> mobility -> bilateral_activation) of the
    # ACTUAL assembled crank-slider!
    crank_pkg = r'''
package CrankSliderChecks
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;

  model CrankSliderLockSlider
    parameter SI.Time tau = 1e-6;
    parameter Real L1 = 0.4; parameter Real L2 = 0.9;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed gCrank(r = {0, 0}), gRail(r = {0, 0});
    PM.Joints.Revolute jCrank(animate = false, phi(start = 0.6, fixed = true), w(start = 2.0, fixed = true));
    PM.Parts.FixedTranslation arm1a(r = {L1/2, 0}, animate = false), arm1b(r = {L1/2, 0}, animate = false);
    PM.Parts.Body crank(m = 1.0, I = 1.0*L1^2/12, animate = false);
    PM.Joints.Revolute jPin(animate = false);
    PM.Parts.FixedTranslation arm2a(r = {L2/2, 0}, animate = false), arm2b(r = {L2/2, 0}, animate = false);
    PM.Parts.Body conrod(m = 1.5, I = 1.5*L2^2/12, animate = false);
    PM.Joints.Revolute jWrist(animate = false);
    PM.Joints.Prismatic slider(r = {1, 0}, useFlange = true, animate = false, s(start = 1.15));
    PM.Parts.Body piston(m = 2.0, I = 0.05, animate = false);
    SM.BilateralLock1D brake(tau = tau, useEngage = true, useRelease = true);
  equation
    connect(gCrank.frame, jCrank.frame_a);
    connect(jCrank.frame_b, arm1a.frame_a); connect(arm1a.frame_b, crank.frame_a);
    connect(arm1a.frame_b, arm1b.frame_a); connect(arm1b.frame_b, jPin.frame_a);
    connect(jPin.frame_b, arm2a.frame_a); connect(arm2a.frame_b, conrod.frame_a);
    connect(arm2a.frame_b, arm2b.frame_a); connect(arm2b.frame_b, jWrist.frame_a);
    connect(jWrist.frame_b, piston.frame_a);
    connect(gRail.frame, slider.frame_a); connect(slider.frame_b, piston.frame_a);
    connect(slider.flange_a, brake.flange);
    brake.engage = time >= 0.05;
    brake.release = time >= 0.30;
  end CrankSliderLockSlider;

  model CrankSliderLockCrank
    parameter SI.Time tau = 1e-6;
    parameter Real L1 = 0.4; parameter Real L2 = 0.9;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed gCrank(r = {0, 0}), gRail(r = {0, 0});
    PM.Joints.Revolute jCrank(useFlange = true, animate = false, phi(start = 0.6, fixed = true), w(start = 2.0, fixed = true));
    PM.Parts.FixedTranslation arm1a(r = {L1/2, 0}, animate = false), arm1b(r = {L1/2, 0}, animate = false);
    PM.Parts.Body crank(m = 1.0, I = 1.0*L1^2/12, animate = false);
    PM.Joints.Revolute jPin(animate = false);
    PM.Parts.FixedTranslation arm2a(r = {L2/2, 0}, animate = false), arm2b(r = {L2/2, 0}, animate = false);
    PM.Parts.Body conrod(m = 1.5, I = 1.5*L2^2/12, animate = false);
    PM.Joints.Revolute jWrist(animate = false);
    PM.Joints.Prismatic slider(r = {1, 0}, animate = false, s(start = 1.15));
    PM.Parts.Body piston(m = 2.0, I = 0.05, animate = false);
    SM.RotationalLock1D crankLock(tau = tau, useEngage = true, useRelease = true);
  equation
    connect(gCrank.frame, jCrank.frame_a);
    connect(jCrank.frame_b, arm1a.frame_a); connect(arm1a.frame_b, crank.frame_a);
    connect(arm1a.frame_b, arm1b.frame_a); connect(arm1b.frame_b, jPin.frame_a);
    connect(jPin.frame_b, arm2a.frame_a); connect(arm2a.frame_b, conrod.frame_a);
    connect(arm2a.frame_b, arm2b.frame_a); connect(arm2b.frame_b, jWrist.frame_a);
    connect(jWrist.frame_b, piston.frame_a);
    connect(gRail.frame, slider.frame_a); connect(slider.frame_b, piston.frame_a);
    connect(jCrank.flange_a, crankLock.flange);
    crankLock.engage = time >= 0.05;
    crankLock.release = time >= 0.30;
  end CrankSliderLockCrank;

  model CrankSliderProbe
    import T = Modelica.Mechanics.Translational.Sources;
    import R = Modelica.Mechanics.Rotational.Sources;
    parameter Real L1 = 0.4; parameter Real L2 = 0.9;
    parameter Real phi0 = 0.6; parameter Real w0 = 2.0;
    input Real fSlider;
    input Real tCrank;
    output Real vSlider;
    output Real wCrank;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed gCrank(r = {0, 0}), gRail(r = {0, 0});
    PM.Joints.Revolute jCrank(useFlange = true, animate = false, stateSelect = StateSelect.always, phi(start = phi0, fixed = true), w(start = w0, fixed = true));
    PM.Parts.FixedTranslation arm1a(r = {L1/2, 0}, animate = false), arm1b(r = {L1/2, 0}, animate = false);
    PM.Parts.Body crank(m = 1.0, I = 1.0*L1^2/12, animate = false);
    PM.Joints.Revolute jPin(animate = false);
    PM.Parts.FixedTranslation arm2a(r = {L2/2, 0}, animate = false), arm2b(r = {L2/2, 0}, animate = false);
    PM.Parts.Body conrod(m = 1.5, I = 1.5*L2^2/12, animate = false);
    PM.Joints.Revolute jWrist(animate = false);
    PM.Joints.Prismatic slider(r = {1, 0}, useFlange = true, animate = false, s(start = 1.15));
    PM.Parts.Body piston(m = 2.0, I = 0.05, animate = false);
    T.Force actS;
    R.Torque actC;
  equation
    connect(gCrank.frame, jCrank.frame_a);
    connect(jCrank.frame_b, arm1a.frame_a); connect(arm1a.frame_b, crank.frame_a);
    connect(arm1a.frame_b, arm1b.frame_a); connect(arm1b.frame_b, jPin.frame_a);
    connect(jPin.frame_b, arm2a.frame_a); connect(arm2a.frame_b, conrod.frame_a);
    connect(arm2a.frame_b, arm2b.frame_a); connect(arm2b.frame_b, jWrist.frame_a);
    connect(jWrist.frame_b, piston.frame_a);
    connect(gRail.frame, slider.frame_a); connect(slider.frame_b, piston.frame_a);
    connect(actS.flange, slider.flange_a); actS.f = fSlider;
    connect(actC.flange, jCrank.flange_a); actC.tau = tCrank;
    vSlider = slider.v;
    wCrank = jCrank.w;
  end CrankSliderProbe;
end CrankSliderChecks;
'''
    with tempfile.TemporaryDirectory(prefix="bc_s4_") as tmp:
        td = Path(tmp)
        exe_cs = build_exe(td, crank_pkg, "CrankSliderChecks.CrankSliderLockSlider", "s4_slider", stop_time=0.4, intervals=200, tolerance=1e-11)
        mat_cs, _, _ = run_exe(td, exe_cs)
        res_s = OmcResult(mat_cs)
        try:
            lck = np.abs(res_s.trajectory("brake.mode") - 1.0) < 0.1
            i2 = int(np.nonzero(np.abs(res_s.trajectory("brake.mode") - 2.0) < 0.1)[0][0])
            ip = max(0, i2 - 1)
            phi_hit = float(res_s.trajectory("jCrank.phi")[ip])
            w_hit = float(res_s.trajectory("jCrank.w")[ip])
            j_slider_meas = float(res_s.trajectory("brake.impulse")[-1])
            assert np.sum(lck) > 80 and np.max(np.abs(res_s.trajectory("slider.v")[lck])) < 1e-8
            assert np.max(np.abs(res_s.trajectory("jCrank.w")[lck])) < 1e-8
            assert float(res_s.trajectory("brake.exitVelError")[-1]) < 1e-8
            assert int(round(res_s.trajectory("brake.nLocks")[-1])) == 1
            assert int(round(res_s.trajectory("brake.nReleases")[-1])) == 1
            assert int(round(res_s.trajectory("brake.mode")[-1])) == 0
        finally:
            res_s.close()

        exe_cc = build_exe(td, crank_pkg, "CrankSliderChecks.CrankSliderLockCrank", "s4_crank", stop_time=0.4, intervals=200, tolerance=1e-11)
        mat_cc, _, _ = run_exe(td, exe_cc)
        res_c = OmcResult(mat_cc)
        try:
            lck_c = np.abs(res_c.trajectory("crankLock.mode") - 1.0) < 0.1
            j_crank_meas = float(res_c.trajectory("crankLock.angularImpulse")[-1])
            assert np.sum(lck_c) > 80 and np.max(np.abs(res_c.trajectory("jCrank.w")[lck_c])) < 1e-8
            assert float(res_c.trajectory("crankLock.exitAngVelError")[-1]) < 1e-8
            assert int(round(res_c.trajectory("crankLock.nLocks")[-1])) == 1
            assert int(round(res_c.trajectory("crankLock.nReleases")[-1])) == 1
            assert int(round(res_c.trajectory("crankLock.mode")[-1])) == 0
        finally:
            res_c.close()

        # Linearize the ACTUAL assembled crank-slider at (phi_hit, w_hit) via OMC operating_point!
        probe_file = td / "CrankSliderProbe.mo"
        probe_file.write_text(crank_pkg, encoding="utf-8")
        with sa.open_model("CrankSliderChecks.CrankSliderProbe", [probe_file], td / "op_cs") as om:
            op_cs = sa.operating_point(om, {"phi0": phi_hit, "w0": w_hit}, ["vSlider", "wCrank"])
        W_s, u_s = ui.mobility(op_cs, ["fSlider"], ["vSlider"], feedthrough_tol=1e-12)
        W_c, u_c = ui.mobility(op_cs, ["tCrank"], ["wCrank"], feedthrough_tol=1e-12)
        W_both, u_both = ui.mobility(op_cs, ["fSlider", "tCrank"], ["vSlider", "wCrank"], feedthrough_tol=1e-12)
        ba_s = ui.bilateral_activation(W_s, u_s, labels=["slider"])
        ba_c = ui.bilateral_activation(W_c, u_c, labels=["crank"])
        # Single-row slider & crank arrest impulses match exact OMC-linearized closed-loop mobility!
        err_js = abs(j_slider_meas - float(ba_s.J[0]))
        err_jc = abs(j_crank_meas - float(ba_c.J[0]))
        assert err_js < 2e-5 and err_jc < 2e-5, f"Crank-slider impulse mismatch: slider={err_js:.2e}, crank={err_jc:.2e}"
        # Simultaneously locking BOTH slider and crank on the 1-DOF closed loop is rank 1/2 -> caught fail-closed!
        aud_both = ui.check_active_set_rank(W_both, labels=["slider", "crank"])
        assert not aud_both.full_rank and aud_both.rank == 1 and aud_both.expected_rank == 2
        print(f"  [PASS] 4a Assembled 1-DOF crank-slider: BilateralLock1D (dJ={err_js:.2e}) & RotationalLock1D (dJ={err_jc:.2e}) vs OMC mobility; dual-lock rank={aud_both.rank}/2")

    # 4b. Overconstrained 2-row pin on 1-DOF crank tip + Stress S1 + Astra/Neon rank-oracle counterexamples!
    I_crank = 1.0 * 0.4**2 / 3.0
    L1, phi = 0.4, 0.6
    J_tip = np.array([[-L1 * math.sin(phi)], [L1 * math.cos(phi)]])
    W_tip = J_tip @ np.array([[1.0 / I_crank]]) @ J_tip.T
    aud_tip = ui.check_active_set_rank(W_tip, labels=["tip_x", "tip_y"])
    assert not aud_tip.full_rank and aud_tip.rank == 1 and aud_tip.expected_rank == 2
    raised_tip = False
    try:
        ui.bilateral_activation(W_tip, (J_tip @ np.array([2.0])).ravel(), labels=["tip_x", "tip_y"])
    except ValueError as e:
        raised_tip = "Rank-deficient" in str(e)
    assert raised_tip

    # Stress S1 redundant double weld (rank 3/6)
    M6 = np.diag([2.0, 2.0, 0.5, 1.0, 1.0, 0.2])
    J6 = np.array([
        [-1, 0, 0, 1, 0, 0], [0, -1, 0.2, 0, 1, -0.2], [0, 0, -1, 0, 0, 1],
        [-1, 0, 0, 1, 0, 0], [0, -1, -0.2, 0, 1, 0.2], [0, 0, -1, 0, 0, 1],
    ], dtype=float)
    W6 = J6 @ np.linalg.inv(M6) @ J6.T
    u6 = J6 @ np.array([0, 0, 0, 0, -2.0, 0], dtype=float)
    aud6 = ui.check_active_set_rank(W6, labels=["c1_x", "c1_y", "c1_phi", "c2_x", "c2_y", "c2_phi"])
    assert not aud6.full_rank and aud6.rank == 3 and aud6.expected_rank == 6
    ba_rd = ui.bilateral_activation(W6, u6, allow_rank_deficient=True)
    assert not ba_rd.identifiable and ba_rd.J is None and abs(ba_rd.delta_k - (-4.0 / 3.0)) < 1e-12

    # Astra #1, #2-recheck & Neon #3/#4 rank-oracle regressions:
    # (i) Indefinite matrices (including with an unrelated 1e13 diagonal row!) MUST raise ValueError!
    for bad_W, desc in [
        ([[1.0, 1.0], [1.0, 0.0]], "zero-diagonal indefinite [[1,1],[1,0]]"),
        ([[1e-12, 1e-3], [1e-3, 1.0]], "tiny-diagonal indefinite [[1e-12,1e-3],[1e-3,1]]"),
        ([[1.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1e13]], "indefinite block next to 1e13 row"),
        (np.diag([1.0, -1.0, 1e13]), "negative diagonal -1 next to 1e13 row"),
    ]:
        raised_indef = False
        try:
            ui.check_active_set_rank(bad_W)
        except ValueError as e:
            raised_indef = "not positive semidefinite" in str(e)
        assert raised_indef, f"check_active_set_rank failed to reject {desc}"

    # (ii) Well-conditioned mixed-scale diagonals MUST pass as full-rank with cond == 1.0!
    for good_W, exp_n in [(np.diag([1.0, 1e-12]), 2), (np.diag([1e-2, 1e-2, 1e8]), 3)]:
        aud_g = ui.check_active_set_rank(good_W)
        assert aud_g.full_rank and aud_g.rank == exp_n and abs(aud_g.condition_number - 1.0) < 1e-12

    # (iii) Overflow-safe symmetrization & finite residual check on [[1e308]], u_minus=[0.0]
    ba_huge = ui.bilateral_activation([[1e308]], [0.0])
    assert ba_huge.identifiable and np.all(np.isfinite(ba_huge.u_plus)) and abs(float(ba_huge.u_plus[0])) == 0.0
    assert np.all(np.isfinite(ba_huge.J)) and abs(float(ba_huge.J[0])) == 0.0

    # (iv) diag_tol excludes diagonal from off-diagonal coupling check & rejects Schur-indefinite coupled matrices!
    aud_dt = ui.check_active_set_rank(np.diag([1.0, 1e-6]), diag_tol=1e-5)
    assert not aud_dt.full_rank and aud_dt.rank == 1 and aud_dt.zero_mobility_rows == ["row1"]
    for bad_dt_W, bad_dt, desc in [
        ([[1e-6, 0.003, 0.003], [0.003, 1.0, 0.0], [0.003, 0.0, 1.0]], 1e-5, "Schur-indefinite under positive diag_tol"),
        ([[1e200, 1e300], [1e300, 1e201]], 1e200, "huge-scale indefinite under diag_tol=1e200"),
    ]:
        raised_dt = False
        try:
            ui.check_active_set_rank(bad_dt_W, diag_tol=bad_dt)
        except ValueError as e:
            raised_dt = "not positive semidefinite" in str(e)
        assert raised_dt, f"check_active_set_rank failed to reject {desc}"
    # Underflow-safe positive definite at diag_tol=1e-200 & Cauchy-Schwarz equality at diag_tol=3.0 (sqrt(3)*sqrt(3) ULP)
    aud_tiny = ui.check_active_set_rank([[1e-200, 1e-200], [1e-200, 2e-200]], diag_tol=1e-200)
    assert aud_tiny.rank == 1 and aud_tiny.zero_mobility_rows == ["row0"]
    aud_eq3 = ui.check_active_set_rank([[3.0, 3.0], [3.0, 3.0]], diag_tol=3.0)
    assert not aud_eq3.full_rank and aud_eq3.rank == 0 and aud_eq3.zero_mobility_rows == ["row0", "row1"]
    # Subnormal diagonal preserved intact in W_sym
    d_sub = float(np.nextafter(0.0, 1.0))
    aud_sub = ui.check_active_set_rank([[d_sub]])
    assert aud_sub.full_rank and float(aud_sub.W_sym[0, 0]) == d_sub
    print("  [PASS] 4b Rank oracle regressions: crank-tip (1/2), Stress S1 (3/6), all indefinite/Schur/1e13/1e200 matrices rejected, mixed-scale/subnormal/1e-200/1e308 verified")


# =============================================================================
# SUITE 5: Astra Gate 2b — Overlapping Bilateral Pulse & Elastic UnilateralStop1D Rebound
# =============================================================================
def suite_5_overlapping_elastic_rebound() -> None:
    print("\n5. Astra Gate 2b — Overlapping Bilateral Pulse & Elastic UnilateralStop1D Rebound")
    overlap_mo = r'''
package OverlapProbes
  import T = Modelica.Mechanics.Translational.Components;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;

  // 5a: Same-DOF incompatible overlap: UnilateralStop1D(e=0.8) and BilateralLock1D prescribe
  // contradictory accelerations on the same 1-DOF mass -> DAE linear solver fails closed at t0 + 0.3*tau!
  model SameDofOverlap
    parameter Real tau = 1e-4;
    T.Mass m(m = 1.0, s(start = 0.2, fixed = true), v(start = -2.0, fixed = true));
    SM.UnilateralStop1D elasticWall(e = 0.8, tau = tau);
    SM.BilateralLock1D latch(tau = tau, useEngage = true);
  equation
    connect(m.flange_a, elasticWall.flange);
    connect(m.flange_b, latch.flange);
    latch.engage = time >= 0.1 + 0.3*tau;
  end SameDofOverlap;

  // 5b: Distinct-DOF coupled overlap (two masses linked by a spring, elastic impact on m1 while
  // BilateralLock1D triggers on m2 at t0 + 0.3*tau -> nonsingular DAE, caught by assembly overlap monitor!)
  model CoupledOverlapMonitor
    parameter Real tau = 1e-4;
    T.Mass m1(m = 1.0, s(start = 0.2, fixed = true), v(start = -2.0, fixed = true));
    T.Mass m2(m = 1.0, s(start = 1.2, fixed = true), v(start = -2.0, fixed = true));
    T.Spring k(c = 100.0, s_rel0 = 1.0);
    SM.UnilateralStop1D elasticWall(e = 0.8, tau = tau);
    SM.BilateralLock1D latch(tau = tau, useEngage = true);
    discrete Boolean overlapDetected(start = false, fixed = true);
  equation
    connect(m1.flange_a, elasticWall.flange);
    connect(m1.flange_b, k.flange_a);
    connect(k.flange_b, m2.flange_a);
    connect(m2.flange_b, latch.flange);
    latch.engage = time >= 0.1 + 0.3*tau;
    when elasticWall.mode == 2 and latch.capturing then
      overlapDetected = true;
    end when;
    assert(not overlapDetected, "Assembly arbitration: overlapping UnilateralStop1D impact and BilateralLock1D pulse refused");
  end CoupledOverlapMonitor;

  // 5c: Arbitrated assembly: latch engagement gated by `not (elasticWall.mode == 2)` -> clean elastic bounce!
  model ArbitratedBounceOnly
    parameter Real tau = 1e-4;
    T.Mass m(m = 1.0, s(start = 0.2, fixed = true), v(start = -2.0, fixed = true));
    SM.UnilateralStop1D elasticWall(e = 0.8, tau = tau);
    SM.BilateralLock1D latch(tau = tau, useEngage = true);
  equation
    connect(m.flange_a, elasticWall.flange);
    connect(m.flange_b, latch.flange);
    latch.engage = (m.s <= 0.0 and m.v < 0.0) and not (elasticWall.mode == 2);
  end ArbitratedBounceOnly;
end OverlapProbes;
'''
    with tempfile.TemporaryDirectory(prefix="bc_s5_") as tmp:
        td = Path(tmp)
        exe_s = build_exe(td, overlap_mo, "OverlapProbes.SameDofOverlap", "s5_same", stop_time=0.2, intervals=200)
        _, log_s, _ = run_exe(td, exe_s, expect_fail=True)
        assert ("Solving linear system" in log_s) or ("unresolved residual velocity" in log_s), log_s[-1000:]

        exe_c = build_exe(td, overlap_mo, "OverlapProbes.CoupledOverlapMonitor", "s5_coup", stop_time=0.2, intervals=200)
        _, log_c, _ = run_exe(td, exe_c, expect_fail=True)
        assert "overlapping UnilateralStop1D" in log_c, log_c[-1000:]

        exe_a = build_exe(td, overlap_mo, "OverlapProbes.ArbitratedBounceOnly", "s5_arb", stop_time=0.25, intervals=250)
        mat_a, _, _ = run_exe(td, exe_a)
        res_a = OmcResult(mat_a)
        try:
            assert abs(float(res_a.trajectory("m.v")[-1]) - 1.6) < 1e-4
            assert int(round(res_a.trajectory("latch.nLocks")[-1])) == 0
        finally:
            res_a.close()
        print("  [PASS] 5a/5b/5c Same-DOF overlap failed closed (singular DAE), distinct-DOF overlap caught by monitor, arbitrated bounce exact (v+ = +1.6 m/s)")


# =============================================================================
# SUITE 6: Astra Gate 2c — Release While engage==true, Hysteretic Recapture, Pure-Couple maxTorque & Dual Trip
# =============================================================================
def suite_6_release_and_breakaway() -> None:
    print("\n6. Astra Gate 2c — Breakaway Semantics, Hysteretic Recapture, Pure-Couple maxTorque & Dual Trip")
    rel_mo = r'''
package ReleaseProbes
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;

  // 6a: Breakaway while engage (gap <= 0) stays continuously true (test both allowRecapture=false & true!)
  // Mass drops onto floor-pin (gap <= 0 stays true because gravity pulls downward!); increasing downward pull breaks maxForce!
  model BreakWhileEngaged
    parameter Boolean allowRecap = false annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed anchor(r = {0, 0});
    PM.Parts.Body blk(m = 1.0, I = 0.05, animate = false,
      r(start = {0, 0.1}, each fixed = true), v(start = {0, -1.0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true));
    // Applied ramp downward force so total load exceeds maxForce=15 N cleanly in Hold mode!
    PM.Sources.WorldForce pull(resolveInFrame = Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world, animation = false);
    SM.FrameLock2D latch(weld = true, tau = 1e-5, useEngage = true, useRelease = false,
      maxForce = 15.0, allowRecapture = allowRecap);
  equation
    connect(anchor.frame, latch.frame_a);
    connect(blk.frame_a, latch.frame_b);
    connect(blk.frame_a, pull.frame_b);
    pull.force = {0.0, -20.0*time, 0.0};
    // Engage stays TRUE for all y <= 0 (including at and after breakaway!)
    latch.engage = blk.r[2] <= 0.0;
  end BreakWhileEngaged;

  // 6b: Hysteretic recapture after genuine engage clearance (ball bounces back up via spring, then falls again!)
  model HystereticRecapture
    import T = Modelica.Mechanics.Translational.Components;
    T.Mass m(m = 1.0, s(start = 0.2, fixed = true), v(start = -2.0, fixed = true));
    SM.BilateralLock1D latch(tau = 1e-5, useEngage = true, useRelease = true, allowRecapture = true, rearmDelay = 0.02);
    Modelica.Mechanics.Translational.Sources.Force drive;
  equation
    connect(m.flange_a, latch.flange);
    connect(m.flange_b, drive.flange);
    // Push upward after first release so s > 0.05 clears engage, then push back down to trigger second capture!
    drive.f = if time < 0.25 then 0.0 elseif time < 0.45 then 8.0 else -12.0;
    latch.engage = m.s <= 0.0;
    latch.release = time >= 0.22 and time < 0.30;
  end HystereticRecapture;

  // 6c: Pure-couple maxTorque breakaway on FrameLock2D(weld = true) with Fmag == 0!
  model PureCoupleBreakaway
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed anchor(r = {0, 0});
    PM.Parts.Body rotor(m = 1.0, I = 0.2, animate = false,
      r(start = {0, 0}, each fixed = true), v(start = {0, 0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true));
    PM.Sources.WorldForce twist(resolveInFrame = Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world, animation = false);
    SM.FrameLock2D weld(weld = true, lockStart = true, useEngage = false, useRelease = false,
      maxForce = 10.0, maxTorque = 4.0);
  equation
    connect(anchor.frame, weld.frame_a);
    connect(rotor.frame_a, weld.frame_b);
    connect(rotor.frame_a, twist.frame_b);
    twist.force = {0.0, 0.0, 10.0 * time}; // crosses maxTorque = 4.0 N.m at t = 0.40 s with Fmag == 0!
  end PureCoupleBreakaway;

  // 6d: Simultaneous symmetric dual-latch breakaway under uniform growing downward load
  model SimultaneousDualTrip
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, animateWorld = false, animateGravity = false);
    PM.Parts.Fixed gL(r = {-0.5, 0}), gR(r = {0.5, 0});
    PM.Parts.Body beam(m = 2.0, I = 0.5, animate = false,
      r(start = {0, 0}, each fixed = true), v(start = {0, 0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true));
    PM.Parts.FixedTranslation endL(r = {-0.5, 0}, animate = false), endR(r = {0.5, 0}, animate = false);
    PM.Sources.WorldForce load(resolveInFrame = Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world, animation = false);
    // Two Pin latches at (-0.5, 0) and (+0.5, 0) carrying vertical load symmetrically:
    // Use 1-D vertical BilateralLock1D on PointLinePort.normal for statically determinate 2-support beam!
    SM.PointLinePort pL(animate = false), pR(animate = false);
    SM.BilateralLock1D lockL(lockStart = true, maxForce = 5.0);
    SM.BilateralLock1D lockR(lockStart = true, maxForce = 5.0);
  equation
    connect(gL.frame, pL.line); connect(beam.frame_a, endL.frame_a); connect(endL.frame_b, pL.point);
    connect(gR.frame, pR.line); connect(beam.frame_a, endR.frame_a); connect(endR.frame_b, pR.point);
    connect(pL.normal, lockL.flange); connect(pR.normal, lockR.flange);
    connect(beam.frame_a, load.frame_b);
    load.force = {0.0, -20.0 * time, 0.0}; // each latch sees 10*t -> both cross 5.0 N simultaneously at t = 0.50 s!
  end SimultaneousDualTrip;
end ReleaseProbes;
'''
    with tempfile.TemporaryDirectory(prefix="bc_s6_") as tmp:
        td = Path(tmp)

        # 6a: Break while engage==true (both allowRecap=false and allowRecap=true!)
        for recap in (False, True):
            code = rel_mo.replace("parameter Boolean allowRecap = false", f"parameter Boolean allowRecap = {'true' if recap else 'false'}")
            exe = build_exe(td, code, "ReleaseProbes.BreakWhileEngaged", f"s6a_{int(recap)}", stop_time=0.8, intervals=400)
            mat, _, _ = run_exe(td, exe)
            res = OmcResult(mat)
            try:
                assert int(round(res.trajectory("latch.nLocks")[-1])) == 1
                assert int(round(res.trajectory("latch.nReleases")[-1])) == 1
                assert int(round(res.trajectory("latch.releaseReason")[-1])) == 2  # maxForce!
                t_rel = float(res.trajectory("latch.tRelease")[-1])
                assert 0.20 < t_rel < 0.35  # 9.81 + 20*t = 15 => t ≈ 0.2595 s!
                assert float(res.trajectory("blk.r[2]")[-1]) < -0.5  # fell freely after release!
            finally:
                res.close()
        print("  [PASS] 6a BreakWhileEngaged (allowRecapture=false & true): 1 lock, 1 release (reason=2), 0 same-timestamp reacquisition")

        # 6b: Hysteretic recapture after genuine engage clearance
        exe_hr = build_exe(td, rel_mo, "ReleaseProbes.HystereticRecapture", "s6b", stop_time=1.0, intervals=500)
        mat_hr, _, _ = run_exe(td, exe_hr)
        res_hr = OmcResult(mat_hr)
        try:
            assert int(round(res_hr.trajectory("latch.nLocks")[-1])) == 2
            assert int(round(res_hr.trajectory("latch.nReleases")[-1])) == 1
            assert int(round(res_hr.trajectory("latch.mode")[-1])) == 1
        finally:
            res_hr.close()
        print("  [PASS] 6b HystereticRecapture: cleanly re-armed after engage cleared & captured a 2nd time (nLocks=2, nReleases=1)")

        # 6c: Pure-couple maxTorque breakaway (Fmag == 0)
        exe_pc = build_exe(td, rel_mo, "ReleaseProbes.PureCoupleBreakaway", "s6c", stop_time=0.8, intervals=400)
        mat_pc, _, _ = run_exe(td, exe_pc)
        res_pc = OmcResult(mat_pc)
        try:
            assert np.max(res_pc.trajectory("weld.Fmag")) < 1e-12
            t_rel = float(res_pc.trajectory("weld.tRelease")[-1])
            assert abs(t_rel - 0.40) < 1e-4
            assert int(round(res_pc.trajectory("weld.releaseReason")[-1])) == 3  # maxTorque!
            post = res_pc.trajectory("time") > 0.41
            assert np.max(np.abs(res_pc.trajectory("weld.tauWeld")[post])) < 1e-12
            assert float(res_pc.trajectory("rotor.w")[-1]) > 5.0  # accelerated freely after breakaway!
        finally:
            res_pc.close()
        print(f"  [PASS] 6c PureCoupleBreakaway: Fmag=0, broke at t={t_rel:.5f} s (exact 0.40 s, reason=3 maxTorque)")

        # 6d: Simultaneous symmetric dual-latch trip
        exe_dt = build_exe(td, rel_mo, "ReleaseProbes.SimultaneousDualTrip", "s6d", stop_time=0.8, intervals=400)
        mat_dt, _, _ = run_exe(td, exe_dt)
        res_dt = OmcResult(mat_dt)
        try:
            tL = float(res_dt.trajectory("lockL.tRelease")[-1])
            tR = float(res_dt.trajectory("lockR.tRelease")[-1])
            assert abs(tL - 0.50) < 1e-4 and abs(tR - 0.50) < 1e-4 and abs(tL - tR) < 1e-8
            assert int(round(res_dt.trajectory("lockL.nReleases")[-1])) == 1
            assert int(round(res_dt.trajectory("lockR.nReleases")[-1])) == 1
            assert np.max(np.abs(res_dt.trajectory("beam.phi"))) < 1e-10  # symmetric free fall!
            assert float(res_dt.trajectory("beam.r[2]")[-1]) < -0.2
        finally:
            res_dt.close()
        print(f"  [PASS] 6d SimultaneousDualTrip: both latches tripped at t=({tL:.5f},{tR:.5f}) s (exact 0.50 s), symmetric free fall")


def main() -> None:
    suite_1_swinging_hinged_rod()
    suite_2_simultaneous_and_broad_activation()
    suite_3_fail_closed_guards()
    suite_4_closed_loop_and_rank()
    suite_5_overlapping_elastic_rebound()
    suite_6_release_and_breakaway()
    print("\nALL 6 BILATERAL-CAPTURE QUALIFICATION SUITES PASSED.")


if __name__ == "__main__":
    main()
