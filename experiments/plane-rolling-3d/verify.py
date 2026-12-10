"""Self-cleaning native OMC 1.28-dev qualification suite for plane-first exact 3-D rolling.

Qualifies Sollab.Mechanics.SpherePlaneRollingPort and Sollab.Examples.SphereOnTurntableRolling
while verifying that SphereSurfacePort.mo, Plane3D.mo, UnilateralStop1D.mo, CompliantStop1D.mo,
and GuideFriction.mo remain unmodified:

  Suite 1 — Analytic rolling (default MB.Parts.Body):
    - 1a: Stationary inclined plane (theta = 30 deg), solid (k_I = 2/5) and hollow (k_I = 2/3)
          spheres: signed acceleration, signed tangential reaction, exact requiredMu, gap, slip.
    - 1b: Canonical 180 s driven turntable (Sollab.Examples.SphereOnTurntableRolling, animate=false,
          nonzero initialNormalSpin): world orbit AND signed world force vector Ft_0 vs analytic
          solution, constant normal spin, zero creep pumping, max gap/slip.

  Suite 2 — Moving frames & coupled reaction:
    - 2a: Tilted precessing plane (3-D rotating plane normal): independent world-frame
          reconstruction of both material velocities at P and verification of exact power identity
          P_sphere + P_plane == N*der(gap) + ft1*u1 + ft2*u2.
    - 2b: Two asymmetrically placed spheres on one free-recoil turntable (sphere 2 has offset COM
          r_CM != 0 and unequal principal inertias I_11 != I_22 != I_33): exact total mechanical
          energy (including offset-COM potential energy) and axial angular momentum L_z conservation.

  Suite 3 — Force guards & diagnostic modes:
    - 3a: Accelerating plank: exact threshold slip time (default), stopOnSlip=false continuation
          with persistent first-crossing latch/timestamp, checkTraction=false ideal unlimited-traction
          mode, and mu=0 immediate threshold slip.
    - 3b: Dropping elevator: exact threshold lift-off time with mu=2.0 > 1 confirming
          contactLost=true and slipTriggered=false (no false slip on vertical separation),
          requiredMuValid=false for N <= NTol, and stopOnContactLoss=false continuation.
    - 3c: Zero-load (g = 0) rolling: zero tangential demand succeeds with requiredMuValid=false;
          nonzero tangential demand fails closed at t=0 (checkTraction=true) and succeeds with
          checkTraction=false.

  Suite 4 — Skew/flipped geometry, localized exits, t=0 refusals & helpers:
    - 4a: Constant-velocity crossing on shifted, scaled, skew Plane3D.Spec basis with side=-1
          at coarse output interval (dt = 0.05 s): rectangular edge exit (verifying perpendicular
          patchTol mapping duTol/dvTol), circular edge exit, and timed external regionValid exit.
    - 4b: Parameterized t=0 fail-closed refusals for all 7 init violations (gap, normalSpeed,
          slipSpeed, rect patch, circular patch, tensile N, excess initial traction).
    - 4c: Helper round-trip (compatibleSpin / compatibleCenterVelocity) with non-unit normal and
          nonzero spinNormal, plus fail-closed refusals (normal-velocity mismatch, R<=0, zero normal).

Runs strictly inside tempfile.TemporaryDirectory() with redirected TEMP/TMP (0 bytes left on disk).
"""
from __future__ import annotations

import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np

REPO = Path(__file__).resolve().parents[2]
WORKSPACE = REPO.parent
SOLLAB_PKG = REPO / "Sollab" / "package.mo"
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(WORKSPACE / "shared"))

import native_toolchain as nt  # noqa: E402
from sollab_scene_core import OmcResult  # noqa: E402

OMC = nt.OM / "bin" / "omc.exe"
G_STD = 9.80665

UNTOUCHED_FILES = [
    REPO / "Sollab" / "Mechanics" / "SphereSurfacePort.mo",
    REPO / "Sollab" / "Mechanics" / "Geometry" / "Plane3D.mo",
    REPO / "Sollab" / "Mechanics" / "UnilateralStop1D.mo",
    REPO / "Sollab" / "Mechanics" / "CompliantStop1D.mo",
    REPO / "Sollab" / "Mechanics" / "GuideFriction.mo",
]


def _omc_env(td: Path) -> dict[str, str]:
    env = nt.environment()
    env["TEMP"] = str(td)
    env["TMP"] = str(td)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def build_exe(
    td: Path,
    mo_source: str | None,
    model_name: str,
    prefix: str,
    *,
    stop_time: float = 1.0,
    intervals: int = 200,
    tolerance: float = 1e-10,
) -> Path:
    bdir = td / f"build_{prefix}"
    bdir.mkdir(parents=True, exist_ok=True)
    load_extra = ""
    if mo_source is not None:
        mfile = bdir / f"{prefix}.mo"
        mfile.write_text(mo_source, encoding="utf-8")
        load_extra = f'loadFile("{mfile.as_posix()}");\n'

    mos = bdir / "build.mos"
    mos.write_text(
        f'loadModel(Modelica, {{"4.1.0"}});\n'
        f'loadFile("{SOLLAB_PKG.as_posix()}");\n'
        f"{load_extra}"
        f'res := buildModel({model_name}, stopTime={stop_time}, '
        f'numberOfIntervals={intervals}, tolerance={tolerance}, '
        f'fileNamePrefix="{prefix}", outputFormat="mat");\n'
        f'err := getErrorString();\n'
        f'print("BUILD_RES=" + String(size(res, 1)) + "\\n");\n'
        f'print("ERR=" + err + "\\n");\n',
        encoding="utf-8",
    )
    p = subprocess.run(
        [str(OMC), str(mos)],
        cwd=str(bdir),
        env=_omc_env(td),
        capture_output=True,
        text=True,
        timeout=180,
    )
    exe = bdir / f"{prefix}.exe"
    if not exe.exists():
        raise RuntimeError(f"buildModel failed for {model_name}:\n{p.stdout}\n{p.stderr}")
    return exe


def run_exe(
    td: Path,
    exe: Path,
    *,
    tag: str,
    overrides: dict[str, float | int | str] | None = None,
    stop_time: float,
    step_size: float,
    tolerance: float = 1e-10,
    allow_fail: bool = False,
) -> tuple[Path, int, str]:
    rdir = td / f"run_{tag}"
    rdir.mkdir(parents=True, exist_ok=True)
    mat = rdir / f"{tag}.mat"
    cmd = [
        str(exe),
        f"-stopTime={stop_time:.16g}",
        f"-stepSize={step_size:.16g}",
        f"-tolerance={tolerance:.16g}",
        f"-r={mat}",
        "-outputFormat=mat",
    ]
    if overrides:
        ov_parts = []
        for k, v in overrides.items():
            if isinstance(v, bool):
                ov_parts.append(f"{k}={'true' if v else 'false'}")
            elif isinstance(v, float):
                ov_parts.append(f"{k}={v:.16g}")
            else:
                ov_parts.append(f"{k}={v}")
        cmd.append("-override=" + ",".join(ov_parts))
    p = subprocess.run(
        cmd,
        cwd=str(exe.parent),
        env=_omc_env(td),
        capture_output=True,
        text=True,
        timeout=120,
    )
    out = (p.stdout or "") + "\n" + (p.stderr or "")
    if not allow_fail:
        if p.returncode != 0 or not mat.exists():
            raise RuntimeError(f"run {tag} failed (rc={p.returncode}):\n{out}")
        if "it is not possible to override" in out.lower():
            raise RuntimeError(f"run {tag} had ignored OMC parameter override:\n{out}")
    return mat, p.returncode, out


def _check_untouched_components() -> None:
    for fpath in UNTOUCHED_FILES:
        res = subprocess.run(
            ["git", "-C", str(REPO), "diff", "main", "--", str(fpath)],
            capture_output=True,
            text=True,
            check=True,
        )
        assert res.stdout.strip() == "", f"File must remain unmodified vs main: {fpath}"


# =============================================================================
# SUITE 1: Analytic Rolling (Stationary Incline + 180 s Driven Turntable)
# =============================================================================

INCLINE_MO = """
model StationaryInclineRoll
  import MB = Modelica.Mechanics.MultiBody;
  import Plane = Sollab.Mechanics.Geometry.Plane3D;
  import Roll = Sollab.Mechanics.SpherePlaneRollingPort;

  parameter Real theta = Modelica.Constants.pi / 6.0;
  parameter Real R = 0.10;
  parameter Real m = 1.2;
  parameter Real kI = 0.4 "Inertia factor I/(m*R^2): 0.4 solid, 2/3 hollow";
  parameter Real g = 9.80665;
  parameter Real mu = 0.50;

  inner MB.World world(n = {0, 0, -1}, g = g, animateWorld = false, animateGravity = false);
  // Rotate +x downward by theta about +y: e1_0 = (cos t, 0, -sin t), n_0 = (sin t, 0, cos t)
  MB.Parts.FixedRotation ramp(
    rotationType = MB.Types.RotationTypes.RotationAxis,
    n = {0, 1, 0},
    angle = theta * 180.0 / Modelica.Constants.pi,
    animation = false);
  MB.Parts.Body sphere(
    m = m,
    I_11 = kI*m*R^2, I_22 = kI*m*R^2, I_33 = kI*m*R^2,
    r_0(start = {R*sin(theta), 0.0, R*cos(theta)}, each fixed = true),
    v_0(start = {0.0, 0.0, 0.0}, each fixed = true),
    angles_fixed = true, w_0_fixed = true, animation = false);
  Roll port(
    spec = Plane.Spec(uMin = -20.0, uMax = 20.0, vMin = -5.0, vMax = 5.0),
    R = R, mu = mu);

  Real aDown = der(sphere.v_0)*{cos(theta), 0.0, -sin(theta)};
equation
  connect(world.frame_b, ramp.frame_a);
  connect(ramp.frame_b, port.surface);
  connect(sphere.frame_a, port.sphere);
end StationaryInclineRoll;
"""


def run_suite_1(td: Path) -> None:
    print("\n=== SUITE 1: Analytic Rolling (Stationary Incline + 180 s Driven Turntable) ===")
    exe_inc = build_exe(td, INCLINE_MO, "StationaryInclineRoll", "s1_inc", stop_time=1.0, intervals=200, tolerance=1e-10)
    theta = math.pi / 6.0
    m = 1.2
    for label, kI in [("solid (kI=2/5)", 0.4), ("hollow (kI=2/3)", 2.0 / 3.0)]:
        mat, _, _ = run_exe(td, exe_inc, tag=f"inc_{kI:.3f}", overrides={"kI": kI}, stop_time=1.0, step_size=0.005, tolerance=1e-10)
        res = OmcResult(mat)
        try:
            t = res.trajectory("time")
            u = res.trajectory("port.u")
            a_down = res.trajectory("aDown")
            ft1 = res.trajectory("port.ft1")
            ft2 = res.trajectory("port.ft2")
            n_val = res.trajectory("port.N")
            req_mu = res.trajectory("port.requiredMu")
            gap = res.trajectory("port.gap")
            slip = res.trajectory("port.slipSpeed")

            a_exact = G_STD * math.sin(theta) / (1.0 + kI)
            ft1_exact = -m * G_STD * math.sin(theta) * (kI / (1.0 + kI))  # upslope (-t1_s)
            n_exact = m * G_STD * math.cos(theta)
            mu_exact = (kI / (1.0 + kI)) * math.tan(theta)
            u_exact = 0.5 * a_exact * t * t

            err_u = float(np.max(np.abs(u - u_exact)))
            err_a = float(np.max(np.abs(a_down - a_exact)))
            err_ft1 = float(np.max(np.abs(ft1 - ft1_exact)))
            err_ft2 = float(np.max(np.abs(ft2)))
            err_n = float(np.max(np.abs(n_val - n_exact)))
            err_mu = float(np.max(np.abs(req_mu - mu_exact)))
            max_gap = float(np.max(np.abs(gap)))
            max_slip = float(np.max(slip))

            assert err_u < 1e-9, f"{label} err_u={err_u}"
            assert err_a < 1e-8, f"{label} err_a={err_a}"
            assert err_ft1 < 1e-8 and err_ft2 < 1e-10, f"{label} ft err={err_ft1},{err_ft2}"
            assert err_n < 1e-8 and err_mu < 1e-8, f"{label} N/mu err={err_n},{err_mu}"
            assert max_gap < 1e-12 and max_slip < 1e-12, f"{label} gap={max_gap}, slip={max_slip}"
            assert float(res.trajectory("port.contactLost")[-1]) < 0.5
            assert float(res.trajectory("port.slipTriggered")[-1]) < 0.5
            assert float(res.trajectory("port.exitedSurface")[-1]) < 0.5
            print(
                f"  [1a] Incline {label:16s} PASS: a={a_exact:.5f} (err={err_a:.2e}), "
                f"ft1={ft1_exact:+.5f} (err={err_ft1:.2e}), reqMu={mu_exact:.5f}, slip={max_slip:.2e}"
            )
        finally:
            res.close()

    # 1b. Canonical 180 s driven turntable example (headless wrapper with animate=false bound before translation)
    tt_headless_mo = """
model TurntableHeadless180
  extends Sollab.Examples.SphereOnTurntableRolling(animate = false);
end TurntableHeadless180;
"""
    exe_tt = build_exe(
        td, tt_headless_mo, "TurntableHeadless180", "s1_tt",
        stop_time=180.0, intervals=900, tolerance=1e-10,
    )
    t0 = time.perf_counter()
    mat_tt, _, _ = run_exe(
        td, exe_tt, tag="tt_180s",
        overrides={"initialNormalSpin": 2.5},
        stop_time=180.0, step_size=0.2, tolerance=1e-10,
    )
    dt_sim = time.perf_counter() - t0
    res = OmcResult(mat_tt)
    try:
        t = res.trajectory("time")
        assert abs(float(t[-1]) - 180.0) < 1e-9, f"turntable stopped early at {t[-1]}"
        orb_err = float(np.max(res.trajectory("orbitError")))
        f_err = float(np.max(res.trajectory("forceError")))
        max_gap = float(np.max(np.abs(res.trajectory("contact.gap"))))
        max_slip = float(np.max(res.trajectory("contact.slipSpeed")))
        wz = res.trajectory("wSphere_0[3]")
        wz_err = float(np.max(np.abs(wz - 2.5)))
        n_err = float(np.max(np.abs(res.trajectory("contact.N") - 0.45 * G_STD)))

        assert orb_err < 1e-5, f"180 s orbit error {orb_err}"
        assert f_err < 1e-6, f"180 s signed world force vector error {f_err}"
        assert wz_err < 1e-4, f"180 s normal spin drift {wz_err}"
        assert max_gap < 1e-11 and max_slip < 1e-7, f"gap={max_gap}, slip={max_slip}"
        assert n_err < 1e-8, f"normal force error {n_err}"
        assert float(res.trajectory("contact.contactLost")[-1]) < 0.5
        assert float(res.trajectory("contact.slipTriggered")[-1]) < 0.5
        assert float(res.trajectory("contact.exitedSurface")[-1]) < 0.5
        print(
            f"  [1b] 180 s Canonical Turntable (animate=false) PASS ({dt_sim:.2f}s): max orbitErr={orb_err:.2e} m, "
            f"max signed |dFt_0|={f_err:.2e} N, max |dwz|={wz_err:.2e}, max slip={max_slip:.2e} m/s"
        )
    finally:
        res.close()

    # 1c. Small valid turnRate = 7e-12 rad/s cancellation-free analytical orbit reference check
    mat_sm, _, _ = run_exe(
        td, exe_tt, tag="tt_small_omega",
        overrides={"turnRate": 7e-12},
        stop_time=1.0, step_size=0.1, tolerance=1e-10,
    )
    res = OmcResult(mat_sm)
    try:
        x_ex0 = float(res.trajectory("xExact")[0])
        orb_err_sm = float(np.max(res.trajectory("orbitError")))
        assert abs(x_ex0 - 0.58) < 1e-15, f"small-turnRate xExact(0) cancellation: {x_ex0}"
        assert orb_err_sm < 1e-11, f"small-turnRate orbitError={orb_err_sm}"
        print(f"  [1c] Small turnRate=7e-12 rad/s Reference PASS: xExact(0)={x_ex0:.16f}, max orbitErr={orb_err_sm:.2e} m")
    finally:
        res.close()


# =============================================================================
# SUITE 2: Moving Frames & Coupled Reaction (Precessing Plane + 2-Sphere Recoil)
# =============================================================================

PRECESSING_MO = """
model PrecessingTiltedPlaneRoll
  import MB = Modelica.Mechanics.MultiBody;
  import Frames = Modelica.Mechanics.MultiBody.Frames;
  import Plane = Sollab.Mechanics.Geometry.Plane3D;
  import Roll = Sollab.Mechanics.SpherePlaneRollingPort;

  parameter Real alpha = 0.15;
  parameter Real Omega = 2.0;
  parameter Real r0 = 0.40;
  parameter Real R = 0.10;
  parameter Real m = 0.50;
  parameter Real g = 9.80665;

  inner MB.World world(n = {0, 0, -1}, g = g, animateWorld = false, animateGravity = false);
  MB.Joints.Revolute spin(n = {0, 0, 1}, useAxisFlange = true, animation = false, phi(start = 0.0, fixed = true));
  Modelica.Mechanics.Rotational.Sources.Speed motor(exact = true);
  Modelica.Blocks.Sources.Constant spd(k = Omega);
  MB.Parts.FixedRotation tilt(
    rotationType = MB.Types.RotationTypes.RotationAxis,
    n = {1, 0, 0},
    angle = alpha * 180.0 / Modelica.Constants.pi,
    animation = false);
  // At t=0: surface frame z-axis (normal) in world is (0, -sin(alpha), cos(alpha)).
  // Place sphere center at {r0, -R*sin(alpha), R*cos(alpha)} co-rotating instantaneously with Omega*k.
  MB.Parts.Body sphere(
    m = m, I_11 = 0.4*m*R^2, I_22 = 0.4*m*R^2, I_33 = 0.4*m*R^2,
    r_0(start = {r0, -R*sin(alpha), R*cos(alpha)}, each fixed = true),
    v_0(start = {Omega*R*sin(alpha), Omega*r0, 0.0}, each fixed = true),
    angles_fixed = true, w_0_start = {0.0, 0.0, Omega}, w_0_fixed = true, animation = false);
  Roll port(
    spec = Plane.Spec(uMin = -5.0, uMax = 5.0, vMin = -5.0, vMax = 5.0),
    R = R, mu = 0.80);

  // Expose raw world states and wrenches for independent world-frame kinematic & power checks
  Real nWorld[3] = Frames.resolve1(tilt.frame_b.R, {0.0, 0.0, 1.0});
  Real wSph_0[3] = Frames.angularVelocity1(sphere.frame_a.R);
  Real wSurf_0[3] = Frames.angularVelocity1(tilt.frame_b.R);
  Real rSurf_0[3] = tilt.frame_b.r_0;
  Real vSurf_0[3] = der(tilt.frame_b.r_0);
  // Power delivered TO sphere and TO plane by the port connectors (Modelica flow is into component -> -f, -t on bodies)
  Real F_sph_0[3] = Frames.resolve1(sphere.frame_a.R, -port.sphere.f);
  Real T_sph_0[3] = Frames.resolve1(sphere.frame_a.R, -port.sphere.t);
  Real F_pln_0[3] = Frames.resolve1(tilt.frame_b.R, -port.surface.f);
  Real T_pln_0[3] = Frames.resolve1(tilt.frame_b.R, -port.surface.t);
  Real P_sphere = F_sph_0*sphere.v_0 + T_sph_0*wSph_0;
  Real P_plane = F_pln_0*vSurf_0 + T_pln_0*wSurf_0;
  Real P_port_sum = P_sphere + P_plane;
  Real P_kin_rhs = port.N*port.normalSpeed + port.ft1*port.u1 + port.ft2*port.u2;
equation
  connect(world.frame_b, spin.frame_a);
  connect(spd.y, motor.w_ref);
  connect(motor.flange, spin.axis);
  connect(spin.frame_b, tilt.frame_a);
  connect(tilt.frame_b, port.surface);
  connect(sphere.frame_a, port.sphere);
end PrecessingTiltedPlaneRoll;
"""

TWO_SPHERE_RECOIL_MO = """
model TwoSphereFreeRecoilTurntable
  import MB = Modelica.Mechanics.MultiBody;
  import Frames = Modelica.Mechanics.MultiBody.Frames;
  import Plane = Sollab.Mechanics.Geometry.Plane3D;
  import Roll = Sollab.Mechanics.SpherePlaneRollingPort;

  parameter Real Omega0 = 1.6;
  parameter Real It = 1.5;
  parameter Real R1 = 0.12, m1 = 0.45;
  parameter Real R2 = 0.10, m2 = 0.65;
  parameter Real g = 9.80665;
  // Asymmetric initial placements and velocities
  parameter Real r1_0[3] = {0.55, 0.0, R1};
  parameter Real v1_0[3] = {0.10, 0.45, 0.0};
  parameter Real r2_0[3] = {-0.35, 0.40, R2};
  parameter Real v2_0[3] = {-0.25, -0.20, 0.0};
  // Sphere 2 has offset COM and unequal principal inertias (body-agnostic generality test)
  parameter Real rCM2[3] = {0.008, -0.006, 0.010};
  parameter Real I2_11 = 0.0022, I2_22 = 0.0031, I2_33 = 0.0027;

  final parameter Real w1_0[3] = Roll.compatibleSpin(
    v1_0, {-Omega0*r1_0[2], Omega0*r1_0[1], 0.0}, {0, 0, 1}, R1, 1.2);
  final parameter Real w2_0[3] = Roll.compatibleSpin(
    v2_0, {-Omega0*r2_0[2], Omega0*r2_0[1], 0.0}, {0, 0, 1}, R2, -0.8);

  inner MB.World world(n = {0, 0, -1}, g = g, animateWorld = false, animateGravity = false);
  MB.Joints.Revolute bearing(
    n = {0, 0, 1}, animation = false,
    phi(start = 0.0, fixed = true), w(start = Omega0, fixed = true),
    stateSelect = StateSelect.always);
  MB.Parts.Body table(m = 2.0, I_11 = 0.5*It, I_22 = 0.5*It, I_33 = It, animation = false);

  MB.Parts.Body s1(
    m = m1, I_11 = 0.4*m1*R1^2, I_22 = 0.4*m1*R1^2, I_33 = 0.4*m1*R1^2,
    r_0(start = r1_0, each fixed = true), v_0(start = v1_0, each fixed = true),
    angles_fixed = true, w_0_start = w1_0, w_0_fixed = true, animation = false);

  MB.Parts.Body s2(
    m = m2, r_CM = rCM2,
    I_11 = I2_11, I_22 = I2_22, I_33 = I2_33,
    r_0(start = r2_0, each fixed = true), v_0(start = v2_0, each fixed = true),
    angles_fixed = true, w_0_start = w2_0, w_0_fixed = true, animation = false);

  Roll p1(spec = Plane.Spec(uMin = -5.0, uMax = 5.0, vMin = -5.0, vMax = 5.0), R = R1, mu = 0.90);
  Roll p2(spec = Plane.Spec(uMin = -5.0, uMax = 5.0, vMin = -5.0, vMax = 5.0), R = R2, mu = 0.90);

  // Exact total mechanical energy & axial angular momentum (including offset COM + unequal inertias of s2!)
  Real w1_a[3] = Frames.angularVelocity2(s1.frame_a.R);
  Real w1_world[3] = Frames.angularVelocity1(s1.frame_a.R);
  Real w2_a[3] = Frames.angularVelocity2(s2.frame_a.R);
  Real w2_world[3] = Frames.angularVelocity1(s2.frame_a.R);
  Real rCM2_off_0[3] = Frames.resolve1(s2.frame_a.R, rCM2);
  Real rCM2_0[3] = s2.r_0 + rCM2_off_0;
  Real vCM2_0[3] = s2.v_0 + cross(w2_world, rCM2_off_0);
  Real H2_a[3] = {I2_11*w2_a[1], I2_22*w2_a[2], I2_33*w2_a[3]};
  Real H2_0[3] = Frames.resolve1(s2.frame_a.R, H2_a);

  Real E_tot = 0.5*It*bearing.w^2
             + 0.5*m1*(s1.v_0*s1.v_0) + 0.5*(0.4*m1*R1^2)*(w1_a*w1_a) + m1*g*s1.r_0[3]
             + 0.5*m2*(vCM2_0*vCM2_0) + 0.5*(w2_a*H2_a) + m2*g*rCM2_0[3];
  Real Lz_tot = It*bearing.w
              + m1*(s1.r_0[1]*s1.v_0[2] - s1.r_0[2]*s1.v_0[1]) + (0.4*m1*R1^2)*w1_world[3]
              + m2*(rCM2_0[1]*vCM2_0[2] - rCM2_0[2]*vCM2_0[1]) + H2_0[3];
equation
  connect(world.frame_b, bearing.frame_a);
  connect(bearing.frame_b, table.frame_a);
  connect(bearing.frame_b, p1.surface);
  connect(bearing.frame_b, p2.surface);
  connect(s1.frame_a, p1.sphere);
  connect(s2.frame_a, p2.sphere);
end TwoSphereFreeRecoilTurntable;
"""


def run_suite_2(td: Path) -> None:
    print("\n=== SUITE 2: Moving Frames & Coupled Reaction (Precessing Plane + 2-Sphere Recoil) ===")
    # 2a. Precessing tilted plane with independent world-frame velocity & power verification
    exe_prec = build_exe(td, PRECESSING_MO, "PrecessingTiltedPlaneRoll", "s2_prec", stop_time=4.0, intervals=400, tolerance=1e-10)
    mat_p, _, _ = run_exe(td, exe_prec, tag="prec", stop_time=4.0, step_size=0.01, tolerance=1e-10)
    res = OmcResult(mat_p)
    try:
        t = res.trajectory("time")
        assert abs(float(t[-1]) - 4.0) < 1e-9
        R = 0.10
        r_sph = np.column_stack([res.trajectory(f"sphere.r_0[{i}]") for i in (1, 2, 3)])
        v_sph = np.column_stack([res.trajectory(f"sphere.v_0[{i}]") for i in (1, 2, 3)])
        w_sph = np.column_stack([res.trajectory(f"wSph_0[{i}]") for i in (1, 2, 3)])
        r_surf = np.column_stack([res.trajectory(f"rSurf_0[{i}]") for i in (1, 2, 3)])
        v_surf = np.column_stack([res.trajectory(f"vSurf_0[{i}]") for i in (1, 2, 3)])
        w_surf = np.column_stack([res.trajectory(f"wSurf_0[{i}]") for i in (1, 2, 3)])
        n_w = np.column_stack([res.trajectory(f"nWorld[{i}]") for i in (1, 2, 3)])

        # Verify plane normal actually precessed substantially in world frame
        assert float(np.max(np.abs(n_w[:, 0]))) > 0.14, "plane normal did not precess"

        # Independent world-frame reconstruction of material point velocities at P
        r_B = -R * n_w
        r_P = (r_sph - r_surf) + r_B
        vP_sph_indep = v_sph + np.cross(w_sph, r_B)
        vP_surf_indep = v_surf + np.cross(w_surf, r_P)
        vRel_indep = vP_sph_indep - vP_surf_indep
        vRel_norm = np.linalg.norm(vRel_indep, axis=1)
        vRel_dot_n = np.sum(vRel_indep * n_w, axis=1)

        max_vrel_indep = float(np.max(vRel_norm))
        max_ndot_err = float(np.max(np.abs(vRel_dot_n - res.trajectory("port.normalSpeed"))))
        max_pow_err = float(np.max(np.abs(res.trajectory("P_port_sum") - res.trajectory("P_kin_rhs"))))
        max_gap = float(np.max(np.abs(res.trajectory("port.gap"))))
        max_slip = float(np.max(res.trajectory("port.slipSpeed")))

        assert max_vrel_indep < 1e-7, f"independent world vRel={max_vrel_indep}"
        assert max_ndot_err < 1e-10, f"vRel.n vs normalSpeed err={max_ndot_err}"
        assert max_pow_err < 1e-9, f"power identity residual={max_pow_err}"
        assert max_gap < 1e-11 and max_slip < 1e-7
        print(
            f"  [2a] Precessing 3-D Plane PASS: indep max |vRel_0|={max_vrel_indep:.2e} m/s, "
            f"max |vRel.n - der(g)|={max_ndot_err:.2e}, max power-identity err={max_pow_err:.2e} W"
        )
    finally:
        res.close()

    # 2b. Two asymmetric spheres (one with offset COM + unequal inertias) on one free-recoil turntable
    exe_rec = build_exe(td, TWO_SPHERE_RECOIL_MO, "TwoSphereFreeRecoilTurntable", "s2_rec", stop_time=5.0, intervals=250, tolerance=1e-10)
    mat_r, _, _ = run_exe(td, exe_rec, tag="recoil2", stop_time=5.0, step_size=0.02, tolerance=1e-10)
    res = OmcResult(mat_r)
    try:
        t = res.trajectory("time")
        assert abs(float(t[-1]) - 5.0) < 1e-9
        E = res.trajectory("E_tot")
        Lz = res.trajectory("Lz_tot")
        w_tab = res.trajectory("bearing.w")
        dE = float(np.max(np.abs(E - E[0])))
        dLz = float(np.max(np.abs(Lz - Lz[0])))
        dw_tab = float(np.max(np.abs(w_tab - w_tab[0])))
        max_gap = max(float(np.max(np.abs(res.trajectory("p1.gap")))), float(np.max(np.abs(res.trajectory("p2.gap")))))
        max_slip = max(float(np.max(res.trajectory("p1.slipSpeed"))), float(np.max(res.trajectory("p2.slipSpeed"))))

        n2 = res.trajectory("p2.N")
        assert float(np.max(n2) - np.min(n2)) > 0.5, "expected eccentric COM to modulate p2.N"
        assert dw_tab > 0.02, f"turntable barely recoiled: dw={dw_tab}"
        assert dE < 1e-6, f"2-sphere recoil energy drift dE={dE}"
        assert dLz < 1e-7, f"2-sphere recoil Lz drift dLz={dLz}"
        assert max_gap < 1e-10 and max_slip < 1e-8
        print(
            f"  [2b] 2-Sphere (Offset-COM + Asymmetric-I) Free-Recoil Turntable PASS: "
            f"dE={dE:.2e} J, dLz={dLz:.2e} N.m.s, table recoil dw={dw_tab:.4f} rad/s, max slip={max_slip:.2e}"
        )
    finally:
        res.close()


# =============================================================================
# SUITE 3: Force Guards (Traction Limit, Unlimited Mode, mu=0, Lift-Off, Zero-Load)
# =============================================================================

PLANK_GUARD_MO = """
model AcceleratingPlankGuard
  import MB = Modelica.Mechanics.MultiBody;
  import Plane = Sollab.Mechanics.Geometry.Plane3D;
  import Roll = Sollab.Mechanics.SpherePlaneRollingPort;

  parameter Real R = 0.10, m = 1.0, g = 9.80665;
  parameter Real mu = 0.20, kJerk = 5.0;
  parameter Real FtTol = 1e-3;
  parameter Boolean checkTraction = true annotation(Evaluate = false);
  parameter Boolean stopOnSlip = true annotation(Evaluate = false);

  inner MB.World world(n = {0, 0, -1}, g = g, animateWorld = false, animateGravity = false);
  MB.Joints.Prismatic slide(n = {1, 0, 0}, useAxisFlange = true, animation = false);
  Modelica.Mechanics.Translational.Sources.Position drive(exact = true);
  Modelica.Blocks.Sources.RealExpression xCmd(y = (kJerk / 6.0) * time^3);
  MB.Parts.Body sphere(
    m = m, I_11 = 0.4*m*R^2, I_22 = 0.4*m*R^2, I_33 = 0.4*m*R^2,
    r_0(start = {0.0, 0.0, R}, each fixed = true),
    v_0(start = {0.0, 0.0, 0.0}, each fixed = true),
    angles_fixed = true, w_0_fixed = true, animation = false);
  Roll port(
    spec = Plane.Spec(uMin = -50.0, uMax = 50.0, vMin = -5.0, vMax = 5.0),
    R = R, mu = mu, checkTraction = checkTraction, stopOnSlip = stopOnSlip, FtTol = FtTol);
equation
  connect(world.frame_b, slide.frame_a);
  connect(xCmd.y, drive.s_ref);
  connect(drive.flange, slide.axis);
  connect(slide.frame_b, port.surface);
  connect(sphere.frame_a, port.sphere);
end AcceleratingPlankGuard;
"""

ELEVATOR_GUARD_MO = """
model DroppingElevatorGuard
  import MB = Modelica.Mechanics.MultiBody;
  import Plane = Sollab.Mechanics.Geometry.Plane3D;
  import Roll = Sollab.Mechanics.SpherePlaneRollingPort;

  parameter Real R = 0.10, m = 1.0, g = 9.80665;
  parameter Real mu = 2.0, kDrop = 10.0;
  parameter Real NTol = 1e-3;
  parameter Boolean stopOnContactLoss = true annotation(Evaluate = false);

  inner MB.World world(n = {0, 0, -1}, g = g, animateWorld = false, animateGravity = false);
  MB.Joints.Prismatic elev(n = {0, 0, 1}, useAxisFlange = true, animation = false);
  Modelica.Mechanics.Translational.Sources.Position drive(exact = true);
  Modelica.Blocks.Sources.RealExpression zCmd(y = -(kDrop / 6.0) * time^3);
  MB.Parts.Body sphere(
    m = m, I_11 = 0.4*m*R^2, I_22 = 0.4*m*R^2, I_33 = 0.4*m*R^2,
    r_0(start = {0.0, 0.0, R}, each fixed = true),
    v_0(start = {0.0, 0.0, 0.0}, each fixed = true),
    angles_fixed = true, w_0_fixed = true, animation = false);
  Roll port(
    spec = Plane.Spec(uMin = -5.0, uMax = 5.0, vMin = -5.0, vMax = 5.0),
    R = R, mu = mu, stopOnContactLoss = stopOnContactLoss, NTol = NTol);
equation
  connect(world.frame_b, elev.frame_a);
  connect(zCmd.y, drive.s_ref);
  connect(drive.flange, elev.axis);
  connect(elev.frame_b, port.surface);
  connect(sphere.frame_a, port.sphere);
end DroppingElevatorGuard;
"""

ZEROLOAD_MO = """
model ZeroLoadRolling
  import MB = Modelica.Mechanics.MultiBody;
  import Plane = Sollab.Mechanics.Geometry.Plane3D;
  import Roll = Sollab.Mechanics.SpherePlaneRollingPort;

  parameter Real R = 0.10, m = 1.0;
  parameter Real fHoriz = 0.0 annotation(Evaluate = false);
  parameter Boolean checkTraction = true annotation(Evaluate = false);

  inner MB.World world(n = {0, 0, -1}, g = 0.0, animateWorld = false, animateGravity = false);
  MB.Parts.Body sphere(
    m = m, I_11 = 0.4*m*R^2, I_22 = 0.4*m*R^2, I_33 = 0.4*m*R^2,
    r_0(start = {0.0, 0.0, R}, each fixed = true),
    v_0(start = {0.4, 0.0, 0.0}, each fixed = true),
    angles_fixed = true, w_0_start = {0.0, 0.4/R, 0.0}, w_0_fixed = true, animation = false);
  MB.Forces.WorldForce extF(animation = false);
  Modelica.Blocks.Sources.RealExpression fx(y = fHoriz);
  Modelica.Blocks.Sources.Constant f0(k = 0.0);
  Roll port(
    spec = Plane.Spec(uMin = -10.0, uMax = 10.0, vMin = -5.0, vMax = 5.0),
    R = R, mu = 0.5, checkTraction = checkTraction);
equation
  connect(world.frame_b, port.surface);
  connect(sphere.frame_a, port.sphere);
  connect(fx.y, extF.force[1]);
  connect(f0.y, extF.force[2]);
  connect(f0.y, extF.force[3]);
  connect(extF.frame_b, sphere.frame_a);
end ZeroLoadRolling;
"""


def run_suite_3(td: Path) -> None:
    print("\n=== SUITE 3: Force Guards (Traction Limit, Unlimited Mode, mu=0, Lift-Off, Zero-Load) ===")
    exe_p = build_exe(td, PLANK_GUARD_MO, "AcceleratingPlankGuard", "s3_plank", stop_time=2.5, intervals=100, tolerance=1e-10)
    k_jerk = 5.0
    ft_tol = 1e-3

    # 3a-i: Default traction stop at configured FtTol threshold (coarse output dt = 0.05 s)
    t_slip_exact = 3.5 * (0.20 * G_STD + ft_tol) / k_jerk
    mat1, _, out1 = run_exe(td, exe_p, tag="plank_stop", stop_time=2.5, step_size=0.05, tolerance=1e-10)
    res = OmcResult(mat1)
    try:
        t_stop_end = float(res.trajectory("time")[-1])
        t_stop_lat = float(res.trajectory("port.tSlipTriggered")[-1])
        t_stop_err = abs(t_stop_end - t_slip_exact)
        assert t_stop_err < 1e-5, (t_stop_end, t_slip_exact)
        assert abs(t_stop_lat - t_slip_exact) < 1e-5, (t_stop_lat, t_slip_exact)
        assert float(res.trajectory("port.slipTriggered")[-1]) > 0.5
        assert float(res.trajectory("port.contactLost")[-1]) < 0.5
        assert float(res.trajectory("port.exitedSurface")[-1]) < 0.5
        assert "traction exhausted" in out1.lower()
    finally:
        res.close()

    # 3a-ii: stopOnSlip=false continuation (must reach stopTime=2.0 while retaining exact first crossing time)
    mat2, _, _ = run_exe(td, exe_p, tag="plank_cont", overrides={"stopOnSlip": False}, stop_time=2.0, step_size=0.05, tolerance=1e-10)
    res = OmcResult(mat2)
    try:
        t_cont_end = float(res.trajectory("time")[-1])
        t_cont_lat = float(res.trajectory("port.tSlipTriggered")[-1])
        assert abs(t_cont_end - 2.0) < 1e-9, t_cont_end
        assert float(res.trajectory("port.slipTriggered")[-1]) > 0.5
        assert abs(t_cont_lat - t_slip_exact) < 1e-5, (t_cont_lat, t_slip_exact)
        assert float(res.trajectory("port.requiredMu")[-1]) > 0.25
        assert float(np.max(res.trajectory("port.slipSpeed"))) < 1e-9
    finally:
        res.close()

    # 3a-iii: checkTraction=false (explicit ideal unlimited-traction mode)
    mat3, _, _ = run_exe(td, exe_p, tag="plank_unlim", overrides={"checkTraction": False}, stop_time=2.0, step_size=0.05, tolerance=1e-10)
    res = OmcResult(mat3)
    try:
        assert abs(float(res.trajectory("time")[-1]) - 2.0) < 1e-9
        assert float(res.trajectory("port.slipTriggered")[-1]) < 0.5
        assert float(res.trajectory("port.tSlipTriggered")[-1]) < 0.0
        assert float(np.max(res.trajectory("port.slipSpeed"))) < 1e-9
    finally:
        res.close()

    # 3a-iv: mu = 0 with checkTraction = true -> terminates at exact FtTol threshold
    t_mu0_exact = 3.5 * ft_tol / k_jerk
    mat4, _, _ = run_exe(td, exe_p, tag="plank_mu0", overrides={"mu": 0.0}, stop_time=2.0, step_size=0.05, tolerance=1e-10)
    res = OmcResult(mat4)
    try:
        t_mu0_end = float(res.trajectory("time")[-1])
        assert abs(t_mu0_end - t_mu0_exact) < 1e-5, (t_mu0_end, t_mu0_exact)
        assert float(res.trajectory("port.slipTriggered")[-1]) > 0.5
    finally:
        res.close()
    print(f"  [3a] Accelerating Plank Guards PASS: default stop err={t_stop_err:.2e}s, cont lat err={abs(t_cont_lat - t_slip_exact):.2e}s, unlimited-traction, mu=0")

    # 3b. Dropping elevator (mu = 2.0 > 1.0 -> proves contactLost=true & slipTriggered=false!)
    exe_e = build_exe(td, ELEVATOR_GUARD_MO, "DroppingElevatorGuard", "s3_elev", stop_time=2.0, intervals=100, tolerance=1e-10)
    n_tol = 1e-3
    k_drop = 10.0
    t_lift_exact = (G_STD + n_tol) / k_drop

    mat_e1, _, out_e1 = run_exe(td, exe_e, tag="elev_stop", stop_time=2.0, step_size=0.05, tolerance=1e-10)
    res = OmcResult(mat_e1)
    try:
        t_end = float(res.trajectory("time")[-1])
        t_lat = float(res.trajectory("port.tContactLost")[-1])
        assert abs(t_end - t_lift_exact) < 1e-5, (t_end, t_lift_exact)
        assert abs(t_lat - t_lift_exact) < 1e-5, (t_lat, t_lift_exact)
        assert float(res.trajectory("port.contactLost")[-1]) > 0.5
        assert float(res.trajectory("port.slipTriggered")[-1]) < 0.5, "vertical lift-off must not falsely set slipTriggered!"
        assert float(res.trajectory("port.requiredMuValid")[-1]) < 0.5
        assert "contact lost" in out_e1.lower()
    finally:
        res.close()

    mat_e2, _, _ = run_exe(td, exe_e, tag="elev_cont", overrides={"stopOnContactLoss": False}, stop_time=1.5, step_size=0.05, tolerance=1e-10)
    res = OmcResult(mat_e2)
    try:
        assert abs(float(res.trajectory("time")[-1]) - 1.5) < 1e-9
        assert float(res.trajectory("port.contactLost")[-1]) > 0.5
        assert float(res.trajectory("port.slipTriggered")[-1]) < 0.5
        assert abs(float(res.trajectory("port.tContactLost")[-1]) - t_lift_exact) < 1e-5
        assert float(res.trajectory("port.N")[-1]) < -4.0
        assert float(res.trajectory("port.requiredMuValid")[-1]) < 0.5
    finally:
        res.close()
    print(f"  [3b] Dropping Elevator Guards (mu=2.0) PASS: lift err={abs(t_lat - t_lift_exact):.2e}s, no false slip, continuation ok")

    # 3c. Zero-load cases (g = 0): zero vs nonzero tangential demand
    exe_z = build_exe(td, ZEROLOAD_MO, "ZeroLoadRolling", "s3_zero", stop_time=1.0, intervals=50, tolerance=1e-10)
    mat_z0, _, _ = run_exe(td, exe_z, tag="zero_free", overrides={"fHoriz": 0.0, "checkTraction": True}, stop_time=1.0, step_size=0.05, tolerance=1e-10)
    res = OmcResult(mat_z0)
    try:
        assert abs(float(res.trajectory("time")[-1]) - 1.0) < 1e-9
        assert float(res.trajectory("port.requiredMuValid")[-1]) < 0.5
        assert float(res.trajectory("port.contactLost")[-1]) < 0.5
        assert float(res.trajectory("port.slipTriggered")[-1]) < 0.5
    finally:
        res.close()

    _, rc_zf, out_zf = run_exe(td, exe_z, tag="zero_fail", overrides={"fHoriz": 0.1, "checkTraction": True}, stop_time=1.0, step_size=0.05, allow_fail=True)
    assert rc_zf != 0 and "traction cone" in out_zf.lower(), f"expected t=0 traction refusal; rc={rc_zf}, out={out_zf[-400:]}"

    mat_zu, _, _ = run_exe(td, exe_z, tag="zero_unlim", overrides={"fHoriz": 0.1, "checkTraction": False}, stop_time=1.0, step_size=0.05, tolerance=1e-10)
    res = OmcResult(mat_zu)
    try:
        assert abs(float(res.trajectory("time")[-1]) - 1.0) < 1e-9
        assert float(res.trajectory("port.slipTriggered")[-1]) < 0.5
        assert float(np.max(res.trajectory("port.slipSpeed"))) < 1e-10
    finally:
        res.close()
    print("  [3c] Zero-Load (N=0) Cases PASS: Ft=0 valid (requiredMuValid=False), Ft>0 refused at t=0 (and runs when checkTraction=False)")


# =============================================================================
# SUITE 4: Skew/Flipped Geometry, Exits, t=0 Refusals & Helper Round-Trip
# =============================================================================

SKEW_EXIT_MO = """
model SkewPatchExit
  import MB = Modelica.Mechanics.MultiBody;
  import Plane = Sollab.Mechanics.Geometry.Plane3D;
  import Roll = Sollab.Mechanics.SpherePlaneRollingPort;

  // Shifted, scaled, skew Plane3D basis with side = -1 -> n_s = {0, 0, -1}!
  // Reverse gravity (+z) presses sphere upward against the underside of the plane (N > 0).
  parameter Real R = 0.10, m = 1.0, g = 9.80665;
  parameter Real vx = 1.0 annotation(Evaluate = false);
  parameter Real vy = 0.5 annotation(Evaluate = false);
  parameter Real patchTol = 1e-2;
  parameter Boolean useCircularPatch = false annotation(Evaluate = false);
  parameter Real patchRadius = 0.80;
  parameter Boolean useRegionInput = false annotation(Evaluate = true);
  parameter Boolean stopOnExit = true annotation(Evaluate = false);
  parameter Real tRegionCut = 0.637;
  parameter Real tRegionReenter = 0.85;
  parameter Real tRegionCut2 = 1.137;
  parameter Boolean pulseRegion = false annotation(Evaluate = false);

  // p0 = {0.3, -0.2, 0.1}, e1 = {1.5, 0, 0}, e2 = {0.6, 1.2, 0} -> |e1 x e2| = 1.8
  // Initial center at p0 + R*n_s = {0.3, -0.2, 0.0} (so contact P(0) = p0, u(0)=v(0)=0, gap(0)=0)
  final parameter Real w0[3] = Roll.compatibleSpin({vx, vy, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, -1.0}, R, 0.0);

  inner MB.World world(n = {0, 0, 1}, g = g, animateWorld = false, animateGravity = false);
  MB.Parts.Body sphere(
    m = m, I_11 = 0.4*m*R^2, I_22 = 0.4*m*R^2, I_33 = 0.4*m*R^2,
    r_0(start = {0.3, -0.2, 0.1 - R}, each fixed = true),
    v_0(start = {vx, vy, 0.0}, each fixed = true),
    angles_fixed = true, w_0_start = w0, w_0_fixed = true, animation = false);
  Roll port(
    spec = Plane.Spec(
      p0 = {0.3, -0.2, 0.1},
      e1 = {1.5, 0.0, 0.0},
      e2 = {0.6, 1.2, 0.0},
      uMin = -0.5, uMax = 0.5, vMin = -0.5, vMax = 0.5,
      side = -1.0),
    R = R, mu = 0.5, patchTol = patchTol,
    useCircularPatch = useCircularPatch, patchRadius = patchRadius,
    useRegionInput = useRegionInput, stopOnExit = stopOnExit);
  Modelica.Blocks.Sources.BooleanExpression regExpr(
    y = if pulseRegion then ((time < tRegionCut) or (time > tRegionReenter and time < tRegionCut2)) else (time < tRegionCut)) if useRegionInput;
equation
  connect(world.frame_b, port.surface);
  connect(sphere.frame_a, port.sphere);
  connect(regExpr.y, port.regionValid);
end SkewPatchExit;
"""

INIT_REFUSAL_MO = """
model InitRefusalProbe
  import MB = Modelica.Mechanics.MultiBody;
  import Plane = Sollab.Mechanics.Geometry.Plane3D;
  import Roll = Sollab.Mechanics.SpherePlaneRollingPort;

  parameter Real R = 0.10, m = 1.0, g = 9.80665 annotation(Evaluate = false);
  parameter Real x0 = 0.0, zOff = 0.0 annotation(Evaluate = false);
  parameter Real vx0 = 0.0, vz0 = 0.0, wy0 = 0.0 annotation(Evaluate = false);
  parameter Real fHoriz = 0.0 annotation(Evaluate = false);
  parameter Real mu = 0.20 annotation(Evaluate = false);
  parameter Boolean useCircularPatch = false annotation(Evaluate = false);
  parameter Real patchRadius = 0.50 annotation(Evaluate = false);

  inner MB.World world(n = {0, 0, -1}, g = g, animateWorld = false, animateGravity = false);
  MB.Parts.Body sphere(
    m = m, I_11 = 0.4*m*R^2, I_22 = 0.4*m*R^2, I_33 = 0.4*m*R^2,
    r_0(start = {x0, 0.0, R + zOff}, each fixed = true),
    v_0(start = {vx0, 0.0, vz0}, each fixed = true),
    angles_fixed = true, w_0_start = {0.0, wy0, 0.0}, w_0_fixed = true, animation = false);
  MB.Forces.WorldForce extF(animation = false);
  Modelica.Blocks.Sources.RealExpression fx(y = fHoriz);
  Modelica.Blocks.Sources.Constant f0(k = 0.0);
  Roll port(
    spec = Plane.Spec(uMin = -1.0, uMax = 1.0, vMin = -1.0, vMax = 1.0),
    R = R, mu = mu, useCircularPatch = useCircularPatch, patchRadius = patchRadius);
equation
  connect(world.frame_b, port.surface);
  connect(sphere.frame_a, port.sphere);
  connect(fx.y, extF.force[1]);
  connect(f0.y, extF.force[2]);
  connect(f0.y, extF.force[3]);
  connect(extF.frame_b, sphere.frame_a);
end InitRefusalProbe;
"""

HELPER_MO = """
model HelperRoundTripProbe
  import Roll = Sollab.Mechanics.SpherePlaneRollingPort;
  parameter Real R = 0.15 annotation(Evaluate = false);
  parameter Real nRaw[3] = {0.0, -3.0, 4.0} annotation(Evaluate = false); // non-unit norm = 5
  parameter Real vSurf[3] = {0.4, -0.2, 0.1};
  // Build vCenter with exact matching normal component plus tangential offset
  final parameter Real nHat[3] = nRaw / max(1e-30, sqrt(nRaw*nRaw));
  parameter Real vTanAdd[3] = {0.7, 0.4, 0.3}; // {0.7, 0.4, 0.3} . {0,-0.6,0.8} = 0!
  parameter Real spinNormal = -4.2;
  parameter Real normalMismatch = 0.0 annotation(Evaluate = false);
  Real vCenterIn[3] = vSurf + vTanAdd + normalMismatch*nHat;
  Real wOut[3] = Roll.compatibleSpin(vCenterIn, vSurf, nRaw, R, spinNormal);
  Real vBack[3] = Roll.compatibleCenterVelocity(wOut, vSurf, nRaw, R);
  Real errV = sqrt((vBack - vCenterIn)*(vBack - vCenterIn));
  Real errSpinN = abs(wOut*nHat - spinNormal);
  Real slipCheck[3] = vBack + cross(wOut, -R*nHat) - vSurf;
  Real errSlip = sqrt(slipCheck*slipCheck);
equation
end HelperRoundTripProbe;
"""


def run_suite_4(td: Path) -> None:
    print("\n=== SUITE 4: Skew/Flipped Geometry, Localized Exits, t=0 Refusals & Helpers ===")
    # 4a. Shifted, scaled, skew basis with side=-1 at coarse output dt=0.05 s
    # u(t) = (cross({vx*t, vy*t, 0}, {0.6, 1.2, 0}) . {0,0,1.8}) / 1.8^2 = (1.2*vx - 0.6*vy)*t / 1.8 = 0.5*t
    # v(t) = (cross({1.5, 0, 0}, {vx*t, vy*t, 0}) . {0,0,1.8}) / 1.8^2 = (1.5*vy)*t / 1.8 = (5/12)*t
    # duTol = patchTol * |e2| / |e1 x e2| = 0.01 * sqrt(1.8) / 1.8 = 0.01 / sqrt(1.8)
    # dvTol = patchTol * |e1| / |e1 x e2| = 0.01 * 1.5 / 1.8 = 0.01 / 1.2
    # u hits uMax + duTol at t_u = (0.5 + duTol) / 0.5; v hits vMax + dvTol at t_v = (0.5 + dvTol) / (5/12) -> u exits first!
    patch_tol = 1e-2
    du_tol = patch_tol * math.sqrt(0.6**2 + 1.2**2) / 1.8
    dv_tol = patch_tol * 1.5 / 1.8
    t_rect_u_exact = (0.5 + du_tol) / 0.5
    # v-first trajectory: vx = 0.4, vy = 1.0 -> u(t) = (1.2*0.4 - 0.6*1.0)/1.8 * t = (-1/15)*t, v(t) = (1.5*1.0)/1.8 * t = (5/6)*t
    t_rect_v_exact = (0.5 + dv_tol) / (5.0 / 6.0)
    t_circ_exact = (0.80 + patch_tol) / math.hypot(1.0, 0.5)
    t_reg_exact = 0.637

    exe_sk = build_exe(td, SKEW_EXIT_MO, "SkewPatchExit", "s4_skew", stop_time=2.0, intervals=40, tolerance=1e-10)
    # Rect exit (u-edge first -> verifies duTol)
    m_rect, _, _ = run_exe(td, exe_sk, tag="skew_rect_u", overrides={"useCircularPatch": False}, stop_time=2.0, step_size=0.05, tolerance=1e-10)
    res = OmcResult(m_rect)
    try:
        t_end_u = float(res.trajectory("time")[-1])
        t_ex_u = float(res.trajectory("port.tExitedSurface")[-1])
        assert abs(t_end_u - t_rect_u_exact) < 1e-5 and abs(t_ex_u - t_rect_u_exact) < 1e-5, (t_end_u, t_ex_u, t_rect_u_exact)
        assert float(res.trajectory("port.exitedSurface")[-1]) > 0.5
        assert abs(float(res.trajectory("port.N")[0]) - G_STD) < 1e-8
    finally:
        res.close()

    # Rect exit (v-edge first -> verifies dvTol)
    m_rect_v, _, _ = run_exe(
        td, exe_sk, tag="skew_rect_v",
        overrides={"useCircularPatch": False, "vx": 0.4, "vy": 1.0},
        stop_time=2.0, step_size=0.05, tolerance=1e-10,
    )
    res = OmcResult(m_rect_v)
    try:
        t_end_v = float(res.trajectory("time")[-1])
        t_ex_v = float(res.trajectory("port.tExitedSurface")[-1])
        assert abs(t_end_v - t_rect_v_exact) < 1e-5 and abs(t_ex_v - t_rect_v_exact) < 1e-5, (t_end_v, t_ex_v, t_rect_v_exact)
        assert float(res.trajectory("port.exitedSurface")[-1]) > 0.5
    finally:
        res.close()

    # Circular exit
    m_circ, _, _ = run_exe(td, exe_sk, tag="skew_circ", overrides={"useCircularPatch": True}, stop_time=2.0, step_size=0.05, tolerance=1e-10)
    res = OmcResult(m_circ)
    try:
        t_end_c = float(res.trajectory("time")[-1])
        t_ex_c = float(res.trajectory("port.tExitedSurface")[-1])
        assert abs(t_end_c - t_circ_exact) < 1e-5 and abs(t_ex_c - t_circ_exact) < 1e-5, (t_end_c, t_ex_c, t_circ_exact)
        assert float(res.trajectory("port.exitedSurface")[-1]) > 0.5
    finally:
        res.close()

    # External regionValid exit (stopOnExit=true) + exit/re-entry/second-exit continuation (stopOnExit=false)
    exe_sk_reg = build_exe(
        td,
        SKEW_EXIT_MO.replace("parameter Boolean useRegionInput = false", "parameter Boolean useRegionInput = true"),
        "SkewPatchExit",
        "s4_skew_reg",
        stop_time=2.0,
        intervals=40,
        tolerance=1e-10,
    )
    m_reg, _, _ = run_exe(td, exe_sk_reg, tag="skew_reg", stop_time=2.0, step_size=0.05, tolerance=1e-10)
    res = OmcResult(m_reg)
    try:
        t_end_r = float(res.trajectory("time")[-1])
        t_ex_r = float(res.trajectory("port.tExitedSurface")[-1])
        assert abs(t_end_r - t_reg_exact) < 1e-5 and abs(t_ex_r - t_reg_exact) < 1e-5, (t_end_r, t_ex_r, t_reg_exact)
        assert float(res.trajectory("port.exitedSurface")[-1]) > 0.5
    finally:
        res.close()

    # Exit at 0.637, re-enter at 0.85, exit again at 1.137 with stopOnExit=false -> must reach 1.5 and retain FIRST timestamp 0.637
    m_reg_cont, _, _ = run_exe(
        td, exe_sk_reg, tag="skew_reg_cont",
        overrides={"stopOnExit": False, "pulseRegion": True, "vx": 0.1, "vy": 0.05},
        stop_time=1.5, step_size=0.05, tolerance=1e-10,
    )
    res = OmcResult(m_reg_cont)
    try:
        t_end_rc = float(res.trajectory("time")[-1])
        t_ex_rc = float(res.trajectory("port.tExitedSurface")[-1])
        on_arr = res.trajectory("port.onSurface")
        assert abs(t_end_rc - 1.5) < 1e-9, f"stopOnExit=false stopped early at {t_end_rc}"
        assert float(res.trajectory("port.exitedSurface")[-1]) > 0.5
        assert abs(t_ex_rc - t_reg_exact) < 1e-5, f"first exit timestamp overwritten: {t_ex_rc} vs {t_reg_exact}"
        # Confirm re-entry actually occurred between 0.85 and 1.137
        t_arr = res.trajectory("time")
        mid_on = on_arr[(t_arr > 0.90) & (t_arr < 1.10)]
        assert mid_on.size > 0 and float(np.max(mid_on)) > 0.5, "expected re-entry during (0.85, 1.137)"
    finally:
        res.close()
    print(
        f"  [4a] Skew/Flipped (side=-1) Exits (dt=0.05s) PASS: u-edge err={abs(t_end_u - t_rect_u_exact):.2e}s, "
        f"v-edge err={abs(t_end_v - t_rect_v_exact):.2e}s, circ err={abs(t_end_c - t_circ_exact):.2e}s, "
        f"ext-region err={abs(t_end_r - t_reg_exact):.2e}s, stopOnExit=false re-entry retained t1={t_ex_rc:.6f}s"
    )

    # 4b. All 7 t=0 fail-closed initialization refusals
    exe_ir = build_exe(td, INIT_REFUSAL_MO, "InitRefusalProbe", "s4_init", stop_time=0.2, intervals=10, tolerance=1e-9)
    # First confirm baseline valid case runs cleanly
    m_ok, _, _ = run_exe(td, exe_ir, tag="init_ok", stop_time=0.2, step_size=0.05)
    assert m_ok.exists()
    refusal_cases: list[tuple[str, dict[str, Any], str]] = [
        ("bad_gap", {"zOff": 1e-4}, "initial gap"),
        ("bad_normalSpeed", {"vz0": 0.01}, "initial normal speed"),
        ("bad_slip", {"vx0": 0.01, "wy0": 0.0}, "initial tangential slip"),
        ("bad_rect_patch", {"x0": 1.5}, "outside the plane patch"),
        ("bad_circ_patch", {"useCircularPatch": True, "patchRadius": 0.5, "x0": 0.7}, "outside the plane patch"),
        ("bad_tensile_N", {"g": -9.80665}, "initial normal load is tensile"),
        ("bad_traction", {"fHoriz": 10.0, "mu": 0.2}, "traction cone"),
    ]
    for tag, ovs, substr in refusal_cases:
        _, rc, out = run_exe(td, exe_ir, tag=tag, overrides=ovs, stop_time=0.2, step_size=0.05, allow_fail=True)
        assert rc != 0 and substr in out.lower(), f"{tag}: expected refusal containing {substr!r}; rc={rc}\n{out[-400:]}"
    print(f"  [4b] All {len(refusal_cases)} t=0 Fail-Closed Initialization Refusals PASS")

    # 4c. Helper round-trip & fail-closed checks
    exe_h = build_exe(td, HELPER_MO, "HelperRoundTripProbe", "s4_help", stop_time=0.1, intervals=5, tolerance=1e-9)
    m_h, _, _ = run_exe(td, exe_h, tag="help_ok", stop_time=0.1, step_size=0.05)
    res = OmcResult(m_h)
    try:
        err_v = float(res.trajectory("errV")[0])
        err_sn = float(res.trajectory("errSpinN")[0])
        err_sl = float(res.trajectory("errSlip")[0])
        assert err_v < 1e-14 and err_sn < 1e-14 and err_sl < 1e-14, (err_v, err_sn, err_sl)
    finally:
        res.close()

    # Normal-velocity mismatch refusal in compatibleSpin
    _, rc_hm, out_hm = run_exe(td, exe_h, tag="help_mismatch", overrides={"normalMismatch": 0.05}, stop_time=0.1, step_size=0.05, allow_fail=True)
    assert rc_hm != 0 and "normal velocity mismatch" in out_hm.lower(), f"expected mismatch refusal; rc={rc_hm}\n{out_hm[-400:]}"

    # Zero normal refusal in compatibleSpin
    _, rc_hn, out_hn = run_exe(td, exe_h, tag="help_znorm", overrides={"nRaw[1]": 0.0, "nRaw[2]": 0.0, "nRaw[3]": 0.0}, stop_time=0.1, step_size=0.05, allow_fail=True)
    assert rc_hn != 0 and "non-zero" in out_hn.lower(), f"expected zero-normal refusal; rc={rc_hn}\n{out_hn[-400:]}"

    # Non-positive R refusal in compatibleSpin
    _, rc_hr, out_hr = run_exe(td, exe_h, tag="help_badR", overrides={"R": -0.1}, stop_time=0.1, step_size=0.05, allow_fail=True)
    assert rc_hr != 0 and "strictly positive" in out_hr.lower(), f"expected R<=0 refusal; rc={rc_hr}\n{out_hr[-400:]}"
    print(f"  [4c] Helper Round-Trip & Refusals PASS: errV={err_v:.2e}, errSpinN={err_sn:.2e}, errSlip={err_sl:.2e}")


def main() -> None:
    if not __debug__:
        raise RuntimeError("verify.py must not be executed with Python -O / PYTHONOPTIMIZE (asserts disabled)")
    t0 = time.perf_counter()
    _check_untouched_components()
    with tempfile.TemporaryDirectory(prefix="sollab_plane_roll_") as tmp:
        td = Path(tmp)
        run_suite_1(td)
        run_suite_2(td)
        run_suite_3(td)
        run_suite_4(td)
    print(f"\nALL SUITES (1-4) PASSED in {time.perf_counter() - t0:.1f}s (0 generated bytes left on disk)")


if __name__ == "__main__":
    main()
