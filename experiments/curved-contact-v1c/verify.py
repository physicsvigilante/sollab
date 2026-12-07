"""Milestone v1-C self-cleaning qualification suite:
  1. Derivative-bounded watertight STL pipeline audit + exact affine physical-visual fidelity.
  2. SplineRollerCoaster2D: multi-contact C^2 spline + circular catch arc + ball-ball loop on recoiling cart.
  3. SpinningParaboloidBowl3D: 3-D spinning elliptic paraboloid with live warm-override physical-visual lockstep.
  4. BankedCircularVGroove3D: 3-D periodic banked circular V-groove with 2 colliding spheres & live lockstep.

Follows assessments/STORAGE-RETENTION-POLICY.md: runs all OMC builds inside tempfile.TemporaryDirectory()
with redirected TEMP/TMP so 0 generated build/MAT bytes remain on disk.
"""
from __future__ import annotations

import math
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(HERE))
import native_toolchain as nt  # noqa: E402
import track_meshes as tm  # noqa: E402
import generate_meshes as gm  # noqa: E402

OMC = nt.OM / "bin" / "omc.exe"
SOLLAB_PKG = (REPO / "Sollab" / "package.mo").as_posix()
V1C_PKG = (HERE / "CurvedContactV1C" / "package.mo").as_posix()
PM_PKG = nt.PM.as_posix()


def read_stl_vertices(path: Path) -> list[tuple[float, float, float]]:
    data = path.read_bytes()
    n_tris = struct.unpack("<I", data[80:84])[0]
    verts = []
    off = 84
    for _ in range(n_tris):
        vals = struct.unpack("<12fH", data[off : off + 50])
        verts.append((vals[3], vals[4], vals[5]))
        verts.append((vals[6], vals[7], vals[8]))
        verts.append((vals[9], vals[10], vals[11]))
        off += 50
    return verts


def col(rows: list[dict[str, float]], name: str) -> np.ndarray:
    return np.array([r[name] for r in rows], dtype=float)


def max_grid_diff(r1: list[dict[str, float]], r2: list[dict[str, float]], var: str, stop_time: float) -> float:
    """Compare two trajectories on a matched uniform time grid (robust to differing event-row counts)."""
    grid = np.linspace(0.0, stop_time, 501)
    t1, t2 = col(r1, "time"), col(r2, "time")
    _, i1 = np.unique(t1, return_index=True)
    _, i2 = np.unique(t2, return_index=True)
    y1 = np.interp(grid, t1[i1], col(r1, var)[i1])
    y2 = np.interp(grid, t2[i2], col(r2, var)[i2])
    return float(np.max(np.abs(y1 - y2)))


def build_and_run(
    td: Path,
    model: str,
    prefix: str,
    *,
    stop_time: float,
    intervals: int,
    animate: bool = True,
    visxml: bool = True,
    overrides: dict[str, float] | None = None,
) -> tuple[Path, list[dict[str, float]], str]:
    sub_tmp = td / f"tmp_{prefix}"
    sub_tmp.mkdir(exist_ok=True)
    env = nt.environment()
    env["TEMP"] = str(sub_tmp)
    env["TMP"] = str(sub_tmp)
    exe = td / f"{prefix}.exe"
    if not exe.exists():
        mod_cls = f"{prefix}_noanim" if not animate else model
        extra_mo = ""
        if not animate:
            mo = td / f"{prefix}_wrap.mo"
            mo.write_text(f"model {mod_cls}\n  extends {model}(animate = false);\nend {mod_cls};\n", encoding="utf-8")
            extra_mo = f'loadFile("{mo.as_posix()}");'
        vis_cmd = 'setCommandLineOptions("-d=visxml");' if visxml else ""
        mos = td / f"{prefix}.mos"
        mos.write_text(
            "\n".join([
                vis_cmd,
                'loadModel(Modelica, {"4.1.0"});',
                f'loadFile("{PM_PKG}");',
                f'loadFile("{SOLLAB_PKG}");',
                f'loadFile("{V1C_PKG}");',
                extra_mo,
                f'buildModel({mod_cls}, stopTime={stop_time}, numberOfIntervals={intervals}, tolerance=1e-8, fileNamePrefix="{prefix}", outputFormat="mat");',
                "getErrorString();",
            ]),
            encoding="utf-8",
        )
        p = subprocess.run([str(OMC), str(mos)], cwd=str(td), env=env, capture_output=True, text=True, timeout=240)
        assert p.returncode == 0 and exe.exists(), f"buildModel {prefix} failed:\n{p.stdout}\n{p.stderr}"

    mat_name = f"{prefix}_ov.mat" if overrides else f"{prefix}_res.mat"
    cmd = [str(exe), "-r", mat_name]
    if overrides:
        ov_str = ",".join(f"{k}={v}" for k, v in overrides.items())
        cmd.extend(["-override", ov_str])
    r = subprocess.run(cmd, cwd=str(td), env=env, capture_output=True, text=True, timeout=120)
    log = r.stdout + "\n" + r.stderr
    assert r.returncode == 0 and "The simulation finished successfully." in log, f"run {prefix} failed:\n{log[-1500:]}"
    mat_path = td / mat_name
    if overrides:
        nt.require_overrides_applied(log)
        nt.require_effective_overrides(mat_path, overrides)
    return mat_path, nt.load_mat(mat_path), log


def suite_1_stl_pipeline_and_fidelity() -> None:
    print("1. Derivative-Bounded Watertight STL Pipeline & Exact Affine Physical-Visual Fidelity")

    # 1a: Byte-identical determinism & watertightness of canonical shipped meshes + spline showcase STL
    p_ship = REPO / "Sollab" / "Resources" / "Meshes" / "tracks" / "unit_paraboloid_bowl.stl"
    v_ship = REPO / "Sollab" / "Resources" / "Meshes" / "tracks" / "unit_vgroove_ring.stl"
    s_ship = HERE / "CurvedContactV1C" / "meshes" / "spline_s_track.stl"
    with tempfile.TemporaryDirectory(prefix="v1c_stl_") as tmp:
        td = Path(tmp)
        p_tris = tm.build_unit_paraboloid_bowl(n_theta=72, n_r=22, thickness=0.04)
        p_tmp = tm.write_stl(td / "p.stl", p_tris, header="Sollab unit paraboloid bowl Z=X^2+Y^2 (tools/track_meshes.py)")
        assert p_tmp.read_bytes() == p_ship.read_bytes(), "unit_paraboloid_bowl.stl not byte-identical!"
        assert tm.verify_watertight(p_tris)["watertight"]

        v_tris = tm.build_unit_vgroove_ring(n_u=96, half_width_ratio=0.25, thickness=0.035)
        v_tmp = tm.write_stl(td / "v.stl", v_tris, header="Sollab unit V-groove ring Z=|R-1| w=0.25 (tools/track_meshes.py)")
        assert v_tmp.read_bytes() == v_ship.read_bytes(), "unit_vgroove_ring.stl not byte-identical!"
        assert tm.verify_watertight(v_tris)["watertight"]

        s_tmp, s_audit, s_dev = gm.build_spline_track_stl(td / "s.stl")
        assert s_tmp.read_bytes() == s_ship.read_bytes(), "spline_s_track.stl not byte-identical!"
        assert s_audit["watertight"] and s_dev < 1e-4

        # 1b: Periodic closed planar ring + symmetric S-inflection curve (catches midpoint-blindness!)
        def eval_circle(u: float):
            return (math.cos(u), math.sin(u), -math.sin(u), math.cos(u), -math.cos(u), -math.sin(u))

        c_tris, c_us = tm.extrude_planar_curve(eval_circle, -math.pi, math.pi, side=1.0, periodic=True, max_chord_err=1e-4)
        c_aud = tm.verify_watertight(c_tris)
        assert c_aud["watertight"], f"Periodic planar ring not watertight: {c_aud}"

        # Symmetric odd cubic y = x^3 - x on [-1, 1]: midpoint (0,0) lies ON chord (-1,0)->(1,0), yet curve bows by 0.385!
        def eval_odd_s(u: float):
            return (u, u**3 - u, 1.0, 3.0 * u * u - 1.0, 0.0, 6.0 * u)

        s_inf_us = tm.sample_curve_derivative_bounded(eval_odd_s, -1.0, 1.0, min_segs=1, max_chord_err=1e-4, max_angle_deg=2.0)
        s_inf_dev = tm.max_planar_contact_deviation(eval_odd_s, s_inf_us)
        assert len(s_inf_us) > 30 and s_inf_dev <= 1e-4, f"Symmetric S-inflection missed: n={len(s_inf_us)}, dev={s_inf_dev}"

        # Open 3-D CircularArcFlank3D patch watertightness
        flank_tris = tm.build_circular_arc_flank_mesh(Rc=1.2, radial_sign=1.0, alpha=0.6, u_min=-0.8, u_max=0.9, periodic_u=False)
        f_aud = tm.verify_watertight(flank_tris)
        assert f_aud["watertight"], f"Open CircularArcFlank3D patch not watertight: {f_aud}"

    # 1c: Exact affine physical-visual fidelity of shipped unit paraboloid & unit V-groove meshes
    p_verts = read_stl_vertices(p_ship)
    for a, b, H in [(0.45, 0.85, 0.55), (1.25, 0.35, 0.80)]:
        sx, sy, sz = math.sqrt(H / a), math.sqrt(H / b), H
        # Top (contact) vertices satisfy Z == X^2 + Y^2 (backing face is offset by -0.04)
        top_errs = []
        for X, Y, Z in p_verts:
            if abs(Z - (X * X + Y * Y)) < 1e-3:
                x, y, z = sx * X, sy * Y, sz * Z
                top_errs.append(abs(z - (a * x * x + b * y * y)))
        assert len(top_errs) > 1000 and max(top_errs) < 1e-6, f"Paraboloid affine mismatch: {max(top_errs)}"

    v_verts = read_stl_vertices(v_ship)
    for Rc, alpha in [(1.0, 0.6), (1.45, 0.85)]:
        sx, sy, sz = Rc, Rc, Rc * math.tan(alpha)
        top_errs = []
        for X, Y, Z in v_verts:
            R_u = math.hypot(X, Y)
            if abs(Z - abs(R_u - 1.0)) < 1e-3:
                x, y, z = sx * X, sy * Y, sz * Z
                rho = math.hypot(x, y)
                top_errs.append(abs(z - abs(rho - Rc) * math.tan(alpha)))
        assert len(top_errs) > 200 and max(top_errs) < 1e-6, f"V-groove affine mismatch: {max(top_errs)}"

    print(
        f"  [PASS] 1a Shipped meshes byte-deterministic & watertight (paraboloid={p_ship.stat().st_size/1e3:.1f} kB, "
        f"vgroove={v_ship.stat().st_size/1e3:.1f} kB, spline={s_ship.stat().st_size/1e3:.1f} kB, dev={s_dev:.2e} m)"
    )
    print(f"  [PASS] 1b Periodic ring + symmetric S-inflection (dev={s_inf_dev:.2e} m) + open 3-D flank all watertight")
    print("  [PASS] 1c Exact affine physical-visual fidelity (< 1e-6 m) across arbitrary (a,b,H) and (Rc,alpha)")


def suite_2_spline_roller_coaster() -> None:
    print("\n2. SplineRollerCoaster2D (Multi-Contact Spline + Arc + Ball-Ball Loop on Recoiling Cart)")
    with tempfile.TemporaryDirectory(prefix="v1c_rc2d_") as tmp:
        td = Path(tmp)
        _, r_anim, _ = build_and_run(td, "CurvedContactV1C.SplineRollerCoaster2D", "rc2d", stop_time=2.0, intervals=500, animate=True, visxml=True)
        vis_xml = (td / "rc2d_visual.xml").read_text(encoding="utf-8")
        assert "spline_s_track.stl" in vis_xml and "arc_s" in vis_xml, "Missing STL/arc visuals in _visual.xml"

        Px = col(r_anim, "Px_tot")
        Et = col(r_anim, "E_tot")
        dPx = float(np.max(np.abs(Px - Px[0])))
        dE = float(np.max(np.abs(Et - Et[0])))
        max_sp1 = float(np.max(col(r_anim, "s1Spline.N")))
        max_ca1 = float(np.max(col(r_anim, "s1Catch.N")))
        max_ca2 = float(np.max(col(r_anim, "s2Catch.N")))
        max_pair = float(np.max(col(r_anim, "sPair12.N")))
        max_cart = float(np.max(np.abs(col(r_anim, "cart.r[1]"))))
        tot_blk = sum(int(round(r_anim[-1][k])) for k in ("s1Spline.blockedEntries", "s1Catch.blockedEntries", "s2Spline.blockedEntries", "s2Catch.blockedEntries"))
        assert tot_blk == 0, f"Unexpected blocked handoff entries: {tot_blk}"
        assert dPx < 1e-10, f"Horizontal momentum drift {dPx}"
        assert dE < 2e-5, f"Energy ledger drift {dE}"
        assert max_sp1 > 10.0 and max_ca1 > 10.0 and max_ca2 > 10.0 and max_pair > 20.0 and max_cart > 0.05, (
            f"Expected multi-feature + pair + recoil engagement: sp1={max_sp1}, ca1={max_ca1}, ca2={max_ca2}, pair={max_pair}, cart={max_cart}"
        )

        # Physical animate = false invariance on matched uniform time grid
        _, r_no, _ = build_and_run(td, "CurvedContactV1C.SplineRollerCoaster2D", "rc2d_noanim", stop_time=2.0, intervals=500, animate=False, visxml=False)
        anim_diff = max(
            max_grid_diff(r_anim, r_no, "ball1.r[1]", 2.0),
            max_grid_diff(r_anim, r_no, "ball2.r[1]", 2.0),
            max_grid_diff(r_anim, r_no, "cart.r[1]", 2.0),
        )
        assert anim_diff < 1e-6, f"animate=false invariance broken: {anim_diff}"

        # Warm -override on vLaunch & mu (no rebuild!)
        _, r_ov, _ = build_and_run(
            td, "CurvedContactV1C.SplineRollerCoaster2D", "rc2d",
            stop_time=2.0, intervals=500, overrides={"vLaunch": 2.1, "mu": 0.08},
        )
        ov_shift = abs(r_ov[-1]["ball1.r[1]"] - r_anim[-1]["ball1.r[1]"])
        assert ov_shift > 0.05, f"Warm override ineffective: {ov_shift}"

        print(
            f"  [PASS] 2a Physics: dPx={dPx:.2e} N.s, dE={dE:.2e} J, splineN={max_sp1:.0f} N, catchN={max_ca2:.0f} N, "
            f"pairN={max_pair:.0f} N, |cart_x|={max_cart:.3f} m"
        )
        print(f"  [PASS] 2b Visuals & override: _visual.xml verified, animate=false diff={anim_diff:.1e}, warm -override |dx1|={ov_shift:.3f} m")


def suite_3_spinning_paraboloid_bowl() -> None:
    print("\n3. SpinningParaboloidBowl3D (3-D Rotating Elliptic Bowl + Live Affine-Scaled ParaboloidView)")
    with tempfile.TemporaryDirectory(prefix="v1c_bowl3d_") as tmp:
        td = Path(tmp)
        _, r_anim, _ = build_and_run(td, "CurvedContactV1C.SpinningParaboloidBowl3D", "bowl3d", stop_time=2.0, intervals=500, animate=True, visxml=True)
        vis_xml = (td / "bowl3d_visual.xml").read_text(encoding="utf-8")
        assert "unit_paraboloid_bowl.stl" in vis_xml, "unit_paraboloid_bowl.stl missing from _visual.xml"

        Eb = col(r_anim, "E_balance")
        dE = float(np.max(np.abs(Eb - Eb[0])))
        max_N = float(np.max(col(r_anim, "stop.N")))
        max_w = float(np.max(np.sqrt(col(r_anim, "sphere.w_a[1]")**2 + col(r_anim, "sphere.w_a[2]")**2 + col(r_anim, "sphere.w_a[3]")**2)))
        assert dE < 2e-5 and max_N > 50.0 and max_w > 1.0, f"Bowl physics failed: dE={dE}, maxN={max_N}, maxW={max_w}"

        # Physical animate = false invariance on matched uniform time grid
        _, r_no, _ = build_and_run(td, "CurvedContactV1C.SpinningParaboloidBowl3D", "bowl3d_noanim", stop_time=2.0, intervals=500, animate=False, visxml=False)
        anim_diff = max(max_grid_diff(r_anim, r_no, f"sphere.r_0[{i}]", 2.0) for i in (1, 2, 3))
        assert anim_diff < 1e-6, f"animate=false invariance broken: {anim_diff}"

        # Live physical-visual lockstep under warm -override (NO rebuild!)
        a_new, b_new, H_new = 1.15, 0.40, 0.80
        _, r_ov, _ = build_and_run(
            td, "CurvedContactV1C.SpinningParaboloidBowl3D", "bowl3d",
            stop_time=2.0, intervals=500, overrides={"aCurv": a_new, "bCurv": b_new, "rimHeight": H_new},
        )
        # Verify BOTH physics spec AND ParaboloidView scaling updated in exact lockstep!
        assert abs(r_ov[-1]["port.spec.a"] - a_new) < 1e-12 and abs(r_ov[-1]["port.spec.b"] - b_new) < 1e-12
        assert abs(r_ov[-1]["bowlView.rx"] - math.sqrt(H_new / a_new)) < 1e-12
        assert abs(r_ov[-1]["bowlView.ry"] - math.sqrt(H_new / b_new)) < 1e-12
        assert abs(r_ov[-1]["bowlView.rimHeight"] - H_new) < 1e-12
        Eb_ov = col(r_ov, "E_balance")
        dE_ov = float(np.max(np.abs(Eb_ov - Eb_ov[0])))
        z_shift = abs(r_ov[-1]["sphere.r_0[3]"] - r_anim[-1]["sphere.r_0[3]"])
        assert dE_ov < 2e-5 and z_shift > 0.02

        print(f"  [PASS] 3a Physics: maxN={max_N:.0f} N, max|w|={max_w:.2f} rad/s, dE_bal={dE:.2e} J, animate=false diff={anim_diff:.1e}")
        print(
            f"  [PASS] 3b Live warm -override lockstep (a=0.45->1.15, b=0.85->0.40, H=0.55->0.80): "
            f"rx={r_ov[-1]['bowlView.rx']:.4f}, ry={r_ov[-1]['bowlView.ry']:.4f}, dE_ov={dE_ov:.2e} J, |dz|={z_shift:.4f} m"
        )


def suite_4_banked_circular_vgroove() -> None:
    print("\n4. BankedCircularVGroove3D (3-D Periodic Banked V-Groove + 2 Colliding Spheres + Live Lockstep)")
    with tempfile.TemporaryDirectory(prefix="v1c_vg3d_") as tmp:
        td = Path(tmp)
        _, r_anim, _ = build_and_run(td, "CurvedContactV1C.BankedCircularVGroove3D", "vg3d", stop_time=1.6, intervals=400, animate=True, visxml=True)
        vis_xml = (td / "vg3d_visual.xml").read_text(encoding="utf-8")
        assert "unit_vgroove_ring.stl" in vis_xml, "unit_vgroove_ring.stl missing from _visual.xml"

        Et = col(r_anim, "E_tot")
        dE = float(np.max(np.abs(Et - Et[0])))
        y1 = col(r_anim, "sphere1.r_0[2]")
        assert np.min(y1) < 0.0 and np.max(y1) > 0.0, "Sphere 1 did not cross periodic u=+-pi seam!"
        exits = sum(r_anim[-1][k] for k in ("s1Out.exitEnergyLost", "s1In.exitEnergyLost", "s2Out.exitEnergyLost", "s2In.exitEnergyLost"))
        max_pair_f = float(np.max(np.abs(col(r_anim, "pairGap.f"))))
        mean_out = float(np.mean(col(r_anim, "s1Out.N")[20:]))
        mean_in = float(np.mean(col(r_anim, "s1In.N")[20:]))
        assert exits == 0.0 and dE < 2e-5 and max_pair_f > 50.0 and mean_out > mean_in + 0.5, (
            f"V-groove failed: exits={exits}, dE={dE}, pairF={max_pair_f}, out={mean_out}, in={mean_in}"
        )

        # Physical animate = false invariance on matched uniform time grid
        _, r_no, _ = build_and_run(td, "CurvedContactV1C.BankedCircularVGroove3D", "vg3d_noanim", stop_time=1.6, intervals=400, animate=False, visxml=False)
        anim_diff = max(max_grid_diff(r_anim, r_no, f"sphere1.r_0[{i}]", 1.6) for i in (1, 2, 3))
        assert anim_diff < 1e-6, f"animate=false invariance broken: {anim_diff}"

        # Live physical-visual lockstep under warm -override (NO rebuild!)
        Rc_new, alpha_new = 1.35, 0.80
        _, r_ov, _ = build_and_run(
            td, "CurvedContactV1C.BankedCircularVGroove3D", "vg3d",
            stop_time=1.6, intervals=400, overrides={"Rc": Rc_new, "alpha": alpha_new},
        )
        assert abs(r_ov[-1]["g1.Rc"] - Rc_new) < 1e-12 and abs(r_ov[-1]["g1.alpha"] - alpha_new) < 1e-12
        assert abs(r_ov[-1]["grooveView.Rc"] - Rc_new) < 1e-12 and abs(r_ov[-1]["grooveView.alpha"] - alpha_new) < 1e-12
        assert abs(r_ov[-1]["zSeat"] - 0.08 / math.cos(alpha_new)) < 1e-12
        Et_ov = col(r_ov, "E_tot")
        dE_ov = float(np.max(np.abs(Et_ov - Et_ov[0])))
        r_shift = abs(math.hypot(r_ov[-1]["sphere1.r_0[1]"], r_ov[-1]["sphere1.r_0[2]"]) - math.hypot(r_anim[-1]["sphere1.r_0[1]"], r_anim[-1]["sphere1.r_0[2]"]))
        assert dE_ov < 2e-5 and r_shift > 0.25

        print(
            f"  [PASS] 4a Physics: seam exitLost=0, pairF={max_pair_f:.0f} N, mean outerN={mean_out:.2f} > innerN={mean_in:.2f} N, "
            f"dE={dE:.2e} J, animate=false diff={anim_diff:.1e}"
        )
        print(
            f"  [PASS] 4b Live warm -override lockstep (Rc=1.0->1.35, alpha=0.6->0.80): "
            f"zSeat={r_ov[-1]['zSeat']:.4f} m, dE_ov={dE_ov:.2e} J, |drho|={r_shift:.4f} m"
        )


def main() -> None:
    free_gb = shutil.disk_usage("C:/").free / (1024**3)
    print(f"Pre-flight C: free = {free_gb:.2f} GiB (>= 15 GiB guardrail)")
    assert free_gb >= 15.0, f"Low disk space on C: ({free_gb:.2f} GiB)"
    suite_1_stl_pipeline_and_fidelity()
    suite_2_spline_roller_coaster()
    suite_3_spinning_paraboloid_bowl()
    suite_4_banked_circular_vgroove()
    print("\nALL MILESTONE v1-C QUALIFICATION CHECKS PASSED (0 generated bytes retained).")


if __name__ == "__main__":
    main()
