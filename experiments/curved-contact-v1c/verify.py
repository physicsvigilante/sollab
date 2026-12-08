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
import xml.etree.ElementTree as ET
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


def resolve_visxml_shapes(xml_path: Path, rows: list[dict[str, float]]) -> dict[str, dict[str, np.ndarray]]:
    """Resolve _visual.xml + MAT rows using exact OpenModelica Visualization.cpp + Quick3DScene.cpp math.

    Every non-CAD primitive (box, sphere, cylinder, cone, pipe, spring) extends along local +Z
    (lengthDirection) from 0 to length, so its rendered geometric center is origin + 0.5*length*e_l_world.
    """
    n = len(rows)
    root = ET.parse(xml_path).getroot()
    out: dict[str, dict[str, np.ndarray]] = {}

    def eval_attr(node: ET.Element) -> np.ndarray:
        txt = (node.text or "").strip()
        if node.tag == "cref":
            return col(rows, txt)
        if node.tag in ("exp", "enum"):
            return np.full(n, float(txt), dtype=float)
        if node.tag == "bconst":
            return np.full(n, 1.0 if txt.lower() == "true" else 0.0, dtype=float)
        raise ValueError(f"Unsupported visxml node <{node.tag}>{txt}</{node.tag}>")

    def eval_field(elem: ET.Element, tag: str, count: int) -> np.ndarray:
        ch = list(elem.find(tag))
        assert len(ch) == count, f"{elem.findtext('ident')}.{tag}: expected {count}, got {len(ch)}"
        return np.column_stack([eval_attr(c) for c in ch])

    for elem in root:
        if elem.tag != "shape":
            continue
        ident = (elem.findtext("ident") or "").strip()
        raw_type = (elem.findtext("type") or "").strip()
        is_cad = raw_type.lower().startswith(("modelica://", "file://")) or raw_type.lower().endswith(
            (".stl", ".obj", ".dxf", ".3ds")
        )
        T = eval_field(elem, "T", 9).reshape(n, 3, 3)
        r = eval_field(elem, "r", 3)
        r_shape = eval_field(elem, "r_shape", 3)
        l_dir = eval_field(elem, "lengthDir", 3)
        w_dir = eval_field(elem, "widthDir", 3)
        length = eval_field(elem, "length", 1)[:, 0]
        width = eval_field(elem, "width", 1)[:, 0]
        height = eval_field(elem, "height", 1)[:, 0]

        origin = r + np.einsum("ni,nij->nj", r_shape, T)
        ln = np.linalg.norm(l_dir, axis=1)
        e1 = np.where((ln < 1e-10)[:, None], np.array([1.0, 0.0, 0.0]), l_dir / np.maximum(ln, 1e-10)[:, None])
        nz = np.cross(e1, w_dir)
        par = np.sum(nz * nz, axis=1) <= 1e-6
        ey_aux = w_dir.copy()
        ey_aux[par] = np.where((np.abs(e1[par, 0]) > 1e-6)[:, None], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0])
        c1 = np.cross(e1, ey_aux)
        c1_u = c1 / np.maximum(np.linalg.norm(c1, axis=1), 1e-13)[:, None]
        e2 = np.cross(c1_u, e1)
        e3 = np.cross(e1, e2)
        # World-space length axis: e1_world = e1 @ T (row-vector convention matching Visualization.cpp)
        e1_w = np.einsum("ni,nij->nj", e1, T)
        e2_w = np.einsum("ni,nij->nj", e2, T)
        e3_w = np.einsum("ni,nij->nj", e3, T)
        center = origin if is_cad else origin + 0.5 * length[:, None] * e1_w
        out[ident] = {
            "type": raw_type,
            "is_cad": is_cad,
            "origin": origin,
            "center": center,
            "e1_world": e1_w,
            "e2_world": e2_w,
            "e3_world": e3_w,
            "length": length,
            "width": width,
            "height": height,
        }
    return out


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
    p_ship = REPO / "Sollab" / "Resources" / "Meshes" / "tracks" / "unit_paraboloid_rect.stl"
    v_ship = REPO / "Sollab" / "Resources" / "Meshes" / "tracks" / "unit_vgroove_ring.stl"
    s_ship = HERE / "CurvedContactV1C" / "meshes" / "spline_s_track.stl"
    with tempfile.TemporaryDirectory(prefix="v1c_stl_") as tmp:
        td = Path(tmp)
        p_tris = tm.build_unit_paraboloid_rect(n_xy=44, thickness=0.04)
        p_tmp = tm.write_stl(td / "p.stl", p_tris, header="Sollab rectangular unit paraboloid Z=X^2+Y^2 on [-1,1]^2 (tools/track_meshes.py)")
        assert p_tmp.read_bytes() == p_ship.read_bytes(), "unit_paraboloid_rect.stl not byte-identical!"
        assert tm.verify_watertight(p_tris)["watertight"]
        p_v_dev, p_mid_dev = tm.max_surface_facet_deviation(p_tris, lambda X, Y: X * X + Y * Y)
        assert p_v_dev < 1e-6 and p_mid_dev < 2e-3, f"Paraboloid rect deviation unexpectedly large: v={p_v_dev}, mid={p_mid_dev}"

        v_tris = tm.build_unit_vgroove_ring(n_u=96, half_width_ratio=0.25, thickness=0.035)
        v_tmp = tm.write_stl(td / "v.stl", v_tris, header="Sollab unit V-groove ring Z=|R-1| w=0.25 (tools/track_meshes.py)")
        assert v_tmp.read_bytes() == v_ship.read_bytes(), "unit_vgroove_ring.stl not byte-identical!"
        assert tm.verify_watertight(v_tris)["watertight"]
        v_v_dev, v_mid_dev = tm.max_surface_facet_deviation(v_tris, lambda X, Y: abs(math.hypot(X, Y) - 1.0))
        assert v_v_dev < 1e-6 and v_mid_dev < 2e-3, f"V-groove ring deviation unexpectedly large: v={v_v_dev}, mid={v_mid_dev}"

        s_tmp, s_audit, s_dev = gm.build_spline_track_stl(td / "s.stl")
        assert s_tmp.read_bytes() == s_ship.read_bytes(), "spline_s_track.stl not byte-identical!"
        assert s_audit["watertight"] and s_dev < 1e-4

        # 1b: Periodic closed planar ring + symmetric S-inflection + exhausted-budget strict ValueError witness!
        def eval_circle(u: float):
            return (math.cos(u), math.sin(u), -math.sin(u), math.cos(u), -math.cos(u), -math.sin(u))

        c_tris, c_us = tm.extrude_planar_curve(eval_circle, -math.pi, math.pi, side=1.0, periodic=True, max_chord_err=1e-4)
        c_aud = tm.verify_watertight(c_tris)
        assert c_aud["watertight"], f"Periodic planar ring not watertight: {c_aud}"

        # Exhausted max_depth with unmet sampled chord/angle criteria MUST fail loudly (strict=True default)!
        raised_exhausted = False
        try:
            tm.sample_curve_derivative_bounded(eval_circle, 0.0, math.pi / 2.0, min_segs=1, max_depth=1, max_chord_err=1e-4)
        except ValueError:
            raised_exhausted = True
        assert raised_exhausted, "sample_curve_derivative_bounded failed to raise ValueError on exhausted max_depth!"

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

    # 1c: Vertex-exact affine fidelity + BowlGhostContact corner domain match (X,Y in [-1,1]^2, corners at Z=2)
    p_verts = read_stl_vertices(p_ship)
    max_X = max(abs(v[0]) for v in p_verts)
    max_Y = max(abs(v[1]) for v in p_verts)
    max_Z = max(v[2] for v in p_verts)
    assert abs(max_X - 1.0) < 1e-6 and abs(max_Y - 1.0) < 1e-6 and abs(max_Z - 2.0) < 1e-5, (
        f"Rectangular paraboloid domain mismatch: max=({max_X}, {max_Y}, {max_Z})"
    )
    # Corner point (0.95, 0.95) satisfies X^2+Y^2 = 1.805 > 1 (ghost under circular STL) yet lies INSIDE [-1,1]^2!
    has_corner_support = any(v[0] > 0.95 and v[1] > 0.95 and v[2] > 1.80 for v in p_verts)
    assert has_corner_support, "Rectangular paraboloid mesh missing corner support around (0.95, 0.95)"
    for a, b, H in [(0.45, 0.85, 0.55), (1.25, 0.35, 0.80)]:
        sx, sy, sz = math.sqrt(H / a), math.sqrt(H / b), H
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
        f"  [PASS] 1a Shipped meshes deterministic & watertight (paraboloid_rect={p_ship.stat().st_size/1e3:.1f} kB mid_dev={p_mid_dev:.2e}, "
        f"vgroove={v_ship.stat().st_size/1e3:.1f} kB mid_dev={v_mid_dev:.2e}, spline={s_ship.stat().st_size/1e3:.1f} kB dev={s_dev:.2e} m)"
    )
    print(f"  [PASS] 1b Periodic ring + S-inflection (dev={s_inf_dev:.2e} m) + strict max_depth ValueError + open 3-D flank")
    print("  [PASS] 1c Vertex-exact affine fidelity (< 1e-6 m) + rectangular paraboloid corner coverage (0 ghost corners)")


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
        assert dE < 5e-5, f"Energy ledger drift {dE}"
        assert max_sp1 > 10.0 and max_ca1 > 10.0 and max_ca2 > 10.0 and max_pair > 20.0 and max_cart > 0.05, (
            f"Expected multi-feature + pair + recoil engagement: sp1={max_sp1}, ca1={max_ca1}, ca2={max_ca2}, pair={max_pair}, cart={max_cart}"
        )

        t_arr = col(r_anim, "time")
        sp1_N = col(r_anim, "s1Spline.N")
        ca1_N = col(r_anim, "s1Catch.N")
        sp1_gap = col(r_anim, "b1Spline.gap")
        ca1_gap = col(r_anim, "b1Catch.gap")
        sp1_av = col(r_anim, "b1Spline.available")
        ca1_av = col(r_anim, "b1Catch.available")

        # Verify unique feature ownership: real force-free parabolic flight interval between spline lip and catch bowl!
        last_spline_idx = int(np.nonzero(sp1_N > 0.0)[0][-1])
        first_catch_idx = int(np.nonzero(ca1_N > 0.0)[0][0])
        assert first_catch_idx > last_spline_idx + 10, (
            f"Expected flight-separated features, got last_spline_idx={last_spline_idx}, first_catch_idx={first_catch_idx}"
        )
        # Strict open-air flight window between last spline load and first catch-bowl touch (excluding boundary event rows)
        flight_sl = slice(last_spline_idx + 2, first_catch_idx - 1)
        dt_flight = float(t_arr[first_catch_idx - 1] - t_arr[last_spline_idx + 2])
        assert dt_flight > 0.10, f"Force-free flight interval too short: {dt_flight:.3f} s"
        assert float(np.max(sp1_N[flight_sl])) == 0.0 and float(np.max(ca1_N[flight_sl])) == 0.0
        # Over the open-air gap, ball 1 is clear of any available feature (gap > 0 wherever available)
        avail_sp_fl = sp1_av[flight_sl] > 0.5
        avail_ca_fl = ca1_av[flight_sl] > 0.5
        if np.any(avail_sp_fl):
            assert float(np.min(sp1_gap[flight_sl][avail_sp_fl])) > 0.0, f"min sp1_gap={np.min(sp1_gap[flight_sl][avail_sp_fl])}"
        if np.any(avail_ca_fl):
            assert float(np.min(ca1_gap[flight_sl][avail_ca_fl])) > 0.0, f"min ca1_gap={np.min(ca1_gap[flight_sl][avail_ca_fl])}"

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
            stop_time=2.0, intervals=500, overrides={"vLaunch": 1.8, "mu": 0.08},
        )
        ov_shift = max_grid_diff(r_ov, r_anim, "ball1.r[1]", 2.0)
        assert ov_shift > 0.05, f"Warm override ineffective: {ov_shift}"

        # Probe 5a: Single continuous 3-span C^2 CubicSpline2D support (one port, one law, zero seams)
        sp3_mo = td / "Continuous3SpanSpline.mo"
        sp3_mo.write_text(
            """model Continuous3SpanSpline
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;
  import G = Sollab.Mechanics.Geometry;
  inner PM.PlanarWorld planarWorld(constantGravity={0, -9.81}, enableAnimation=false);
  PM.Parts.Fixed fixed(r={0, 0});
  PM.Parts.Body disk(m=1.0, I=0.0032,
    r(start={0.2, 1.05}, each fixed=true), v(start={1.0, 0.0}, each fixed=true),
    phi(start=0.0, fixed=true), w(start=0.0, fixed=true), animate=false);
  // Exact C^2 3-span parabola y = 0.25*(x - 1.5)^2 on [0,1], [1,2], [2,3]
  final parameter G.CubicSpline2D.Spec spec = G.CubicSpline2D.Spec(
    nSpans = 3,
    uKnots = {0.0, 1.0, 2.0, 3.0},
    Bx = {{0.0, 1.0/3.0, 2.0/3.0, 1.0}, {1.0, 4.0/3.0, 5.0/3.0, 2.0}, {2.0, 7.0/3.0, 8.0/3.0, 3.0}},
    By = {{0.5625, 0.3125, 0.1458333333333333, 0.0625},
          {0.0625, -0.0208333333333333, -0.0208333333333333, 0.0625},
          {0.0625, 0.1458333333333333, 0.3125, 0.5625}},
    side = 1.0);
  SM.PlanarCurvePort port(redeclare package Geom = G.CubicSpline2D, spec = spec, R = 0.08);
  SM.CompliantStop1D stop(c = 4e4, d = 20.0, useAvailable = true);
  Real E_tot = 0.5*disk.m*(disk.v*disk.v) + 0.5*disk.I*disk.w^2 + disk.m*9.81*disk.r[2]
             + stop.storedEnergy + stop.heat + stop.exitEnergyLost;
equation
  connect(fixed.frame, port.track);
  connect(disk.frame_a, port.disk);
  connect(port.normal, stop.flange);
  connect(port.available, stop.available);
end Continuous3SpanSpline;
""",
            encoding="utf-8",
        )
        sub_tmp = td / "tmp_sp3"
        sub_tmp.mkdir(exist_ok=True)
        env = nt.environment()
        env["TEMP"] = str(sub_tmp)
        env["TMP"] = str(sub_tmp)
        mos3 = td / "sp3.mos"
        mos3.write_text(
            "\n".join([
                'loadModel(Modelica, {"4.1.0"});',
                f'loadFile("{PM_PKG}");',
                f'loadFile("{SOLLAB_PKG}");',
                f'loadFile("{sp3_mo.as_posix()}");',
                'simulate(Continuous3SpanSpline, stopTime=1.4, numberOfIntervals=500, tolerance=1e-8, fileNamePrefix="sp3", outputFormat="mat");',
                "getErrorString();",
            ]),
            encoding="utf-8",
        )
        p3 = subprocess.run([str(OMC), str(mos3)], cwd=str(td), env=env, capture_output=True, text=True, timeout=180)
        assert p3.returncode == 0 and "The simulation finished successfully." in (p3.stdout + p3.stderr), p3.stdout[-1000:]
        r_sp3 = nt.load_mat(td / "sp3_res.mat")
        x_sp3 = col(r_sp3, "disk.r[1]")
        dE_sp3 = float(np.max(np.abs(col(r_sp3, "E_tot") - r_sp3[0]["E_tot"])))
        assert float(np.min(x_sp3)) < 0.5 and float(np.max(x_sp3)) > 2.2 and r_sp3[-1]["stop.exitEnergyLost"] == 0.0 and dE_sp3 < 2e-5

        print(
            f"  [PASS] 2a Ski-jump physics: flight dt={dt_flight:.3f} s (force-free), dPx={dPx:.2e} N.s, dE={dE:.2e} J, "
            f"splineN={max_sp1:.0f} N, catchN={max_ca2:.0f} N, pairN={max_pair:.0f} N, |cart_x|={max_cart:.3f} m"
        )
        print(
            f"  [PASS] 2b Visuals, override & 3-span C^2 continuous spline: animate=false diff={anim_diff:.1e}, "
            f"warm -override |dx1|={ov_shift:.3f} m, 3-span dE={dE_sp3:.2e} J (x in [{np.min(x_sp3):.2f}, {np.max(x_sp3):.2f}])"
        )


def suite_3_spinning_paraboloid_bowl() -> None:
    print("\n3. SpinningParaboloidBowl3D (3-D Rotating Elliptic Bowl + Live Affine-Scaled ParaboloidView)")
    with tempfile.TemporaryDirectory(prefix="v1c_bowl3d_") as tmp:
        td = Path(tmp)
        _, r_anim, _ = build_and_run(td, "CurvedContactV1C.SpinningParaboloidBowl3D", "bowl3d", stop_time=2.0, intervals=500, animate=True, visxml=True)
        vis_xml = (td / "bowl3d_visual.xml").read_text(encoding="utf-8")
        assert "unit_paraboloid_rect.stl" in vis_xml, "unit_paraboloid_rect.stl missing from _visual.xml"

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
            stop_time=2.0, intervals=500, overrides={"aCurv": a_new, "bCurv": b_new, "heightScale": H_new},
        )
        # Verify BOTH physics spec AND ParaboloidView scaling updated in exact lockstep!
        assert abs(r_ov[-1]["port.spec.a"] - a_new) < 1e-12 and abs(r_ov[-1]["port.spec.b"] - b_new) < 1e-12
        assert abs(r_ov[-1]["bowlView.uMaxMatch"] - math.sqrt(H_new / a_new)) < 1e-12
        assert abs(r_ov[-1]["bowlView.vMaxMatch"] - math.sqrt(H_new / b_new)) < 1e-12
        assert abs(r_ov[-1]["bowlView.heightScale"] - H_new) < 1e-12
        Eb_ov = col(r_ov, "E_balance")
        dE_ov = float(np.max(np.abs(Eb_ov - Eb_ov[0])))
        z_shift = abs(r_ov[-1]["sphere.r_0[3]"] - r_anim[-1]["sphere.r_0[3]"])
        assert dE_ov < 2e-5 and z_shift > 0.02

        # Rendered-vs-physical geometry qualification (default + warm -override) using exact OpenModelica
        # Visualization.cpp + Quick3DScene.cpp shape-origin conventions!
        def check_bowl_visual_parity(rows: list[dict[str, float]], tag: str) -> float:
            sh = resolve_visxml_shapes(td / "bowl3d_visual.xml", rows)
            r_sph = np.column_stack([col(rows, "sphere.r_0[1]"), col(rows, "sphere.r_0[2]"), col(rows, "sphere.r_0[3]")])
            ang = col(rows, "bowlAngle")
            u_max = col(rows, "bowlView.uMaxMatch")
            v_max = col(rows, "bowlView.vMaxMatch")
            h_sc = col(rows, "bowlView.heightScale")
            r_rad = col(rows, "R")
            e_ball = float(np.max(np.linalg.norm(sh["sphereView.ball"]["center"] - r_sph, axis=1)))
            e_b1 = float(np.max(np.linalg.norm(sh["sphereView.band1"]["center"] - r_sph, axis=1)))
            e_b2 = float(np.max(np.linalg.norm(sh["sphereView.band2"]["center"] - r_sph, axis=1)))
            e_dia = float(np.max(np.abs(sh["sphereView.ball"]["length"] - 2.0 * r_rad)))
            tgt_pos = np.column_stack([u_max * np.cos(ang), u_max * np.sin(ang), h_sc])
            tgt_neg = np.column_stack([-u_max * np.cos(ang), -u_max * np.sin(ang), h_sc])
            e_mp = float(np.max(np.linalg.norm(sh["bowlView.markPos"]["center"] - tgt_pos, axis=1)))
            e_mn = float(np.max(np.linalg.norm(sh["bowlView.markNeg"]["center"] - tgt_neg, axis=1)))
            e_bowl_orig = float(np.max(np.linalg.norm(sh["bowlView.bowl"]["origin"], axis=1)))
            e_bowl_sc = max(
                float(np.max(np.abs(sh["bowlView.bowl"]["length"] - u_max))),
                float(np.max(np.abs(sh["bowlView.bowl"]["width"] - v_max))),
                float(np.max(np.abs(sh["bowlView.bowl"]["height"] - h_sc))),
            )
            e_max = max(e_ball, e_b1, e_b2, e_dia, e_mp, e_mn, e_bowl_orig, e_bowl_sc)
            assert e_max < 1e-12, (
                f"Rendered-vs-physical mismatch ({tag}): ball={e_ball:.3e}, band1={e_b1:.3e}, band2={e_b2:.3e}, "
                f"dia={e_dia:.3e}, markPos={e_mp:.3e}, markNeg={e_mn:.3e}, bowlOrig={e_bowl_orig:.3e}, bowlSc={e_bowl_sc:.3e}"
            )
            return e_max

        vis_err_def = check_bowl_visual_parity(r_anim, "default")
        vis_err_ov = check_bowl_visual_parity(r_ov, "override")

        # Probe 7b: Dynamic BowlGhostContact witness — corner (0.90*rx, 0.90*ry) where (u/rx)^2+(v/ry)^2 = 1.62 > 1
        # is physically supported (available=true, N>10) AND visibly inside rectangular ParaboloidView,
        # whereas outside-rectangle (1.10*rx, 0.0) has available=false and N==0!
        bg_mo = td / "BowlCornerAudit.mo"
        bg_mo.write_text(
            """model BowlCornerAudit
  import MB = Modelica.Mechanics.MultiBody;
  import SM = Sollab.Mechanics;
  import G = Sollab.Mechanics.Geometry;
  final parameter Real a = 0.45, b = 0.85, H = 0.55;
  final parameter Real rx = sqrt(H/a), ry = sqrt(H/b);
  final parameter Real uIn = 0.90*rx, vIn = 0.90*ry;
  final parameter Real zIn = a*uIn^2 + b*vIn^2;
  inner MB.World world(g=9.81, n={0, 0, -1}, enableAnimation=false);
  MB.Parts.Fixed fixed(r={0, 0, 0});
  MB.Parts.Body sIn(m=1.0, I_11=0.002, I_22=0.002, I_33=0.002,
    r_0(start={uIn, vIn, zIn + 0.14}, each fixed=true), v_0(start={0, 0, 0}, each fixed=true),
    angles_fixed=true, w_0_fixed=true, enforceStates=true, animation=false);
  MB.Parts.Body sOut(m=1.0, I_11=0.002, I_22=0.002, I_33=0.002,
    r_0(start={1.10*rx, 0.0, 0.65}, each fixed=true), v_0(start={0, 0, 0}, each fixed=true),
    angles_fixed=true, w_0_fixed=true, enforceStates=true, animation=false);
  final parameter G.Paraboloid3D.Spec spec = G.Paraboloid3D.Spec(a=a, b=b, uMin=-rx, uMax=rx, vMin=-ry, vMax=ry);
  SM.SphereSurfacePort pIn(redeclare package Geom = G.Paraboloid3D, spec=spec, R=0.06, mu=0.0);
  SM.SphereSurfacePort pOut(redeclare package Geom = G.Paraboloid3D, spec=spec, R=0.06, mu=0.0);
  SM.CompliantStop1D stIn(c=4e4, d=40.0, useAvailable=true);
  SM.CompliantStop1D stOut(c=4e4, d=40.0, useAvailable=true);
equation
  connect(fixed.frame_b, pIn.surface); connect(sIn.frame_a, pIn.sphere);
  connect(pIn.normal, stIn.flange); connect(pIn.available, stIn.available);
  connect(fixed.frame_b, pOut.surface); connect(sOut.frame_a, pOut.sphere);
  connect(pOut.normal, stOut.flange); connect(pOut.available, stOut.available);
end BowlCornerAudit;
""",
            encoding="utf-8",
        )
        sub_tmp = td / "tmp_bg"
        sub_tmp.mkdir(exist_ok=True)
        env = nt.environment()
        env["TEMP"] = str(sub_tmp)
        env["TMP"] = str(sub_tmp)
        mos_bg = td / "bg.mos"
        mos_bg.write_text(
            "\n".join([
                'loadModel(Modelica, {"4.1.0"});',
                f'loadFile("{SOLLAB_PKG}");',
                f'loadFile("{bg_mo.as_posix()}");',
                'simulate(BowlCornerAudit, stopTime=0.15, numberOfIntervals=150, tolerance=1e-8, fileNamePrefix="bg", outputFormat="mat");',
                "getErrorString();",
            ]),
            encoding="utf-8",
        )
        p_bg = subprocess.run([str(OMC), str(mos_bg)], cwd=str(td), env=env, capture_output=True, text=True, timeout=180)
        assert p_bg.returncode == 0 and "The simulation finished successfully." in (p_bg.stdout + p_bg.stderr), p_bg.stdout[-1000:]
        r_bg = nt.load_mat(td / "bg_res.mat")
        assert float(np.max(col(r_bg, "stIn.N"))) > 10.0 and float(np.min(col(r_bg, "pIn.available"))) > 0.5
        assert float(np.max(col(r_bg, "stOut.N"))) == 0.0 and float(np.max(col(r_bg, "pOut.available"))) < 0.5

        print(f"  [PASS] 3a Physics: maxN={max_N:.0f} N, max|w|={max_w:.2f} rad/s, dE_bal={dE:.2e} J, animate=false diff={anim_diff:.1e}")
        print(
            f"  [PASS] 3b Live warm -override lockstep (a=0.45->1.15, b=0.85->0.40, H=0.55->0.80): "
            f"uMax={r_ov[-1]['bowlView.uMaxMatch']:.4f}, vMax={r_ov[-1]['bowlView.vMaxMatch']:.4f}, dE_ov={dE_ov:.2e} J, |dz|={z_shift:.4f} m"
        )
        print(f"  [PASS] 3c BowlGhostContact resolved: corner (0.9rx,0.9ry) supported (maxN={np.max(col(r_bg, 'stIn.N')):.0f} N) & inside rect STL; outside (1.1rx,0) available=false")
        print(f"  [PASS] 3d Rendered-vs-physical geometry parity (SphereView + ParaboloidView): max_err default={vis_err_def:.2e} m, override={vis_err_ov:.2e} m")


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

        def check_vgroove_visual_parity(rows: list[dict[str, float]], tag: str) -> float:
            sh = resolve_visxml_shapes(td / "vg3d_visual.xml", rows)
            r1 = np.column_stack([col(rows, "sphere1.r_0[1]"), col(rows, "sphere1.r_0[2]"), col(rows, "sphere1.r_0[3]")])
            r2 = np.column_stack([col(rows, "sphere2.r_0[1]"), col(rows, "sphere2.r_0[2]"), col(rows, "sphere2.r_0[3]")])
            rc_arr = col(rows, "grooveView.Rc")
            al_arr = col(rows, "grooveView.alpha")
            e1 = max(float(np.max(np.linalg.norm(sh[f"view1.{p}"]["center"] - r1, axis=1))) for p in ("ball", "band1", "band2"))
            e2 = max(float(np.max(np.linalg.norm(sh[f"view2.{p}"]["center"] - r2, axis=1))) for p in ("ball", "band1", "band2"))
            d_vis = np.linalg.norm(sh["view1.ball"]["center"] - sh["view2.ball"]["center"], axis=1)
            e_pair = float(np.max(np.abs(d_vis - col(rows, "pairGap.s_rel"))))
            e_ring = max(
                float(np.max(np.linalg.norm(sh["grooveView.ring"]["origin"], axis=1))),
                float(np.max(np.abs(sh["grooveView.ring"]["length"] - rc_arr))),
                float(np.max(np.abs(sh["grooveView.ring"]["width"] - rc_arr))),
                float(np.max(np.abs(sh["grooveView.ring"]["height"] - rc_arr * np.tan(al_arr)))),
            )
            e_max = max(e1, e2, e_pair, e_ring)
            assert e_max < 1e-12, f"V-groove visual parity mismatch ({tag}): v1={e1:.3e}, v2={e2:.3e}, pair={e_pair:.3e}, ring={e_ring:.3e}"
            return e_max

        vg_vis_def = check_vgroove_visual_parity(r_anim, "default")
        vg_vis_ov = check_vgroove_visual_parity(r_ov, "override")

        print(
            f"  [PASS] 4a Physics: seam exitLost=0, pairF={max_pair_f:.0f} N, mean outerN={mean_out:.2f} > innerN={mean_in:.2f} N, "
            f"dE={dE:.2e} J, animate=false diff={anim_diff:.1e}"
        )
        print(
            f"  [PASS] 4b Live warm -override lockstep (Rc=1.0->1.35, alpha=0.6->0.80): "
            f"zSeat={r_ov[-1]['zSeat']:.4f} m, dE_ov={dE_ov:.2e} J, |drho|={r_shift:.4f} m"
        )
        print(
            f"  [PASS] 4c Rendered-vs-physical geometry parity (2x SphereView + CircularVGrooveView): "
            f"max_err default={vg_vis_def:.2e} m, override={vg_vis_ov:.2e} m"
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
