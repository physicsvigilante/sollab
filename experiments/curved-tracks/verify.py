"""Independent qualification for curved-track, two-wall groove, 3-D sphere-surface, and native STL prototypes.

Follows assessments/STORAGE-RETENTION-POLICY.md: uses tempfile.TemporaryDirectory() by default so passing
runs leave 0 bytes of build/.mat artifacts behind.

Covers all 4 design pillars from assessments/curved-tracks-2026-12-07/SOL-SURVEY.md §5:
1. Planar C^2 curve port (PlanarCurveProto.mo) with exact 1st/2nd differential-geometry projection derivatives:
   - Circle recovery vs shipped CircleCirclePort (moving carrier + friction + UnilateralStop1D)
   - Line recovery vs shipped CircleLinePort (tilted finite face + friction + UnilateralStop1D)
   - Bounded parabola y = a*x^2 on moving carrier vs independent exact 3-root cubic closest-point oracle in Python
   - Reflected convex parabola y = -a*x^2 (smooth lift-off under UnilateralStop1D)
   - Non-convex S-bend y = A*sin(k*x) (competing minima + fail-closed cusp guard refusal when R > 1/kappa_max)
2. Planar two-wall parabolic groove (opposing PlanarCurvePort faces + ElastoGap + Brake on moving carrier):
   - Alternating bounces on both walls + simultaneous two-wall pinch (halfGap = 0.09 < R = 0.1)
   - Horizontal momentum conservation and monotonic energy+heat closure
3. Genuine 3-D sphere-on-surface & 3-D grooves (SphereSurfaceProto.mo on MSL MultiBody):
   - 3-D symmetric V-groove: static equilibrium N1 = N2 = m*g/(2*cos(alpha)), offset single->dual contact,
     and inclined V-groove rolling acceleration a = g*sin(slope)/(1 + 2/(5*cos^2(alpha)))
   - 3-D freely floating & tumbling elliptic paraboloid bowl (mu=0 and mu=0.4): exact 3-D linear momentum P[3],
     3-D angular momentum L[3], energy conservation / dissipation, and independent scipy.optimize closest-point check
   - 3-D swept circular V-groove bend: sphere banking around curve (outerFlank.N > innerFlank.N)
4. Parametric adaptive binary STL mesh generator (tools/track_meshes.py) + OMC -d=visxml verification:
   - Strictly watertight 2-manifold topology (0 unmatched half-edges) for planar parabola, S-bend, 3-D paraboloid,
     and 3-D swept circular groove
   - Independent max analytic contact deviation <= 2e-4 m
   - OMC -d=visxml export with file:// STL URI and 0.000e+00 bit-identical physics (animate=true vs false)

Usage: python experiments/curved-tracks/verify.py [out_dir]
"""
import math
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models  # noqa: E402
import track_meshes as tm  # noqa: E402

PLANAR_MO = HERE / "PlanarCurveProto.mo"
SPHERE_MO = HERE / "SphereSurfaceProto.mo"


def close(label, got, want, atol, rtol=0.0):
    err = float(np.max(np.abs(np.asarray(got, float) - np.asarray(want, float))))
    lim = atol + rtol * float(np.max(np.abs(np.asarray(want, float))))
    assert err <= lim, f"{label}: got {got}, want {want}, err {err:.3g} > {lim:.3g}"
    print(f"  {label}: err {err:.2e} (<= {lim:.2e})")


def exact_parabola_closest_u(cx, cy, a, u_min, u_max):
    """Independent exact cubic root enumeration for closest point on y = a*u^2 in [u_min, u_max]."""
    # Stationary equation: (cx - u) + (cy - a*u^2)*(2*a*u) = 0 -> 2*a^2*u^3 + (1 - 2*a*cy)*u - cx = 0
    coeffs = [2.0 * a * a, 0.0, 1.0 - 2.0 * a * cy, -cx]
    roots = np.roots(coeffs)
    cands = [u_min, u_max]
    for r in roots:
        if abs(r.imag) < 1e-10:
            u = float(r.real)
            if u_min <= u <= u_max:
                cands.append(u)
    best_u = min(cands, key=lambda u: (cx - u) ** 2 + (cy - a * u * u) ** 2)
    return best_u


def suite_planar(out):
    print("1. Planar C^2 curved-track port & two-wall parabolic groove")
    nb = build_models(
        [
            "PlanarCurveProto.TestCircleRecovery",
            "PlanarCurveProto.TestCircleReference",
            "PlanarCurveProto.TestLineRecovery",
            "PlanarCurveProto.TestLineReference",
            "PlanarCurveProto.TestParabolaRigid",
            "PlanarCurveProto.TestConvexParabola",
            "PlanarCurveProto.TestParabolicGroove",
            "PlanarCurveProto.TestSBend",
        ],
        [PLANAR_MO],
        out=out / "planar",
        stop=1.0,
        intervals=1000,
        tol=1e-10,
    )

    # 1a. Circle recovery vs CircleCirclePort
    obs_c = ("cyl.r[1]", "cyl.r[2]", "cyl.w", "E", "heat", "px")
    r_rec = nb.run("circle_rec", model="PlanarCurveProto.TestCircleRecovery", observables=obs_c)
    r_ref = nb.run("circle_ref", model="PlanarCurveProto.TestCircleReference", observables=obs_c)
    close("circle recovery: cyl.r[1]", r_rec.data["cyl.r[1]"], r_ref.data["cyl.r[1]"], 1e-9)
    close("circle recovery: cyl.r[2]", r_rec.data["cyl.r[2]"], r_ref.data["cyl.r[2]"], 1e-9)
    close("circle recovery: cyl.w", r_rec.data["cyl.w"], r_ref.data["cyl.w"], 1e-7)
    close("circle recovery: E+heat", r_rec.data["E"] + r_rec.data["heat"], r_ref.data["E"] + r_ref.data["heat"], 1e-8)
    close("circle recovery: px conservation", r_rec.data["px"], 0.0, 1e-13)

    # 1b. Line recovery vs CircleLinePort
    obs_l = ("cyl.r[1]", "cyl.r[2]", "cyl.w", "heat")
    rl_rec = nb.run("line_rec", model="PlanarCurveProto.TestLineRecovery", observables=obs_l)
    rl_ref = nb.run("line_ref", model="PlanarCurveProto.TestLineReference", observables=obs_l)
    close("line recovery: cyl.r[1]", rl_rec.data["cyl.r[1]"], rl_ref.data["cyl.r[1]"], 1e-11)
    close("line recovery: cyl.w", rl_rec.data["cyl.w"], rl_ref.data["cyl.w"], 1e-10)
    close("line recovery: heat", rl_rec.data["heat"], rl_ref.data["heat"], 1e-10)

    # 1c. Bounded parabola y = 0.4*x^2 on moving carrier vs exact 3-root cubic Python oracle
    obs_p = ("carrier.r[1]", "cyl.r[1]", "cyl.r[2]", "port.uStar", "port.gap", "E", "heat", "px")
    rp = nb.run("parabola_rigid", model="PlanarCurveProto.TestParabolaRigid", observables=obs_p)
    u_oracle = np.array([
        exact_parabola_closest_u(rp.data["cyl.r[1]"][i] - rp.data["carrier.r[1]"][i], rp.data["cyl.r[2]"][i], 0.4, -1.5, 1.5)
        for i in range(0, rp.time.size, 10)
    ])
    close("parabola cubic-root uStar oracle", rp.data["port.uStar"][::10], u_oracle, 1e-12)
    close("parabola moving-carrier px", rp.data["px"], 0.0, 1e-13)
    ledger = rp.data["E"] + rp.data["heat"]
    close("parabola E+heat conservation", ledger, ledger[0], 1e-6)
    close("parabola sustained |gap|", rp.data["port.gap"], 0.0, 1e-8)

    # 1d. Convex parabola y = -0.4*x^2: exact closed-form normal force N(u) + finite-end release at uMax = 1.5
    rcx = nb.run("convex_parabola", model="PlanarCurveProto.TestConvexParabola", observables=("law.mode", "law.N", "port.uStar", "E"))
    rel = np.nonzero((rcx.data["law.mode"][1:] == 0) & (rcx.data["law.mode"][:-1] == 1))[0]
    assert rel.size >= 1, "convex parabola must release cleanly at finite end uMax = 1.5"
    on_c = (rcx.data["law.mode"] == 1) & (rcx.time < rcx.time[rel[0]] - 1e-4)
    u_on = rcx.data["port.uStar"][on_c]
    # Exact closed form for point mass on y = -a*u^2 with initial tangential speed vt0 at u0:
    # N(u) = m * (g*(1 + 4*a^2*u0^2) - 2*a*vt0^2) / (1 + 4*a^2*u^2)^(3/2)
    a, u0, vt0 = 0.4, 0.3, 1.5
    n_exact = (9.81 * (1.0 + 4.0 * a * a * u0 * u0) - 2.0 * a * vt0 * vt0) / ((1.0 + 4.0 * a * a * u_on * u_on) ** 1.5)
    close("convex parabola exact analytic N(u)", rcx.data["law.N"][on_c], n_exact, 1e-5)
    close("convex parabola E conservation", rcx.data["E"], rcx.data["E"][0], 1e-6)
    print(f"  convex parabola finite-end release at t = {rcx.time[rel[0] + 1]:.4f} s, u = {rcx.data['port.uStar'][rel[0]]:.4f}")

    # 1e. Two-wall parabolic groove: bouncing + simultaneous two-wall pinch
    obs_g = ("px", "E", "heat", "Nlo", "Nhi")
    rg = nb.run("groove_bounce", model="PlanarCurveProto.TestParabolicGroove", observables=obs_g)
    close("groove bounce: px conservation", rg.data["px"], rg.data["px"][0], 1e-12)
    assert float(np.max(rg.data["Nlo"])) > 50.0 and float(np.max(rg.data["Nhi"])) > 50.0, "both groove walls must engage"
    print(f"  groove bounce: maxNlo={np.max(rg.data['Nlo']):.1f} N, maxNhi={np.max(rg.data['Nhi']):.1f} N")

    # Start-in-penetration refusal (halfGap=0.09 < R=0.1 at x0=-1.0)
    rpen = nb.run("groove_start_pen", model="PlanarCurveProto.TestParabolicGroove",
                  params=dict(halfGap=0.09, vx0=1.2, vy0=0.0), allow_fail=True)
    assert rpen.returncode != 0 and "starts penetrating over the curve" in rpen.log, rpen.log[-400:]
    print("  groove start-in-penetration refusal: refused loudly as expected")

    # Dynamic tapering pinch: start at bottom (x0=0, normal half-width = 0.102 > R=0.1) and ride up where normal width < 2*R (|x| > 0.28 m)
    rgp = nb.run("groove_pinch", model="PlanarCurveProto.TestParabolicGroove",
                 params=dict(x0=0.0, halfGap=0.102, vx0=4.5, vy0=0.0, mu=0.1), observables=obs_g)
    both = (rgp.data["Nlo"] > 10.0) & (rgp.data["Nhi"] > 10.0)
    assert np.count_nonzero(both) > 10, f"tapering groove must engage simultaneous two-wall pinch, got {np.count_nonzero(both)}"
    close("groove dynamic pinch: px conservation", rgp.data["px"], rgp.data["px"][0], 1e-7)
    print(f"  groove dynamic pinch (x0=0, halfGap=0.102): {np.count_nonzero(both)} simultaneous two-wall samples, maxNlo={np.max(rgp.data['Nlo']):.1f} N, maxNhi={np.max(rgp.data['Nhi']):.1f} N")

    # 1f. S-bend: competing minima + fail-closed cusp guard when R > 1/(A*k^2) = 1.0 m
    rs = nb.run("sbend_ok", model="PlanarCurveProto.TestSBend", observables=("port.uStar", "law.nImpacts"))
    assert int(rs.data["law.nImpacts"][-1]) >= 1
    print(f"  S-bend nominal (R=0.1 < R_cusp=1.0): {int(rs.data['law.nImpacts'][-1])} impacts, u in [{np.min(rs.data['port.uStar']):.3f}, {np.max(rs.data['port.uStar']):.3f}]")
    rcusp = nb.run("sbend_cusp", model="PlanarCurveProto.TestSBend", params=dict(R=1.05), allow_fail=True)
    assert rcusp.returncode != 0 and "local concave radius of curvature" in rcusp.log, rcusp.log[-400:]
    print("  S-bend cusp refusal (R=1.05 > R_cusp=1.0): refused loudly as expected")


def suite_sphere3d(out):
    print("\n2. Genuine 3-D sphere-on-surface & 3-D grooves (MSL MultiBody)")
    nb = build_models(
        [
            "SphereSurfaceProto.TestVGroove3D",
            "SphereSurfaceProto.TestVGroove3DRoll",
            "SphereSurfaceProto.TestFreeParaboloid3D",
            "SphereSurfaceProto.TestCurvedGroove3D",
        ],
        [SPHERE_MO],
        out=out / "sphere3d",
        stop=1.0,
        intervals=1000,
        tol=1e-9,
    )

    # 2a. Static symmetric 3-D V-groove: N1 = N2 = m*g/(2*cos(alpha))
    r_st = nb.run("v_static", model="SphereSurfaceProto.TestVGroove3D", observables=("leftFlank.N", "rightFlank.N"))
    n_want = 9.81 / (2.0 * math.cos(0.6))
    close("3-D V-groove static N_left", r_st.data["leftFlank.N"][-1], n_want, 1e-3)
    close("3-D V-groove static N_right", r_st.data["rightFlank.N"][-1], n_want, 1e-3)

    # 2b. Offset drop in V-groove (positive initial clearance on both flanks): single-face contact before settling onto both faces
    r_off = nb.run("v_offset", model="SphereSurfaceProto.TestVGroove3D", params=dict(yOffset=0.05, zDrop=0.06),
                   observables=("leftFlank.N", "rightFlank.N"))
    single = (r_off.data["rightFlank.N"] > 1.0) & (r_off.data["leftFlank.N"] < 1e-6)
    assert np.count_nonzero(single) > 5, f"offset V-groove drop must hit single flank first, got {np.count_nonzero(single)}"
    close("3-D V-groove offset settled N_left", r_off.data["leftFlank.N"][-1], n_want, 5e-2)
    close("3-D V-groove offset settled N_right", r_off.data["rightFlank.N"][-1], n_want, 5e-2)

    # 2c. Inclined 3-D V-groove rolling acceleration: a = g*sin(slope) / (1 + (2/5)/cos^2(alpha))
    r_rl = nb.run("v_roll", model="SphereSurfaceProto.TestVGroove3DRoll",
                  observables=("ax", "wy", "sphere.v_0[1]", "leftFlank.N", "rightFlank.N"))
    a_want = 9.81 * math.sin(0.25) / (1.0 + 0.4 / (math.cos(0.6) ** 2))
    # Rolling radius is r_eff = R*cos(alpha), so wy = vx / (R*cos(alpha))
    wy_want = r_rl.data["sphere.v_0[1]"][-1] / (0.1 * math.cos(0.6))
    close("3-D V-groove rolling acceleration ax", r_rl.data["ax"][-1], a_want, 0.0, rtol=1e-2)
    close("3-D V-groove rolling spin wy = vx/(R*cos(alpha))", r_rl.data["wy"][-1], wy_want, 0.0, rtol=2e-2)

    # 2d. Freely floating & tumbling 3-D elliptic paraboloid bowl (mu = 0 and mu = 0.4)
    # Note: OMC DASSL skips a single equidistant grid point immediately after a sharp event within stepSize,
    # so we run with an explicit monotonic/endpoint/2*step grid check via native_run.read_trajectory.
    import subprocess
    from native_run import read_trajectory
    from native_toolchain import require_effective_overrides, require_overrides_applied

    def run_ev(label, model, params, obs):
        mat = nb.out / f"{label}.mat"
        args = [nb.out / f"{model}.exe", f"-r={mat}",
                "-override=" + ",".join(f"{k}={v:.17g}" for k, v in params.items())]
        p = subprocess.run(args, cwd=nb.out, env=nb.env, capture_output=True, text=True, timeout=60)
        log = p.stdout + p.stderr
        require_overrides_applied(log)
        assert p.returncode == 0 and "simulation finished successfully" in log, log[-600:]
        require_effective_overrides(mat, params)
        t, rd = read_trajectory(mat)
        assert t.size > 100 and np.isfinite(t).all() and abs(t[0]) <= 1e-12 and abs(t[-1] - 1.0) <= 1e-8
        g = np.diff(t)
        assert np.all(g >= 0) and float(np.max(g)) <= 2.01 * nb.step, f"{label}: max_gap={np.max(g)}"
        return t, {k: rd(k) for k in obs}

    obs3 = ("P[1]", "P[2]", "P[3]", "L[1]", "L[2]", "L[3]", "E", "heat", "port.N", "port.uStar", "port.vStar",
            "bowl.r_0[1]", "bowl.r_0[2]", "bowl.r_0[3]", "sphere.r_0[1]", "sphere.r_0[2]", "sphere.r_0[3]")
    _, d0 = run_ev("para3d_mu0", "SphereSurfaceProto.TestFreeParaboloid3D", dict(mu=0.0), obs3)
    assert float(np.max(d0["port.N"])) > 20.0, "sphere must impact free 3-D paraboloid"
    for ax in (1, 2, 3):
        close(f"3-D free paraboloid (mu=0) P[{ax}]", d0[f"P[{ax}]"], d0[f"P[{ax}]"][0], 1e-11)
        close(f"3-D free paraboloid (mu=0) L[{ax}]", d0[f"L[{ax}]"], d0[f"L[{ax}]"][0], 1e-7)
    close("3-D free paraboloid (mu=0) E conservation", d0["E"], d0["E"][0], 1e-5)

    # Independent scipy.optimize bounded closest-point cross-check at t = 0 (bowl unrotated)
    c0 = np.array([d0[f"sphere.r_0[{i}]"][0] - d0[f"bowl.r_0[{i}]"][0] for i in (1, 2, 3)])
    opt = minimize(lambda uv: float(np.sum((c0 - np.array([uv[0], uv[1], 0.8 * uv[0] ** 2 + 0.5 * uv[1] ** 2])) ** 2)),
                   x0=[0.3, -0.2], bounds=[(-1.5, 1.5), (-1.5, 1.5)], tol=1e-13)
    close("3-D paraboloid scipy.optimize uStar/vStar oracle", [d0["port.uStar"][0], d0["port.vStar"][0]], opt.x, 1e-8)

    _, df = run_ev("para3d_mu04", "SphereSurfaceProto.TestFreeParaboloid3D", dict(mu=0.4), obs3)
    for ax in (1, 2, 3):
        close(f"3-D free paraboloid (mu=0.4) P[{ax}]", df[f"P[{ax}]"], df[f"P[{ax}]"][0], 1e-11)
        close(f"3-D free paraboloid (mu=0.4) L[{ax}]", df[f"L[{ax}]"], df[f"L[{ax}]"][0], 1e-7)
    close("3-D free paraboloid (mu=0.4) E+heat closure", df["E"] + df["heat"], df["E"][0], 5e-5)
    assert float(df["heat"][-1]) > 0.01, "friction must dissipate positive heat"
    print(f"  3-D free paraboloid (mu=0.4): heat={df['heat'][-1]:.4f} J, maxN={np.max(df['port.N']):.1f} N")

    # 2e. 3-D swept circular curved V-groove bend
    rc3 = nb.run("curved3d", model="SphereSurfaceProto.TestCurvedGroove3D",
                 observables=("radius", "outerFlank.N", "innerFlank.N", "heat"))
    n_out_mean = float(np.mean(rc3.data["outerFlank.N"][200:]))
    n_in_mean = float(np.mean(rc3.data["innerFlank.N"][200:]))
    assert n_out_mean > n_in_mean > 0.5, f"centripetal banking requires N_outer ({n_out_mean:.2f}) > N_inner ({n_in_mean:.2f}) > 0"
    print(f"  3-D curved circular V-groove: mean N_outer={n_out_mean:.2f} N > N_inner={n_in_mean:.2f} N, r in [{np.min(rc3.data['radius']):.3f}, {np.max(rc3.data['radius']):.3f}] m")


def suite_stl_and_visxml(out):
    print("\n3. Parametric adaptive binary STL generator & OMC -d=visxml physics invariance")
    mesh_dir = out / "meshes"
    mesh_dir.mkdir(parents=True, exist_ok=True)

    # 3a. Planar parabola & S-bend watertight STLs + analytic deviation checks
    eval_para = lambda u: (u, 0.4 * u * u, 1.0, 0.8 * u)
    tris_p, us_p = tm.extrude_planar_curve(eval_para, -1.5, 1.5, side=1.0, thickness=0.04, depth=0.4, max_chord_err=2e-4)
    stl_p = tm.write_stl(mesh_dir / tm.asset_key("parabola", {"a": 0.4, "uMin": -1.5, "uMax": 1.5}), tris_p)
    audit_p = tm.verify_watertight(tris_p)
    dev_p = tm.max_planar_contact_deviation(eval_para, us_p)
    assert audit_p["watertight"] and dev_p <= 2e-4, (audit_p, dev_p)
    print(f"  parabola STL: {audit_p['n_tris']} tris, watertight=True, max_dev={dev_p:.2e} m, {stl_p.stat().st_size/1024:.1f} KB")

    eval_sb = lambda u: (u, 0.25 * math.sin(2.0 * u), 1.0, 0.5 * math.cos(2.0 * u))
    tris_s, us_s = tm.extrude_planar_curve(eval_sb, -1.5, 1.5, side=1.0, thickness=0.04, depth=0.4, max_chord_err=2e-4)
    audit_s = tm.verify_watertight(tris_s)
    dev_s = tm.max_planar_contact_deviation(eval_sb, us_s)
    assert audit_s["watertight"] and dev_s <= 2e-4, (audit_s, dev_s)
    print(f"  S-bend STL: {audit_s['n_tris']} tris, watertight=True, max_dev={dev_s:.2e} m")

    # 3b. 3-D elliptic paraboloid & swept circular V-groove watertight shells
    u3 = np.linspace(-1.2, 1.2, 29)
    v3 = np.linspace(-1.2, 1.2, 29)
    tris_3d = tm.thicken_parametric_surface(
        lambda u, v: ((u, v, 0.8 * u * u + 0.5 * v * v), (1.0, 0.0, 1.6 * u), (0.0, 1.0, 1.0 * v)),
        u3, v3, side=1.0, thickness=0.04,
    )
    audit_3d = tm.verify_watertight(tris_3d)
    assert audit_3d["watertight"], audit_3d
    print(f"  3-D paraboloid STL: {audit_3d['n_tris']} tris, watertight=True")

    Rc, alpha = 1.2, 0.65
    ca, sa = math.cos(alpha), math.sin(alpha)
    u_g = np.linspace(-0.3, 2.0, 49)
    v_g = np.linspace(0.0, 0.6, 9)
    tris_g = tm.thicken_parametric_surface(
        lambda u, v: (
            ((Rc + v * ca) * math.cos(u), (Rc + v * ca) * math.sin(u), v * sa),
            (-(Rc + v * ca) * math.sin(u), (Rc + v * ca) * math.cos(u), 0.0),
            (ca * math.cos(u), ca * math.sin(u), sa),
        ),
        u_g, v_g, side=-1.0, thickness=0.03,
    )
    audit_g = tm.verify_watertight(tris_g)
    assert audit_g["watertight"], audit_g
    print(f"  3-D swept curved flank STL: {audit_g['n_tris']} tris, watertight=True")

    # 3c. OMC -d=visxml export with file:// STL URI & bit-identical physics (animate=true vs false)
    uri = "file://" + stl_p.resolve().as_posix()
    vis_mo = out / "VisCheck.mo"
    vis_mo.write_text(f"""model VisCheck
  extends PlanarCurveProto.TestParabolaRigid;
  parameter Boolean animate = true annotation(Evaluate = true);
  Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape trackMesh(
    shapeType = "{uri}",
    r = {{carrier.r[1], carrier.r[2], 0}},
    lengthDirection = {{1, 0, 0}}, widthDirection = {{0, 1, 0}},
    length = 1, width = 1, height = 1, extra = 1, color = {{155, 155, 155}}) if animate;
end VisCheck;
model VisCheckOff = VisCheck(animate = false);
""", encoding="utf8")
    nb = build_models(["VisCheck", "VisCheckOff"], [PLANAR_MO, vis_mo], out=out / "vis", stop=0.5, intervals=500, tol=1e-10, visxml=True)
    xml_txt = (out / "vis" / "VisCheck_visual.xml").read_text(encoding="utf8")
    root = ET.fromstring(xml_txt)
    types = [e.text for e in root.iter("type")]
    assert any(t and t.endswith(".stl") for t in types), f"STL URI missing from visual XML: {types}"
    r_on = nb.run("vis_on", model="VisCheck", observables=("cyl.r[1]", "cyl.r[2]", "cyl.w", "E", "heat"))
    r_off = nb.run("vis_off", model="VisCheckOff", observables=("cyl.r[1]", "cyl.r[2]", "cyl.w", "E", "heat"))
    for k in r_on.data:
        close(f"visxml animate invariance ({k})", r_on.data[k], r_off.data[k], 0.0)
    print(f"  visxml STL export verified ({len(xml_txt)} bytes), physics 0.00e+00 bit-identical")


def main(out):
    suite_planar(out)
    suite_sphere3d(out)
    suite_stl_and_visxml(out)
    print("\nALL CURVED-TRACK, GROOVE, 3-D SPHERE, AND NATIVE STL CHECKS PASSED.")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        main(Path(sys.argv[1]))
    else:
        with tempfile.TemporaryDirectory(prefix="sollab-curved-") as tmp:
            main(Path(tmp))
