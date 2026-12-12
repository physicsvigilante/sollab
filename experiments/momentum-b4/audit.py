"""Independent scientific regression for stationary planar fitting loads (Phase B4).

Exposes ``audit(run)`` using the ``run(name, tag, end, step, refuse='', **params)``
interface from ``experiments/reservoir-b3/cases.py``. Every probe sets all twelve
scalar ``Probe`` parameters explicitly and verifies outputs ``(Fx, Fy, M)`` against
an alternate virtual-work / control-volume surface-quadrature derivation with
explicit exterior ambient pressure cancellation, plus independent geometric
(tangent-intersection, parallel-axis, SO(2)/O(2), and origin-shift) invariants.
"""

import math

import numpy as np

PARAMS = (
    "rate",
    "rho",
    "A1",
    "A2",
    "p1",
    "p2",
    "alpha",
    "beta",
    "x1",
    "y1",
    "x2",
    "y2",
)


def _pack(**kw):
    """Validate and freeze all twelve explicit Probe parameters as finite floats."""
    if set(kw) != set(PARAMS):
        missing = sorted(set(PARAMS) - set(kw))
        extra = sorted(set(kw) - set(PARAMS))
        raise ValueError(f"Probe parameter mismatch: missing={missing}, extra={extra}")
    packed = {name: float(kw[name]) for name in PARAMS}
    for name, val in packed.items():
        if not math.isfinite(val):
            raise ValueError(f"Non-finite parameter {name}={val!r}")
    return packed


def _cross2(a, b):
    """Planar z-component cross product a_x b_y - a_y b_x."""
    return float(a[0] * b[1] - a[1] * b[0])


def _virtual_work_load(p, p_amb=101325.0, n_quad=8):
    """Alternate derivation via virtual work over circular port faces.

    Evaluates the steady Reynolds-transport momentum and absolute-pressure flux
    integral over the wetted inner control volume separately from the uniform
    exterior ambient-pressure load on the outer wall (transformed to port
    integrals via Gauss's divergence theorem using div(delta_u) = 0 for every
    rigid virtual velocity field). Integrates across each circular normal
    section using Gauss-Chebyshev quadrature of the second kind.
    """
    j = np.arange(1, n_quad + 1, dtype=float)
    theta = j * math.pi / (n_quad + 1)
    xi = np.cos(theta)
    w = (math.pi / (n_quad + 1)) * (np.sin(theta) ** 2)

    w_inner = np.zeros(3, dtype=float)
    w_outer = np.zeros(3, dtype=float)

    ports = (
        (p["A1"], p["p1"], p["alpha"], p["x1"], p["y1"], -1.0),
        (p["A2"], p["p2"], p["beta"], p["x2"], p["y2"], +1.0),
    )
    for area, p_gauge, angle, cx, cy, normal_sign in ports:
        e_vec = np.array([math.cos(angle), math.sin(angle)], dtype=float)
        n_hat = normal_sign * e_vec
        t_hat = np.array([-n_hat[1], n_hat[0]], dtype=float)

        radius = math.sqrt(area / math.pi)
        ds = 2.0 * (radius**2) * w
        assert abs(float(np.sum(ds)) - area) < 1e-14 * area

        pts = (
            np.array([cx, cy], dtype=float)[None, :]
            + (radius * xi)[:, None] * t_hat[None, :]
        )
        vel = (p["rate"] / (p["rho"] * area)) * e_vec
        vn = float(np.dot(vel, n_hat))

        q_inner = p["rho"] * vel * vn + (p_amb + p_gauge) * n_hat
        q_outer = p_amb * n_hat

        du_fields = (
            np.tile(np.array([1.0, 0.0], dtype=float), (n_quad, 1)),
            np.tile(np.array([0.0, 1.0], dtype=float), (n_quad, 1)),
            np.column_stack((-pts[:, 1], pts[:, 0])),
        )
        for idx, du in enumerate(du_fields):
            w_inner[idx] -= float(np.sum(ds * (du @ q_inner)))
            w_outer[idx] += float(np.sum(ds * (du @ q_outer)))

    return w_inner + w_outer


def _tangent_intersection(p):
    """Solve for the unique intersection of non-parallel inlet and outlet axes."""
    e1 = np.array([math.cos(p["alpha"]), math.sin(p["alpha"])], dtype=float)
    e2 = np.array([math.cos(p["beta"]), math.sin(p["beta"])], dtype=float)
    r1 = np.array([p["x1"], p["y1"]], dtype=float)
    r2 = np.array([p["x2"], p["y2"]], dtype=float)
    lam1, lam2 = np.linalg.solve(np.column_stack((e1, -e2)), r2 - r1)
    apex = r1 + float(lam1) * e1
    assert float(np.linalg.norm(apex - (r2 + float(lam2) * e2))) < 1e-12
    return apex


def audit(run):
    """Run independent scientific regression checks on Probe via ``run``."""
    tol = 1e-10
    end = 0.1
    step = 0.02
    seen = set()
    summary = {}

    def probe(tag, params, check_apex=False):
        assert tag.startswith("audit") and tag.isalnum() and tag not in seen, tag
        seen.add(tag)

        t, y, m = run("Probe", tag, end, step, **params)
        fx = y("Fx")
        fy = y("Fy")
        mom = y("M")
        assert (
            len(t) >= 2
            and np.isfinite(fx).all()
            and np.isfinite(fy).all()
            and np.isfinite(mom).all()
        )

        ref = _virtual_work_load(params, p_amb=101325.0)
        ref_alt_amb = _virtual_work_load(params, p_amb=250000.0)
        amb_err = float(np.max(np.abs(ref - ref_alt_amb)))
        assert amb_err < 1e-11, (tag, amb_err)

        err_fx = float(np.max(np.abs(fx - ref[0])))
        err_fy = float(np.max(np.abs(fy - ref[1])))
        err_m = float(np.max(np.abs(mom - ref[2])))
        max_err = max(err_fx, err_fy, err_m)
        drift = max(float(np.ptp(fx)), float(np.ptp(fy)), float(np.ptp(mom)))
        assert max_err < tol and drift < tol, (tag, err_fx, err_fy, err_m, drift)

        m.update(
            Fx=float(fx[-1]),
            Fy=float(fy[-1]),
            M=float(mom[-1]),
            ref=[float(ref[0]), float(ref[1]), float(ref[2])],
            maxError=max_err,
            ambientCheck=amb_err,
            drift=drift,
        )

        if check_apex:
            apex = _tangent_intersection(params)
            apex_err = float(np.max(np.abs(mom - (apex[0] * fy - apex[1] * fx))))
            assert apex_err < tol, (tag, apex_err)
            m["apex"] = [float(apex[0]), float(apex[1])]
            m["apexMomentError"] = apex_err

        val = np.array([float(fx[-1]), float(fy[-1]), float(mom[-1])], dtype=float)
        summary[tag] = m
        return val, m

    # 1. Core unequal-area converging oblique bend with positive exit gauge pressure.
    base = _pack(
        rate=1.2,
        rho=1000.0,
        A1=6.0e-4,
        A2=3.0e-4,
        p1=33500.0,
        p2=25000.0,
        alpha=0.25,
        beta=1.95,
        x1=-0.07,
        y1=0.04,
        x2=0.09,
        y2=0.13,
    )
    e1 = np.array([math.cos(base["alpha"]), math.sin(base["alpha"])], dtype=float)
    e2 = np.array([math.cos(base["beta"]), math.sin(base["beta"])], dtype=float)
    r1 = np.array([base["x1"], base["y1"]], dtype=float)
    r2 = np.array([base["x2"], base["y2"]], dtype=float)

    base_val, base_m = probe("auditUnequalBend", base, check_apex=True)
    # Counterexample gap: dropping exit gauge or assuming V2 = V1 errs by > 2 N.
    v1_base = base["rate"] / (base["rho"] * base["A1"])
    naive_eqv = (base["A1"] * base["p1"] + base["rate"] * v1_base) * e1 - (
        base["A2"] * base["p2"] + base["rate"] * v1_base
    ) * e2
    naive_no_p2 = _virtual_work_load(_pack(**{**base, "p2": 0.0}))[:2]
    base_m["counterexampleGaps"] = {
        "dropExitGaugeN": float(np.linalg.norm(base_val[:2] - naive_no_p2)),
        "equalVelocityN": float(np.linalg.norm(base_val[:2] - naive_eqv)),
    }
    assert base_m["counterexampleGaps"]["dropExitGaugeN"] > 5.0
    assert base_m["counterexampleGaps"]["equalVelocityN"] > 2.0

    # 2. Uniform gauge pressure shift (dp unchanged; vector load and moment must change).
    dp_shift = 18000.0
    shifted = _pack(
        **{**base, "p1": base["p1"] + dp_shift, "p2": base["p2"] + dp_shift}
    )
    shift_val, shift_m = probe("auditPressureShift", shifted, check_apex=True)
    df_shift = dp_shift * (base["A1"] * e1 - base["A2"] * e2)
    dm_shift = dp_shift * (_cross2(r1, base["A1"] * e1) - _cross2(r2, base["A2"] * e2))
    shift_err = max(
        float(np.max(np.abs((shift_val[:2] - base_val[:2]) - df_shift))),
        abs((shift_val[2] - base_val[2]) - dm_shift),
    )
    shift_m["pressureShiftLawError"] = shift_err
    shift_m["pressureShiftForceNorm"] = float(
        np.linalg.norm(shift_val[:2] - base_val[:2])
    )
    assert shift_err < tol and shift_m["pressureShiftForceNorm"] > 5.0

    # 3. Isolated exit gauge pressure sensitivity (p2 = 0 vs p2 = 25 kPa at fixed p1).
    vented = _pack(**{**base, "p2": 0.0})
    vented_val, vented_m = probe("auditExitZero", vented, check_apex=True)
    df_exit = -base["A2"] * base["p2"] * e2
    dm_exit = -_cross2(r2, base["A2"] * base["p2"] * e2)
    exit_err = max(
        float(np.max(np.abs((base_val[:2] - vented_val[:2]) - df_exit))),
        abs((base_val[2] - vented_val[2]) - dm_exit),
    )
    vented_m["exitGaugeLawError"] = exit_err
    assert exit_err < tol and float(np.linalg.norm(base_val[:2] - vented_val[:2])) > 5.0

    # 4. Counterexample: zero pressure drop (p1 = p2 > 0) on an unequal-area 90 deg arc bend
    # about the arc centre falsifies the equal-area arc-centre shortcut M_C = R A dp = 0.
    zero_drop = _pack(
        rate=1.0,
        rho=1000.0,
        A1=5.0e-4,
        A2=2.5e-4,
        p1=20000.0,
        p2=20000.0,
        alpha=0.0,
        beta=math.pi / 2.0,
        x1=0.0,
        y1=-0.08,
        x2=0.08,
        y2=0.0,
    )
    zd_val, zd_m = probe("auditZeroDropBend", zero_drop, check_apex=True)
    assert abs(zd_val[0] - 12.0) < tol
    assert abs(zd_val[1] + 9.0) < tol
    assert abs(zd_val[2] - 0.24) < tol and abs(zd_val[2]) > 0.2
    zd_m["equalAreaArcCenterShortcutGapNm"] = abs(float(zd_val[2]) - 0.0)

    # 5. Unequal-area diverging (diffuser) clockwise bend with pressure recovery (p2 > p1 > 0)
    # and non-1000 density.
    diffuser = _pack(
        rate=1.4,
        rho=998.0,
        A1=2.5e-4,
        A2=6.25e-4,
        p1=12000.0,
        p2=21000.0,
        alpha=0.4,
        beta=-0.85,
        x1=-0.05,
        y1=-0.03,
        x2=0.11,
        y2=-0.08,
    )
    v1_d = diffuser["rate"] / (diffuser["rho"] * diffuser["A1"])
    v2_d = diffuser["rate"] / (diffuser["rho"] * diffuser["A2"])
    # Forward flow with positive total head loss despite static pressure recovery.
    assert diffuser["p2"] > diffuser["p1"] > 0.0
    assert (diffuser["p1"] + 0.5 * diffuser["rho"] * v1_d**2) > (
        diffuser["p2"] + 0.5 * diffuser["rho"] * v2_d**2
    )
    probe("auditDiffuserBend", diffuser, check_apex=True)

    # 6. Origin translation invariance of force and exact moment-transfer theorem.
    delta_o = np.array([0.13, -0.09], dtype=float)
    translated = _pack(
        **{
            **base,
            "x1": base["x1"] - delta_o[0],
            "y1": base["y1"] - delta_o[1],
            "x2": base["x2"] - delta_o[0],
            "y2": base["y2"] - delta_o[1],
        }
    )
    tr_val, tr_m = probe("auditTranslate", translated, check_apex=True)
    tr_err = max(
        float(np.max(np.abs(tr_val[:2] - base_val[:2]))),
        abs(tr_val[2] - (base_val[2] - _cross2(delta_o, base_val[:2]))),
    )
    tr_m["translationLawError"] = tr_err
    assert tr_err < tol

    # 7. Moment vanishes at the tangent-intersection point even for unequal areas and p2 > 0.
    apex = _tangent_intersection(base)
    at_apex = _pack(
        **{
            **base,
            "x1": base["x1"] - apex[0],
            "y1": base["y1"] - apex[1],
            "x2": base["x2"] - apex[0],
            "y2": base["y2"] - apex[1],
        }
    )
    apex_val, apex_m = probe("auditMomentApex", at_apex, check_apex=True)
    assert float(np.max(np.abs(apex_val[:2] - base_val[:2]))) < tol
    assert abs(apex_val[2]) < tol and abs(base_val[2]) > 1.0
    apex_m["zeroMomentResidual"] = abs(float(apex_val[2]))

    # 8. Exact moment sign reversal across the line of action (origin shifted to 2 * apex).
    flipped = _pack(
        **{
            **base,
            "x1": base["x1"] - 2.0 * apex[0],
            "y1": base["y1"] - 2.0 * apex[1],
            "x2": base["x2"] - 2.0 * apex[0],
            "y2": base["y2"] - 2.0 * apex[1],
        }
    )
    flip_val, flip_m = probe("auditMomentFlip", flipped, check_apex=True)
    flip_err = max(
        float(np.max(np.abs(flip_val[:2] - base_val[:2]))),
        abs(flip_val[2] + base_val[2]),
    )
    flip_m["signFlipError"] = flip_err
    assert flip_err < tol and flip_val[2] * base_val[2] < -1.0

    # 9. SO(2) rigid rotation equivariance of force and invariance of moment.
    phi = 1.13
    c_phi, s_phi = math.cos(phi), math.sin(phi)
    rot = np.array([[c_phi, -s_phi], [s_phi, c_phi]], dtype=float)
    r1_rot = rot @ r1
    r2_rot = rot @ r2
    rotated = _pack(
        **{
            **base,
            "alpha": base["alpha"] + phi,
            "beta": base["beta"] + phi,
            "x1": r1_rot[0],
            "y1": r1_rot[1],
            "x2": r2_rot[0],
            "y2": r2_rot[1],
        }
    )
    rot_val, rot_m = probe("auditRotate", rotated, check_apex=True)
    rot_err = max(
        float(np.max(np.abs(rot_val[:2] - (rot @ base_val[:2])))),
        abs(rot_val[2] - base_val[2]),
    )
    rot_m["rotationEquivarianceError"] = rot_err
    assert rot_err < tol

    # 10. O(2) mirror reflection across the x-axis (pseudoscalar moment changes sign).
    reflected = _pack(
        **{
            **base,
            "alpha": -base["alpha"],
            "beta": -base["beta"],
            "y1": -base["y1"],
            "y2": -base["y2"],
        }
    )
    ref_val, ref_m = probe("auditReflect", reflected, check_apex=True)
    refl_err = max(
        abs(ref_val[0] - base_val[0]),
        abs(ref_val[1] + base_val[1]),
        abs(ref_val[2] + base_val[2]),
    )
    ref_m["reflectionEquivarianceError"] = refl_err
    assert refl_err < tol

    # 11. Counterexample: oblique offset S-bend with zero net force and nonzero pure couple.
    th_c = 0.6
    ec = np.array([math.cos(th_c), math.sin(th_c)], dtype=float)
    en = np.array([-math.sin(th_c), math.cos(th_c)], dtype=float)
    rc1 = -0.10 * ec - 0.04 * en
    rc2 = 0.10 * ec + 0.06 * en
    couple = _pack(
        rate=1.1,
        rho=850.0,
        A1=4.0e-4,
        A2=4.0e-4,
        p1=30000.0,
        p2=30000.0,
        alpha=th_c,
        beta=th_c,
        x1=rc1[0],
        y1=rc1[1],
        x2=rc2[0],
        y2=rc2[1],
    )
    cpl_val, cpl_m = probe("auditPureCouple", couple, check_apex=False)
    n_cpl = couple["A1"] * couple["p1"] + couple["rate"] ** 2 / (
        couple["rho"] * couple["A1"]
    )
    m_cpl = 0.10 * n_cpl
    assert float(np.linalg.norm(cpl_val[:2])) < tol
    assert abs(cpl_val[2] - m_cpl) < tol and abs(cpl_val[2]) > 1.0
    cpl_m["pureCoupleExpectedNm"] = m_cpl

    # 12. Counterexample: unequal-area oblique 180 deg U-turn with positive exit pressure
    # (anti-parallel axes, no tangent apex, nonzero moment despite symmetric port spacing).
    th_u = 0.35
    eu = np.array([math.cos(th_u), math.sin(th_u)], dtype=float)
    eun = np.array([-math.sin(th_u), math.cos(th_u)], dtype=float)
    ru1 = -0.06 * eun
    ru2 = 0.06 * eun
    ubend = _pack(
        rate=0.95,
        rho=1000.0,
        A1=5.0e-4,
        A2=2.0e-4,
        p1=29500.0,
        p2=18000.0,
        alpha=th_u,
        beta=th_u + math.pi,
        x1=ru1[0],
        y1=ru1[1],
        x2=ru2[0],
        y2=ru2[1],
    )
    u_val, u_m = probe("auditUnequalUBend", ubend, check_apex=False)
    n1_u = ubend["A1"] * ubend["p1"] + ubend["rate"] ** 2 / (ubend["rho"] * ubend["A1"])
    n2_u = ubend["A2"] * ubend["p2"] + ubend["rate"] ** 2 / (ubend["rho"] * ubend["A2"])
    u_err = max(
        float(np.max(np.abs(u_val[:2] - (n1_u + n2_u) * eu))),
        abs(u_val[2] - 0.06 * (n1_u - n2_u)),
    )
    u_m["parallelAxisError"] = u_err
    assert u_err < tol and abs(u_val[2]) > 0.4

    # 13. Counterexample: oblique unequal-area straight nozzle with positive exit pressure
    # (falsifies A1*(p1-p2) pressure thrust and verifies zero lateral force and lever-arm moment).
    th_s = -0.5
    es = np.array([math.cos(th_s), math.sin(th_s)], dtype=float)
    esn = np.array([-math.sin(th_s), math.cos(th_s)], dtype=float)
    rs1 = -0.04 * es + 0.05 * esn
    rs2 = 0.12 * es + 0.05 * esn
    nozzle = _pack(
        rate=1.5,
        rho=1000.0,
        A1=8.0e-4,
        A2=2.0e-4,
        p1=44000.0,
        p2=15000.0,
        alpha=th_s,
        beta=th_s,
        x1=rs1[0],
        y1=rs1[1],
        x2=rs2[0],
        y2=rs2[1],
    )
    noz_val, noz_m = probe("auditStraightNozzle", nozzle, check_apex=False)
    f_par = float(np.dot(noz_val[:2], es))
    f_perp = float(np.dot(noz_val[:2], esn))
    v1_s = nozzle["rate"] / (nozzle["rho"] * nozzle["A1"])
    v2_s = nozzle["rate"] / (nozzle["rho"] * nozzle["A2"])
    naive_dp_thrust = nozzle["A1"] * (nozzle["p1"] - nozzle["p2"]) + nozzle["rate"] * (
        v1_s - v2_s
    )
    assert abs(f_perp) < tol
    assert abs(noz_val[2] - (-0.05 * f_par)) < tol
    assert abs(f_par - naive_dp_thrust) > 5.0
    noz_m["dpOnlyCounterexampleGapN"] = abs(f_par - naive_dp_thrust)

    # 14-17. Domain validation refusals (negative mass rate, non-positive density or areas).
    for tag, bad in (
        ("auditRefuseRate", {"rate": -0.5}),
        ("auditRefuseRho", {"rho": 0.0}),
        ("auditRefuseA1", {"A1": -1.0e-4}),
        ("auditRefuseA2", {"A2": 0.0}),
    ):
        assert tag.startswith("audit") and tag.isalnum() and tag not in seen, tag
        seen.add(tag)
        run(
            "Probe",
            tag,
            end,
            step,
            "Positive rate, density and areas required",
            **_pack(**{**base, **bad}),
        )
        summary[tag] = {"refused": "LOG_ASSERT", "bad": bad}

    return summary
