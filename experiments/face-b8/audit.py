"""Independent kinetic quadrature audit for ``Sollab.Fluids.freeMolecularFace``.

Exposes ``audit(run)`` using ``run('Probe', tag, 0.01, 0.005, **params)`` where
``y('total')``, ``y('extra')``, ``y('heat')``, and ``y('production')`` return
time-series arrays and ``m`` is the per-run metrics dictionary updated in place
with JSON-safe diagnostics.

Every test case is verified against first-principles monatomic Maxwell-Boltzmann
normal-velocity quadrature (without reusing the Modelica closed-form ``erf``/
``erfc``/``sinh`` expressions), including independent pointwise-non-negative
Boltzmann Kullback-Leibler (H-theorem) entropy-production quadrature.

Coverage:
- Species: helium (He), neon (Ne), argon (Ar), xenon (Xe).
- Surface accommodation: specular (``alpha = 0``), diffuse (``alpha = 1``), and
  mixed (``0 < alpha < 1``) convex combinations.
- Wall motion: static, receding, advancing, and extreme tails (``|z| = 4.99``).
- Thermal regimes: hot wall, cold wall, isothermal, and near-equilibrium.
- Physical invariants: detailed balance, specular thermal isolation, Graham mass
  scaling, full six-parameter dimensionless kinetic similarity, Maxwell linear
  accommodation blending, Casimir-Onsager antisymmetric reciprocity, and Second
  Law entropy production across both cross-coupled work/heating quadrants.
"""

import json
import math

import numpy as np
from scipy.integrate import quad

R = 8.31446261815324

M_HE = 0.004002602
M_NE = 0.0201797
M_AR = 0.039948
M_XE = 0.131293


def _thermal_speed(T, molar_mass):
    return math.sqrt(R * T / molar_mass)


def _phi(x):
    return math.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)


def _dphi(w, z):
    """Cancellation-free evaluation of phi(w - z) - phi(w)."""
    arg = w * z - 0.5 * z * z
    if abs(arg) < 0.5:
        return _phi(w) * math.expm1(arg)
    return _phi(w - z) - _phi(w)


def _kl_term(a, b, log_b_over_a):
    """Pointwise-non-negative KL integrand a * ln(a / b) + b - a >= 0."""
    if a == 0.0:
        return b
    if abs(log_b_over_a) < 1.0e-4:
        e = log_b_over_a
        return a * e * e * (
            0.5 + e * (1.0 / 6.0 + e * (1.0 / 24.0 + e / 120.0))
        )
    return b - a * (1.0 + log_b_over_a)


def _quad_pos(fn, splits):
    """Adaptive quadrature on [0, inf) with finite subintervals split first."""
    edges = [0.0] + sorted(set(float(x) for x in splits if x > 0.0))
    vals = []
    errs = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        v, e = quad(fn, lo, hi, epsabs=0.0, epsrel=1.0e-13, limit=200)
        vals.append(v)
        errs.append(e)
    scale = max(sum(abs(x) for x in vals), 1.0e-300)
    v, e = quad(
        fn,
        edges[-1],
        np.inf,
        epsabs=1.0e-15 * scale,
        epsrel=1.0e-13,
        limit=200,
    )
    vals.append(v)
    errs.append(e)
    total = float(sum(vals))
    err = float(sum(errs))
    return total, err


def _check_quad_err(val, est, scale):
    bound = max(1.0e-11 * abs(val), 1.0e-13 * scale, 1.0e-300)
    assert est <= bound, (val, est, scale)


def _kinetic_quad(p, T, Tw, molar_mass, A, u, alpha):
    """First-principles kinetic quadrature for (total, extra, heat, production).

    Integrates incident Maxwellian normal-speed fluxes over wall-frame speed
    c_n = b * w > 0, half-Maxwellian diffuse re-emission moments at Tw, and
    pointwise-non-negative microscopic Boltzmann KL divergences for specular
    reflection, diffuse wall thermalization, and gas-bath remixing.
    """
    b = _thermal_speed(T, molar_mass)
    z = u / b
    r = Tw / T
    s = math.sqrt(r)
    d = (Tw - T) / T

    pts_inc = [max(0.0, z), max(0.0, z) + 6.0, 6.0]
    i1, e_i1 = _quad_pos(lambda w: w * _phi(w - z), pts_inc)
    i2, e_i2 = _quad_pos(lambda w: (w * w) * _phi(w - z), pts_inc)
    _check_quad_err(i1, e_i1, i1)
    _check_quad_err(i2, e_i2, i2)

    # Half-Maxwellian diffuse re-emission moments in unit wall-speed y = c_n' / bw.
    emit_mom_unit, e_em = _quad_pos(
        lambda y: (y * y) * math.exp(-0.5 * y * y), [2.0, 6.0]
    )
    emit_en_unit, e_ee = _quad_pos(
        lambda y: (0.5 * y * y * y) * math.exp(-0.5 * y * y), [2.0, 6.0]
    )
    _check_quad_err(emit_mom_unit, e_em, 1.0)
    _check_quad_err(emit_en_unit, e_ee, 1.0)

    emit_mom = s * emit_mom_unit
    total = p * A * ((2.0 - alpha) * i2 + alpha * i1 * emit_mom)

    if abs(z) <= 0.5:
        pts_diff = [1.0, 4.0, 8.0]
        di1, e_di1 = _quad_pos(lambda w: w * _dphi(w, z), pts_diff)
        di2, e_di2 = _quad_pos(lambda w: (w * w) * _dphi(w, z), pts_diff)
        _check_quad_err(di1, e_di1, max(abs(z), 1.0e-300))
        _check_quad_err(di2, e_di2, max(abs(z), 1.0e-300))
        recoil = (
            emit_mom * di1
            + (emit_mom_unit / math.sqrt(2.0 * math.pi)) * d / (1.0 + s)
        )
        extra = p * A * ((2.0 - alpha) * di2 + alpha * recoil)
    else:
        di1 = None
        extra = total - p * A

    if alpha == 0.0:
        heat = 0.0
    elif abs(z) <= 0.5:
        pts_diff = [1.0, 4.0, 8.0]
        q_mech, e_qm = _quad_pos(
            lambda w: w * (0.5 * w * w - 1.0) * _dphi(w, z), pts_diff
        )
        _check_quad_err(q_mech, e_qm, max(abs(z), 1.0e-300))
        q_therm = ((emit_en_unit + 1.0) * d + (emit_en_unit - 1.0)) * i1
        heat = alpha * p * A * b * (q_mech - q_therm)
    else:
        emit_en_tot = (emit_en_unit + 1.0) * r
        q_val, e_qv = _quad_pos(
            lambda w: w * (0.5 * w * w + 1.0 - emit_en_tot) * _phi(w - z),
            pts_inc,
        )
        _check_quad_err(q_val, e_qv, max(abs(q_val), i1, abs(z) * i2))
        heat = alpha * p * A * b * q_val

    # Independent microscopic Boltzmann KL entropy production (H-theorem).
    if u == 0.0:
        sig_spec = 0.0
    else:
        def spec_kl(w):
            x = 2.0 * w * z
            a_val = _phi(w - z)
            if a_val == 0.0:
                return 0.0
            if abs(x) < 1.0e-4:
                return (
                    w
                    * a_val
                    * x
                    * x
                    * (0.5 - x * (1.0 / 6.0 - x * (1.0 / 24.0 - x / 120.0)))
                )
            return w * (_phi(w + z) - a_val * (1.0 - x))

        pts_spec = [max(0.0, z), max(0.0, -z), abs(z) + 6.0, 6.0]
        sig_spec, e_ss = _quad_pos(spec_kl, pts_spec)
        _check_quad_err(sig_spec, e_ss, max(sig_spec, 1.0e-300))

    if alpha == 0.0 or (u == 0.0 and Tw == T):
        sig_diff = 0.0
    else:
        c_w = math.sqrt(2.0 * math.pi) * i1 / r
        if di1 is not None:
            log_cw = math.log1p((math.sqrt(2.0 * math.pi) * di1 - d) / r)
        else:
            log_cw = math.log(c_w)
        pts_diff_kl = [
            max(0.0, z),
            max(0.0, -z),
            s,
            4.0 * s,
            abs(z) + 6.0,
            6.0,
        ]

        def wall_kl(w):
            a_val = _phi(w - z)
            b_val = c_w * _phi(w / s)
            log_ratio = (
                log_cw + 0.5 * (w * w) * (d / r) - w * z + 0.5 * z * z
            )
            return w * _kl_term(a_val, b_val, log_ratio)

        def mix_kl(w):
            a_val = c_w * _phi(w / s)
            b_val = _phi(w + z)
            log_ratio = (
                -log_cw - 0.5 * (w * w) * (d / r) - w * z - 0.5 * z * z
            )
            return w * _kl_term(a_val, b_val, log_ratio)

        s_wall_n, e_sw = _quad_pos(wall_kl, pts_diff_kl)
        s_mix_n, e_sm = _quad_pos(mix_kl, pts_diff_kl)
        s_trans = i1 * (d * d / r)
        sig_diff = s_wall_n + s_mix_n + s_trans
        _check_quad_err(s_wall_n, e_sw, max(sig_diff, 1.0e-300))
        _check_quad_err(s_mix_n, e_sm, max(sig_diff, 1.0e-300))

    production = (p * A * b / T) * ((1.0 - alpha) * sig_spec + alpha * sig_diff)
    return float(total), float(extra), float(heat), float(production)


def _rel(got, ref):
    return float(abs(got - ref) / abs(ref)) if ref != 0.0 else float(abs(got - ref))


def _norm_err(got, ref, scale):
    if abs(ref) > 1.0e-14 * scale:
        return float(abs(got - ref) / abs(ref))
    return float(abs(got - ref) / scale) if scale > 0.0 else float(abs(got - ref))


def audit(run):
    """Run independent kinetic quadrature qualification tests on ``Probe``."""
    seen = set()
    summary = {}
    records = {}

    def check_probe(
        tag,
        *,
        p,
        T,
        Tw,
        molarMass,
        A,
        u,
        alpha,
        rel_tol=1.0e-12,
        expect_zero_extra=False,
        expect_zero_heat=False,
        expect_zero_prod=False,
    ):
        assert tag.startswith("audit") and tag.isalnum() and tag not in seen, tag
        seen.add(tag)

        params = {
            "p": float(p),
            "T": float(T),
            "Tw": float(Tw),
            "molarMass": float(molarMass),
            "A": float(A),
            "u": float(u),
            "alpha": float(alpha),
        }
        t, y, m = run("Probe", tag, 0.01, 0.005, **params)
        assert len(t) >= 2 and np.isfinite(t).all(), tag

        vals = {}
        for key in ("total", "extra", "heat", "production"):
            arr = np.asarray(y(key), dtype=float)
            assert len(arr) == len(t) and np.isfinite(arr).all(), (tag, key)
            assert float(np.ptp(arr)) == 0.0, (tag, key, float(np.ptp(arr)))
            vals[key] = float(arr[0])

        total = vals["total"]
        extra = vals["extra"]
        heat = vals["heat"]
        production = vals["production"]

        # Basic physical and algebraic identities directly on model outputs.
        pA = params["p"] * params["A"]
        b = _thermal_speed(params["T"], params["molarMass"])
        z = params["u"] / b
        d = (params["Tw"] - params["T"]) / params["T"]

        assert total > 0.0, (tag, total)
        assert production >= 0.0, (tag, production)

        split_err = float(abs((total - extra) - pA) / pA)
        assert split_err < 1.0e-13, (tag, split_err)

        therm_term = -heat * d / params["Tw"]
        mech_term = extra * params["u"] / params["T"]
        prod_scale = max(abs(production), abs(therm_term), abs(mech_term), pA * b / params["T"])
        entropy_id_err = float(abs(production - (therm_term + mech_term)) / prod_scale)
        assert entropy_id_err < 1.0e-13, (tag, entropy_id_err)

        # Independent kinetic + Boltzmann KL quadrature comparison.
        ref_total, ref_extra, ref_heat, ref_prod = _kinetic_quad(
            params["p"],
            params["T"],
            params["Tw"],
            params["molarMass"],
            params["A"],
            params["u"],
            params["alpha"],
        )

        err_total = _rel(total, ref_total)
        err_extra = _norm_err(extra, ref_extra, pA)
        err_heat = _norm_err(heat, ref_heat, max(params["alpha"] * pA * b, 1.0e-300))
        err_prod = _norm_err(production, ref_prod, pA * b / params["T"])

        assert err_total < rel_tol, (tag, "total", err_total, total, ref_total)
        assert err_extra < rel_tol, (tag, "extra", err_extra, extra, ref_extra)
        assert err_heat < rel_tol, (tag, "heat", err_heat, heat, ref_heat)
        assert err_prod < rel_tol, (tag, "production", err_prod, production, ref_prod)

        if expect_zero_extra:
            assert abs(extra) <= 1.0e-15 * pA, (tag, extra)
        if expect_zero_heat:
            assert heat == 0.0, (tag, heat)
        if expect_zero_prod:
            assert abs(production) <= 1.0e-15 * (pA * b / params["T"]), (tag, production)
        else:
            assert production > 0.0, (tag, production)

        m.update(
            params=params,
            z=float(z),
            TwOverT=float(params["Tw"] / params["T"]),
            total=total,
            extra=extra,
            heat=heat,
            production=production,
            relErrTotal=err_total,
            errExtra=err_extra,
            errHeat=err_heat,
            errProduction=err_prod,
            splitErr=split_err,
            entropyIdentityErr=entropy_id_err,
        )
        summary[tag] = m
        records[tag] = {
            "params": params,
            "b": b,
            "z": z,
            "total": total,
            "extra": extra,
            "heat": heat,
            "production": production,
            "thermTerm": float(therm_term),
            "mechTerm": float(mech_term),
            "m": m,
        }
        return records[tag]

    # ------------------------------------------------------------------
    # 1. Detailed balance and specular thermal isolation (3 cases)
    # ------------------------------------------------------------------
    db_diff = check_probe(
        "auditDbDiffuse",
        p=1.0,
        T=300.0,
        Tw=300.0,
        molarMass=M_AR,
        A=1.0e-8,
        u=0.0,
        alpha=1.0,
        expect_zero_extra=True,
        expect_zero_heat=True,
        expect_zero_prod=True,
    )
    assert _rel(db_diff["total"], 1.0e-8) < 1.0e-14

    db_mix = check_probe(
        "auditDbMixed",
        p=2.5,
        T=450.0,
        Tw=450.0,
        molarMass=M_NE,
        A=2.0e-7,
        u=0.0,
        alpha=0.45,
        expect_zero_extra=True,
        expect_zero_heat=True,
        expect_zero_prod=True,
    )
    assert _rel(db_mix["total"], 5.0e-7) < 1.0e-14

    # Stationary specular wall with large Tw/T = 4: zero heat, zero recoil, zero entropy.
    spec_iso = check_probe(
        "auditSpecStaticHot",
        p=1.2,
        T=300.0,
        Tw=1200.0,
        molarMass=M_HE,
        A=1.0e-8,
        u=0.0,
        alpha=0.0,
        expect_zero_extra=True,
        expect_zero_heat=True,
        expect_zero_prod=True,
    )
    assert _rel(spec_iso["total"], 1.2e-8) < 1.0e-14
    spec_iso["m"]["detailedBalanceCheck"] = {
        "staticPressureRelErr": _rel(spec_iso["total"], 1.2e-8),
        "exactThermalIsolation": bool(
            spec_iso["heat"] == 0.0
            and spec_iso["extra"] == 0.0
            and spec_iso["production"] == 0.0
        ),
    }

    # ------------------------------------------------------------------
    # 2. Four monatomic species (He, Ne, Ar, Xe): Graham scaling & hot/cold walls
    # ------------------------------------------------------------------
    species_static = {}
    for label, tag, mass in (
        ("He", "auditHeHotStatic", M_HE),
        ("Ne", "auditNeHotStatic", M_NE),
        ("Ar", "auditArHotStatic", M_AR),
        ("Xe", "auditXeHotStatic", M_XE),
    ):
        rec = check_probe(
            tag,
            p=1.0,
            T=300.0,
            Tw=1200.0,
            molarMass=mass,
            A=1.0e-8,
            u=0.0,
            alpha=1.0,
        )
        # Stationary diffuse wall at Tw/T = 4: total = 1.5 pA, extra = +0.5 pA, heat < 0.
        assert _rel(rec["total"], 1.5e-8) < 1.0e-13
        assert _rel(rec["extra"], 0.5e-8) < 1.0e-13
        assert rec["heat"] < 0.0 and rec["production"] > 0.0
        species_static[label] = rec

    he_ref = species_static["He"]
    for label, mass in (("Ne", M_NE), ("Ar", M_AR), ("Xe", M_XE)):
        rec = species_static[label]
        graham = math.sqrt(M_HE / mass)
        f_err = _rel(rec["extra"], he_ref["extra"])
        q_err = _rel(rec["heat"] / he_ref["heat"], graham)
        s_err = _rel(rec["production"] / he_ref["production"], graham)
        assert f_err < 1.0e-13 and q_err < 1.0e-13 and s_err < 1.0e-13, (
            label,
            f_err,
            q_err,
            s_err,
        )
        rec["m"]["grahamScalingVsHe"] = {
            "expectedSpeedRatio": float(graham),
            "forceInvarianceErr": f_err,
            "heatScalingErr": q_err,
            "entropyScalingErr": s_err,
        }

    # Cold stationary diffuse wall (Tw/T = 0.5): extra < 0, heat > 0, production > 0.
    cold_static = check_probe(
        "auditArColdStatic",
        p=1.0,
        T=300.0,
        Tw=150.0,
        molarMass=M_AR,
        A=1.0e-8,
        u=0.0,
        alpha=1.0,
    )
    expected_cold_extra = 0.5e-8 * (math.sqrt(0.5) - 1.0)
    assert cold_static["extra"] < 0.0 and cold_static["heat"] > 0.0
    assert _rel(cold_static["extra"], expected_cold_extra) < 1.0e-13
    cold_static["m"]["coldRecoilRelErr"] = _rel(cold_static["extra"], expected_cold_extra)

    # ------------------------------------------------------------------
    # 3. Specular / diffuse / mixed convex-combination linearity (3 cases)
    # ------------------------------------------------------------------
    b_ne_350 = _thermal_speed(350.0, M_NE)
    u_blend = 0.8 * b_ne_350
    alpha_blend = 0.37

    mix_spec = check_probe(
        "auditMixSpec",
        p=1.8,
        T=350.0,
        Tw=700.0,
        molarMass=M_NE,
        A=5.0e-8,
        u=u_blend,
        alpha=0.0,
        expect_zero_heat=True,
    )
    assert mix_spec["extra"] > 0.0 and mix_spec["production"] > 0.0

    mix_diff = check_probe(
        "auditMixDiff",
        p=1.8,
        T=350.0,
        Tw=700.0,
        molarMass=M_NE,
        A=5.0e-8,
        u=u_blend,
        alpha=1.0,
    )
    mix_blend = check_probe(
        "auditMixBlend",
        p=1.8,
        T=350.0,
        Tw=700.0,
        molarMass=M_NE,
        A=5.0e-8,
        u=u_blend,
        alpha=alpha_blend,
    )

    blend_errs = {}
    for key in ("total", "extra", "heat", "production"):
        expected = (1.0 - alpha_blend) * mix_spec[key] + alpha_blend * mix_diff[key]
        err = _rel(mix_blend[key], expected)
        assert err < 1.0e-13, (key, err)
        blend_errs[key] = err
    mix_blend["m"]["convexBlendErrors"] = blend_errs

    # ------------------------------------------------------------------
    # 4. Receding, advancing, isothermal-moving, and extreme tails (6 cases)
    # ------------------------------------------------------------------
    # Specular receding (Xe): heat = 0, extra < 0, u < 0 => extra * u / T > 0.
    spec_rec = check_probe(
        "auditSpecRecede",
        p=0.8,
        T=320.0,
        Tw=900.0,
        molarMass=M_XE,
        A=4.0e-7,
        u=-1.6 * _thermal_speed(320.0, M_XE),
        alpha=0.0,
        expect_zero_heat=True,
    )
    assert spec_rec["extra"] < 0.0 and spec_rec["production"] > 0.0

    # Diffuse advancing cold wall (He): strong ram compression & heating.
    adv_cold = check_probe(
        "auditDiffAdvCold",
        p=3.0,
        T=600.0,
        Tw=180.0,
        molarMass=M_HE,
        A=2.0e-8,
        u=2.2 * _thermal_speed(600.0, M_HE),
        alpha=1.0,
    )
    assert adv_cold["extra"] > 0.0 and adv_cold["heat"] > 0.0

    # Diffuse receding cold wall (Ne): rarefied tail incidence.
    rec_cold = check_probe(
        "auditDiffRecCold",
        p=0.5,
        T=800.0,
        Tw=120.0,
        molarMass=M_NE,
        A=1.0e-6,
        u=-2.5 * _thermal_speed(800.0, M_NE),
        alpha=1.0,
    )
    assert rec_cold["extra"] < 0.0 and rec_cold["total"] < 0.5e-6

    # Isothermal advancing mixed wall (Ar): Tw = T => heat > 0 purely from ram KE,
    # production comes solely from extra * u / T.
    iso_adv = check_probe(
        "auditIsoAdvance",
        p=2.0,
        T=400.0,
        Tw=400.0,
        molarMass=M_AR,
        A=3.0e-8,
        u=1.25 * _thermal_speed(400.0, M_AR),
        alpha=0.75,
    )
    assert iso_adv["heat"] > 0.0 and iso_adv["extra"] > 0.0
    iso_prod_err = _rel(iso_adv["production"], iso_adv["mechTerm"])
    assert iso_prod_err < 1.0e-14
    iso_adv["m"]["isothermalMechanicalEntropyErr"] = iso_prod_err

    # Extreme receding tail z = -4.99 (He, mixed): checks cancellation-free I2 & tail heat.
    rec_ext = check_probe(
        "auditRecExtreme",
        p=1.0,
        T=300.0,
        Tw=1200.0,
        molarMass=M_HE,
        A=1.0e-8,
        u=-4.99 * _thermal_speed(300.0, M_HE),
        alpha=0.37,
        rel_tol=1.0e-11,
    )
    assert rec_ext["total"] < 1.0e-6 * (1.0e-8) and rec_ext["heat"] < 0.0

    # Extreme advancing tail z = +4.99 (Xe, mixed).
    adv_ext = check_probe(
        "auditAdvExtreme",
        p=5.0,
        T=300.0,
        Tw=150.0,
        molarMass=M_XE,
        A=2.0e-6,
        u=4.99 * _thermal_speed(300.0, M_XE),
        alpha=0.61,
        rel_tol=1.0e-12,
    )
    assert adv_ext["total"] > 30.0 * (5.0 * 2.0e-6) and adv_ext["heat"] > 0.0

    # ------------------------------------------------------------------
    # 5. Full six-parameter dimensionless kinetic similarity (2 cases)
    # ------------------------------------------------------------------
    z_sim = -0.65
    r_sim = 2.5
    alpha_sim = 0.62

    sim_base = check_probe(
        "auditSimBase",
        p=0.4,
        T=240.0,
        Tw=240.0 * r_sim,
        molarMass=M_HE,
        A=1.5e-8,
        u=z_sim * _thermal_speed(240.0, M_HE),
        alpha=alpha_sim,
    )
    sim_scaled = check_probe(
        "auditSimScaled",
        p=9.6,
        T=520.0,
        Tw=520.0 * r_sim,
        molarMass=M_XE,
        A=3.5e-6,
        u=z_sim * _thermal_speed(520.0, M_XE),
        alpha=alpha_sim,
    )

    def _dimless(rec):
        pp = rec["params"]
        pA = pp["p"] * pp["A"]
        b_loc = rec["b"]
        return {
            "total": rec["total"] / pA,
            "extra": rec["extra"] / pA,
            "heat": rec["heat"] / (pA * b_loc),
            "production": rec["production"] / (pA * b_loc / pp["T"]),
        }

    dl_base = _dimless(sim_base)
    dl_scaled = _dimless(sim_scaled)
    sim_errs = {k: _rel(dl_scaled[k], dl_base[k]) for k in dl_base}
    assert max(sim_errs.values()) < 1.0e-13, sim_errs
    sim_scaled["m"]["similarityErrors"] = sim_errs

    # ------------------------------------------------------------------
    # 6. Entropy cross-coupled quadrants & Casimir-Onsager reciprocity (4 cases)
    # ------------------------------------------------------------------
    # 6a. Recoil work-extraction quadrant: hot receding diffuse face does positive
    #     work on the external mechanism (extra > 0, u < 0 => mechTerm < 0) while
    #     thermal entropy generation strictly dominates (production > 0).
    work_rec = check_probe(
        "auditWorkRecoil",
        p=1.0,
        T=300.0,
        Tw=1200.0,
        molarMass=M_AR,
        A=1.0e-8,
        u=-0.1 * _thermal_speed(300.0, M_AR),
        alpha=1.0,
    )
    assert work_rec["extra"] > 0.0 and work_rec["mechTerm"] < 0.0
    assert work_rec["thermTerm"] > -work_rec["mechTerm"] > 0.0
    assert work_rec["production"] > 0.0
    work_rec["m"]["entropyBalance"] = {
        "thermalTerm": work_rec["thermTerm"],
        "mechanicalTerm": work_rec["mechTerm"],
        "workRatio": float(-work_rec["mechTerm"] / work_rec["thermTerm"]),
    }

    # 6b. Aerodynamic up-gradient heating quadrant: advancing into a cooler gas
    #     with Tw > T below recovery temperature heats the hotter wall (heat > 0,
    #     thermTerm < 0) while mechanical dissipation strictly dominates.
    aero_up = check_probe(
        "auditAeroUpgrad",
        p=1.5,
        T=300.0,
        Tw=420.0,
        molarMass=M_NE,
        A=2.0e-8,
        u=2.0 * _thermal_speed(300.0, M_NE),
        alpha=0.8,
    )
    assert aero_up["heat"] > 0.0 and aero_up["thermTerm"] < 0.0
    assert aero_up["mechTerm"] > -aero_up["thermTerm"] > 0.0
    assert aero_up["production"] > 0.0
    aero_up["m"]["entropyBalance"] = {
        "thermalTerm": aero_up["thermTerm"],
        "mechanicalTerm": aero_up["mechTerm"],
        "upGradientRatio": float(-aero_up["thermTerm"] / aero_up["mechTerm"]),
    }

    # 6c. Near-equilibrium Casimir-Onsager linear response and antisymmetry
    #     (z = +/-1e-7, d = +1e-7, alpha = 0.6): verifies cancellation-free extra,
    #     heat, production and exact L_mq + L_qm = 0 reciprocity.
    T_eq = 300.0
    p_eq = 1.0
    A_eq = 1.0e-8
    a_eq = 0.6
    b_eq = _thermal_speed(T_eq, M_AR)
    z_eps = 1.0e-7
    d_eps = 1.0e-7
    Tw_eq = T_eq * (1.0 + d_eps)
    u_eps = z_eps * b_eq

    near_pos = check_probe(
        "auditNearEqPos",
        p=p_eq,
        T=T_eq,
        Tw=Tw_eq,
        molarMass=M_AR,
        A=A_eq,
        u=u_eps,
        alpha=a_eq,
    )
    near_neg = check_probe(
        "auditNearEqNeg",
        p=p_eq,
        T=T_eq,
        Tw=Tw_eq,
        molarMass=M_AR,
        A=A_eq,
        u=-u_eps,
        alpha=a_eq,
    )

    Xm = u_eps / T_eq
    Xq = 1.0 / Tw_eq - 1.0 / T_eq
    L_mm = (near_pos["extra"] - near_neg["extra"]) / (2.0 * Xm)
    L_mq = (near_pos["extra"] + near_neg["extra"]) / (2.0 * Xq)
    L_qm = (near_pos["heat"] - near_neg["heat"]) / (2.0 * Xm)
    L_qq = (near_pos["heat"] + near_neg["heat"]) / (2.0 * Xq)

    L_mm_ref = (
        (p_eq * A_eq * T_eq / b_eq)
        * ((2.0 - a_eq) * math.sqrt(2.0 / math.pi) + a_eq * math.sqrt(math.pi / 8.0))
    )
    L_qm_ref = 0.25 * a_eq * p_eq * A_eq * T_eq
    L_mq_ref = -L_qm_ref
    L_qq_ref = a_eq * p_eq * A_eq * b_eq * T_eq * math.sqrt(2.0 / math.pi)
    sig_quad_ref = L_mm_ref * (Xm * Xm) + L_qq_ref * (Xq * Xq)

    onsager_errs = {
        "relErrLmm": _rel(L_mm, L_mm_ref),
        "relErrLmq": _rel(L_mq, L_mq_ref),
        "relErrLqm": _rel(L_qm, L_qm_ref),
        "relErrLqq": _rel(L_qq, L_qq_ref),
        "reciprocityAntiSymErr": float(abs(L_mq + L_qm) / abs(L_qm_ref)),
        "relErrSigmaPos": _rel(near_pos["production"], sig_quad_ref),
        "relErrSigmaNeg": _rel(near_neg["production"], sig_quad_ref),
        "sigmaSignSymErr": _rel(near_pos["production"], near_neg["production"]),
    }
    assert max(onsager_errs.values()) < 1.0e-5, onsager_errs
    near_pos["m"]["casimirOnsager"] = onsager_errs

    # Guarantee strict JSON compatibility across all metrics.
    json.dumps(summary, allow_nan=False)
    return summary
