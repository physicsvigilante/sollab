"""Independent high-precision qualification audit for ``Sollab.Thermo.planckBandFraction``.

Exposes ``audit(run)`` calling
``t, y, m = run('Probe', tag, 1, .5, T0=float(...), lo=float(...), hi=float(...))``
and qualifying ``y('f')[0]`` against two mutually independent 80-digit ``mpmath``
oracles:

1. Direct physical spectral-exitance quadrature in logarithmic frequency
   ``s = ln(nu)`` over ``nu in [c / hi, c / lo]`` using exact SI 2019 constants
   (``h``, ``c``, ``k_B``, ``sigma``).
2. Exact analytical series in dimensionless ``x = h c / (lambda k_B T)``:
   Bernoulli power series for ``x_lo <= 1`` (Rayleigh-Jeans regime) and exact
   polylogarithm tail difference ``G(x_hi) - G(x_lo)`` otherwise.

The two high-precision reference methods are cross-checked against each other to
``< 1e-30`` relative error on every test point before comparing ``y('f')[0]`` at
``1e-10`` relative tolerance for ``f_ref > 1e-300`` and ``1e-300`` absolute
tolerance for ``f_ref <= 1e-300``.

Coverage (24 unique alphanumeric ``audit*`` cases across ``T in [1, 1e6] K``,
``1e-12 m <= lo < hi <= 1 m``):
- Physical anchors: solar visible band, 300 K atmospheric IR window, exact Wien
  wavelength-peak cumulative anchor (~25.0055%), CMB microwave band, and exact
  50%/50% blackbody median wavelength split.
- Exact invariants: ``lambda * T`` Wien-Planck similarity across 5.8 decades of
  temperature (1 K to 6e5 K), 3-way contiguous band additivity and full-domain
  normalization, strict band monotonicity, and median complementarity.
- Narrow bands: ``Delta lambda / lambda = 1e-5 .. 2e-5`` at the Wien peak (with
  independent spectral-density derivative check), across common branch seams
  ``x = 1`` and ``x = 2``, in the Wien tail (``x ~ 50``), and in the
  Rayleigh-Jeans tail (``x ~ 2.4e-4``).
- Extreme tails and domain corners: deep Rayleigh-Jeans cubic scaling at
  ``(1e6 K, [0.5, 1.0] m)``, moderate and near-floor Wien tails (``f ~ 1e-57``
  and ``f ~ 1.77e-288 > 1e-300``), sub-floor Wien underflow
  (``f ~ 5.7e-340 <= 1e-300``), upper/lower domain corners, and extreme
  ``x ~ 1.4e4 .. 1.4e10`` overflow/underflow safety.
"""

import json
import math

import mpmath as mp
import numpy as np

WORK_DPS = 80
REL_TOL = 1.0e-10
SMALL_THRESHOLD = mp.mpf("1e-300")
ABS_TOL_SMALL = mp.mpf("1e-300")
ORACLE_GAP_TOL = mp.mpf("1e-30")

T_MIN = 1.0
T_MAX = 1.0e6
LO_MIN = 1.0e-12
HI_MAX = 1.0


def _si_constants():
    """Exact SI 2019 radiation constants matching Modelica.Constants at WORK_DPS."""
    h = mp.mpf("6.62607015e-34")
    c = mp.mpf("299792458")
    kb = mp.mpf("1.380649e-23")
    c2 = h * c / kb
    sigma = (2 * (mp.pi**5) * (kb**4)) / (15 * (h**3) * (c**2))
    return h, c, kb, c2, sigma


def _planck_tail_polylog(x):
    """Exact high-energy tail (15 / pi^4) * int_x^inf u^3 / (e^u - 1) du."""
    z = mp.exp(-x)
    return (15 / (mp.pi**4)) * (
        (x**3) * (-mp.log1p(-z))
        + 3 * (x**2) * mp.polylog(2, z)
        + 6 * x * mp.polylog(3, z)
        + 6 * mp.polylog(4, z)
    )


def _planck_series(T, lo, hi):
    """Independent analytical series oracle (Bernoulli for small x, polylog otherwise)."""
    with mp.workdps(WORK_DPS):
        _, _, _, c2, _ = _si_constants()
        t_mp = mp.mpf(T)
        lo_mp = mp.mpf(lo)
        hi_mp = mp.mpf(hi)
        x_lo = c2 / (lo_mp * t_mp)
        x_hi = c2 / (hi_mp * t_mp)

        if x_lo <= 1:
            # Cancellation-free Bernoulli series for (15/pi^4) int_{x_hi}^{x_lo} u^3/(e^u-1) du.
            dx = x_lo - x_hi
            total = mp.mpf(0)
            fact = mp.mpf(1)
            k = 0
            while True:
                if k > 0:
                    fact *= k
                if k <= 1 or (k % 2 == 0):
                    bk = mp.bernoulli(k)
                    m = k + 3
                    # Exact algebraic factorization of x_lo^m - x_hi^m = dx * sum_{j=0}^{m-1} x_lo^(m-1-j) x_hi^j
                    geom = mp.mpf(0)
                    p_lo = x_lo ** (m - 1)
                    p_hi = mp.mpf(1)
                    for _ in range(m):
                        geom += p_lo * p_hi
                        p_lo /= x_lo
                        p_hi *= x_hi
                    term = (bk / (fact * m)) * dx * geom
                    total += term
                    if k >= 6 and abs(term) <= abs(total) * mp.mpf("1e-75"):
                        break
                k += 1
                assert k < 400, (T, lo, hi)
            return (15 / (mp.pi**4)) * total, x_hi, x_lo

        return _planck_tail_polylog(x_hi) - _planck_tail_polylog(x_lo), x_hi, x_lo


def _planck_freq_quad(T, lo, hi):
    """Independent direct physical frequency quadrature of Planck's spectral exitance.

    Integrates M_nu(nu, T) / (sigma * T^4) over nu in [c / hi, c / lo] using
    logarithmic frequency s = ln(nu) with integrand rescaling so adaptive
    quadrature retains full precision across narrow bands and extreme tails.
    """
    with mp.workdps(WORK_DPS):
        h, c, kb, _, sigma = _si_constants()
        t_mp = mp.mpf(T)
        lo_mp = mp.mpf(lo)
        hi_mp = mp.mpf(hi)
        nu_lo = c / hi_mp
        nu_hi = c / lo_mp
        x_hi = h * nu_lo / (kb * t_mp)
        x_lo = h * nu_hi / (kb * t_mp)
        pref = (2 * mp.pi * h / (c**2)) / (sigma * (t_mp**4))

        s_lo = mp.log(nu_lo)
        s_hi = mp.log(nu_hi)

        # Split points at canonical dimensionless x transitions plus decay scales above x_hi.
        cand_x = [
            mp.mpf(v)
            for v in (
                "1e-6",
                "1e-3",
                "0.05",
                "0.5",
                "1.5",
                "3.5",
                "7.0",
                "15.0",
                "35.0",
                "80.0",
                "200.0",
            )
        ]
        cand_x.extend(x_hi + mp.mpf(d) for d in (0.5, 2, 8, 30, 120, 400))
        inner = [
            mp.log(x * kb * t_mp / h) for x in cand_x if x_hi < x < x_lo
        ]
        pts = sorted(set([s_lo, s_hi] + inner))

        def raw(s):
            nu = mp.exp(s)
            x = h * nu / (kb * t_mp)
            return pref * (nu**4) / mp.expm1(x)

        scale = max(raw(p) for p in pts)
        if scale == 0:
            return mp.mpf(0)
        return scale * mp.quad(lambda s: raw(s) / scale, pts)


def _reference_fraction(T, lo, hi):
    """Cross-checked high-precision reference for planckBandFraction(T, lo, hi)."""
    with mp.workdps(WORK_DPS):
        f_ser, x_hi, x_lo = _planck_series(T, lo, hi)
        f_quad = _planck_freq_quad(T, lo, hi)
        assert f_ser > 0 and f_quad > 0, (T, lo, hi, f_ser, f_quad)
        gap = abs(f_quad - f_ser) / f_ser
        assert gap < ORACLE_GAP_TOL, (T, lo, hi, mp.nstr(gap, 6))
        return f_ser, x_hi, x_lo, gap


def _physical_roots():
    """Independently solve exact Wien peak x_W and median energy x_half at WORK_DPS."""
    with mp.workdps(WORK_DPS):
        _, _, _, c2, _ = _si_constants()
        # Wien wavelength-peak root: d/d(lambda)[lambda^-5 / (e^(c2/(lambda T)) - 1)] = 0
        # <=> (5 - x) * exp(x) = 5.
        x_wien = mp.findroot(lambda x: (5 - x) * mp.exp(x) - 5, mp.mpf("4.9651142317"))
        f_wien_below = _planck_tail_polylog(x_wien)
        # Dimensionless logarithmic spectral density at Wien peak: d(f)/d(ln lambda).
        rho_wien = (15 / (mp.pi**4)) * (x_wien**4) / mp.expm1(x_wien)
        # Exact blackbody median energy root: G(x_half) = 1/2.
        x_half = mp.findroot(
            lambda x: _planck_tail_polylog(x) - mp.mpf("0.5"), mp.mpf("3.503018725")
        )
        return c2, x_wien, f_wien_below, rho_wien, x_half


def _record_numbers(m, updates):
    """Mutate ``m`` in place with strictly finite JSON-safe Python numbers."""
    for key, val in updates.items():
        if isinstance(val, bool):
            raise TypeError(f"Expected numeric value for {key}, got bool")
        if isinstance(val, int):
            m[key] = int(val)
        else:
            fval = float(val)
            assert math.isfinite(fval), (key, val)
            m[key] = 0.0 if fval == 0.0 else fval


def audit(run):
    """Independently qualify ``Sollab.Thermo.planckBandFraction`` via ``Probe``."""
    c2_mp, x_wien_mp, f_wien_below_mp, rho_wien_mp, x_half_mp = _physical_roots()

    seen = set()
    summary = {}
    records = {}

    def check(tag, T0, lo, hi):
        assert tag.startswith("audit") and tag.isalnum() and tag not in seen, tag
        seen.add(tag)

        T0_f = float(T0)
        lo_f = float(lo)
        hi_f = float(hi)
        assert math.isfinite(T0_f) and T_MIN <= T0_f <= T_MAX, (tag, T0_f)
        assert math.isfinite(lo_f) and math.isfinite(hi_f), (tag, lo_f, hi_f)
        assert LO_MIN <= lo_f < hi_f <= HI_MAX, (tag, lo_f, hi_f)

        t, y, m = run("Probe", tag, 1, 0.5, T0=T0_f, lo=lo_f, hi=hi_f)
        t_arr = np.asarray(t, dtype=float)
        f_arr = np.asarray(y("f"), dtype=float)
        assert len(t_arr) >= 1 and len(f_arr) == len(t_arr), (tag, len(t_arr), len(f_arr))
        assert np.isfinite(f_arr).all(), (tag, f_arr)
        assert float(np.ptp(f_arr)) == 0.0, (tag, float(np.ptp(f_arr)))

        f_got = float(f_arr[0])
        assert 0.0 <= f_got <= 1.0, (tag, f_got)

        with mp.workdps(WORK_DPS):
            ref_mp, x_hi_mp, x_lo_mp, oracle_gap_mp = _reference_fraction(
                T0_f, lo_f, hi_f
            )
            diff_mp = abs(mp.mpf(f_got) - ref_mp)
            use_rel = bool(ref_mp > SMALL_THRESHOLD)
            if use_rel:
                err_mp = diff_mp / ref_mp
                tol_f = REL_TOL
                assert err_mp <= mp.mpf(REL_TOL), (
                    tag,
                    "relErr",
                    mp.nstr(err_mp, 6),
                    f_got,
                    mp.nstr(ref_mp, 16),
                )
            else:
                err_mp = diff_mp
                tol_f = float(ABS_TOL_SMALL)
                assert err_mp <= ABS_TOL_SMALL, (
                    tag,
                    "absErr",
                    mp.nstr(err_mp, 6),
                    f_got,
                    mp.nstr(ref_mp, 16),
                )

            f_ref_f = float(ref_mp)
            log10_ref_f = float(mp.log10(ref_mp))
            err_f = float(err_mp)
            x_hi_f = float(x_hi_mp)
            x_lo_f = float(x_lo_mp)
            oracle_gap_f = float(oracle_gap_mp)

        _record_numbers(
            m,
            {
                "T0": T0_f,
                "lo": lo_f,
                "hi": hi_f,
                "xHi": x_hi_f,
                "xLo": x_lo_f,
                "f": f_got,
                "fRef": f_ref_f,
                "log10Ref": log10_ref_f,
                "err": err_f,
                "tol": tol_f,
                "isRelTol": 1 if use_rel else 0,
                "oracleRelGap": oracle_gap_f,
            },
        )
        summary[tag] = m
        rec = {
            "T0": T0_f,
            "lo": lo_f,
            "hi": hi_f,
            "xHi": x_hi_f,
            "xLo": x_lo_f,
            "f": f_got,
            "ref_mp": ref_mp,
            "m": m,
        }
        records[tag] = rec
        return rec

    # ------------------------------------------------------------------
    # 1. Physical anchors (4 cases)
    # ------------------------------------------------------------------
    # 1a. Solar photosphere visible band (380..780 nm at 5778 K, ~46.5%).
    r_solar = check("auditSolarVisible", 5778.0, 3.8e-7, 7.8e-7)
    assert 0.46 < r_solar["f"] < 0.47

    # 1b. Terrestrial 300 K atmospheric IR window (8..14 um, ~37.6%); similarity base.
    r_atmos = check("auditAtmosWindow", 300.0, 8.0e-6, 14.0e-6)
    assert 0.37 < r_atmos["f"] < 0.38

    # 1c. Exact Wien wavelength-peak cumulative anchor (~25.0055% below lambda_W).
    lam_wien_3000 = float(c2_mp / (x_wien_mp * mp.mpf(3000)))
    r_wien_pk = check("auditWienPeakBelow", 3000.0, 1.0e-12, lam_wien_3000)
    wien_anchor_err = abs(r_wien_pk["f"] - float(f_wien_below_mp)) / float(
        f_wien_below_mp
    )
    assert wien_anchor_err <= REL_TOL, wien_anchor_err
    _record_numbers(r_wien_pk["m"], {"wienPeakAnchorRelErr": wien_anchor_err})

    # 1d. Cosmic Microwave Background (2.7255 K, 0.5..5 mm / 60..600 GHz, ~95.4%).
    r_cmb = check("auditCmbMicrowave", 2.7255, 5.0e-4, 5.0e-3)
    assert 0.95 < r_cmb["f"] < 0.96

    # ------------------------------------------------------------------
    # 2. Exact invariants: lambda*T similarity, 3-way additivity, median split (8 cases)
    # ------------------------------------------------------------------
    # 2a. Wien-Planck scale invariance f(alpha*T, lo/alpha, hi/alpha) = f(T, lo, hi)
    #     matching auditAtmosWindow (lo*T = 2.4e-3 m*K, hi*T = 4.2e-3 m*K).
    r_sc_lo = check("auditScaleLowT", 1.0, 2.4e-3, 4.2e-3)
    r_sc_hi = check("auditScaleHighT", 6.0e5, 4.0e-9, 7.0e-9)
    sim_lo_err = abs(r_sc_lo["f"] - r_atmos["f"]) / r_atmos["f"]
    sim_hi_err = abs(r_sc_hi["f"] - r_atmos["f"]) / r_atmos["f"]
    assert sim_lo_err <= REL_TOL and sim_hi_err <= REL_TOL, (sim_lo_err, sim_hi_err)
    _record_numbers(r_sc_lo["m"], {"similarityRelErr": sim_lo_err})
    _record_numbers(r_sc_hi["m"], {"similarityRelErr": sim_hi_err})

    # 2b. 3-way contiguous partition of [1e-12, 1.0] m at T = 1500 K (additivity +
    #     full-domain normalization + strict band monotonicity).
    r_whole = check("auditAddWhole", 1500.0, 1.0e-12, 1.0)
    r_short = check("auditAddShort", 1500.0, 1.0e-12, 1.5e-6)
    r_mid = check("auditAddMid", 1500.0, 1.5e-6, 5.0e-6)
    r_long = check("auditAddLong", 1500.0, 5.0e-6, 1.0)

    part_sum = r_short["f"] + r_mid["f"] + r_long["f"]
    add_abs_err = abs(part_sum - r_whole["f"])
    add_rel_err = add_abs_err / r_whole["f"]
    full_norm_err = abs(r_whole["f"] - 1.0)
    assert 0.0 < r_short["f"] < r_whole["f"]
    assert 0.0 < r_mid["f"] < r_whole["f"]
    assert 0.0 < r_long["f"] < r_whole["f"]
    assert add_rel_err <= REL_TOL and full_norm_err <= REL_TOL, (
        add_rel_err,
        full_norm_err,
    )
    _record_numbers(
        r_whole["m"],
        {
            "additivityAbsErr": add_abs_err,
            "additivityRelErr": add_rel_err,
            "fullNormErr": full_norm_err,
        },
    )

    # 2c. Exact 50%/50% median-energy wavelength split & complementarity at 4000 K.
    lam_half_4000 = float(c2_mp / (x_half_mp * mp.mpf(4000)))
    r_med_lo = check("auditMedianBelow", 4000.0, 1.0e-12, lam_half_4000)
    r_med_hi = check("auditMedianAbove", 4000.0, lam_half_4000, 1.0)
    med_diff_err = abs(r_med_lo["f"] - r_med_hi["f"])
    comp_sum_err = abs((r_med_lo["f"] + r_med_hi["f"]) - 1.0)
    assert abs(r_med_lo["f"] - 0.5) <= REL_TOL and abs(r_med_hi["f"] - 0.5) <= REL_TOL
    assert med_diff_err <= REL_TOL and comp_sum_err <= REL_TOL, (
        med_diff_err,
        comp_sum_err,
    )
    _record_numbers(
        r_med_hi["m"],
        {"medianDiffErr": med_diff_err, "complementSumErr": comp_sum_err},
    )

    # ------------------------------------------------------------------
    # 3. Narrow bands across peak, branch seams, Wien tail, and RJ tail (5 cases)
    # ------------------------------------------------------------------
    # 3a. Narrow symmetric band (Delta lambda / lambda = 1e-5) centered on Wien peak.
    lam_wien_sun = float(c2_mp / (x_wien_mp * mp.mpf(5778)))
    delta_pk = 1.0e-5
    r_nar_pk = check(
        "auditNarrowPeak",
        5778.0,
        lam_wien_sun * (1.0 - 0.5 * delta_pk),
        lam_wien_sun * (1.0 + 0.5 * delta_pk),
    )
    # Independent spectral-density check: f / ln(hi/lo) = rho_W + O(delta^2).
    rho_got = r_nar_pk["f"] / math.log(r_nar_pk["hi"] / r_nar_pk["lo"])
    density_rel_err = abs(rho_got - float(rho_wien_mp)) / float(rho_wien_mp)
    assert density_rel_err < 1.0e-9, density_rel_err
    _record_numbers(r_nar_pk["m"], {"densityRelErr": density_rel_err})

    # 3b. Narrow bands straddling common series crossover seams x = 1 and x = 2.
    lam_x1 = float(c2_mp / (mp.mpf(1) * mp.mpf(1000)))
    check("auditNarrowSeam1", 1000.0, lam_x1 * (1.0 - 1.0e-5), lam_x1 * (1.0 + 1.0e-5))

    lam_x2 = float(c2_mp / (mp.mpf(2) * mp.mpf(1000)))
    check("auditNarrowSeam2", 1000.0, lam_x2 * (1.0 - 1.0e-5), lam_x2 * (1.0 + 1.0e-5))

    # 3c. Narrow band in Wien tail (x ~ 50, f ~ 3.7e-21): catches naive CDF cancellation.
    check("auditNarrowWien", 1000.0, 2.8775e-7, 2.8775e-7 * (1.0 + 1.0e-5))

    # 3d. Narrow band in Rayleigh-Jeans tail (x ~ 2.4e-4, f ~ 2.1e-17): catches tail cancellation.
    check("auditNarrowRJ", 6000.0, 1.0e-2, 1.0e-2 * (1.0 + 1.0e-5))

    # ------------------------------------------------------------------
    # 4. Extreme tails and domain corners (7 cases)
    # ------------------------------------------------------------------
    # 4a. Deep Rayleigh-Jeans tail at upper domain corner (T = 1e6 K, [0.5, 1.0] m).
    r_rj = check("auditRjDeep", 1.0e6, 0.5, 1.0)
    rj_lead = (5.0 / (math.pi**4)) * (r_rj["xLo"] ** 3 - r_rj["xHi"] ** 3)
    rj_asymp_err = abs(r_rj["f"] - rj_lead) / rj_lead
    assert rj_asymp_err < 1.0e-7, rj_asymp_err
    _record_numbers(r_rj["m"], {"rjAsympRelErr": rj_asymp_err})

    # 4b. Moderate-deep Wien tail (x_hi ~ 144, f ~ 1.44e-57 > 1e-300) + asymptotic check.
    r_wien_mod = check("auditWienModerate", 500.0, 1.0e-7, 2.0e-7)
    x_h = r_wien_mod["xHi"]
    wien_lead = (
        (15.0 / (math.pi**4))
        * (x_h**3 + 3.0 * x_h**2 + 6.0 * x_h + 6.0)
        * math.exp(-x_h)
    )
    wien_asymp_err = abs(r_wien_mod["f"] - wien_lead) / wien_lead
    assert wien_asymp_err < 1.0e-10, wien_asymp_err
    _record_numbers(r_wien_mod["m"], {"wienAsympRelErr": wien_asymp_err})

    # 4c. Extreme representable Wien tail just above 1e-300 (x_hi ~ 680.3, f ~ 1.77e-288).
    r_wien_hi = check("auditWienNearFloor", 100.0, 1.0e-7, 2.115e-7)
    assert r_wien_hi["f"] > 1.0e-300

    # 4d. Sub-floor Wien tail below 1e-300 (x_hi ~ 799.3, f_ref ~ 5.71e-340): absolute tol.
    check("auditWienSubFloor", 100.0, 1.0e-7, 1.8e-7)

    # 4e. Upper-T, lower-lambda corner (T = 1e6 K, [1e-12, 1e-9] m, nontrivial UV fraction).
    r_hot_uv = check("auditCornerHotUv", 1.0e6, 1.0e-12, 1.0e-9)
    assert 1.0e-4 < r_hot_uv["f"] < 1.0e-3

    # 4f. Lower-T full-domain corner (T = 1 K, [1e-12, 1.0] m, nontrivial 1-f ~ 1.52e-7).
    r_cold_full = check("auditCornerColdFull", 1.0, 1.0e-12, 1.0)
    deficit = 1.0 - r_cold_full["f"]
    assert 1.0e-7 < deficit < 2.0e-7
    _record_numbers(r_cold_full["m"], {"longWaveDeficit": deficit})

    # 4g. Extreme x ~ 1.44e4 .. 1.44e10 overflow/underflow safety (T = 1 K, [1e-12, 1e-6] m).
    check("auditCornerColdDeep", 1.0, 1.0e-12, 1.0e-6)

    # Guarantee strict JSON compatibility (no NaN/Inf, all numbers finite).
    json.dumps(summary, allow_nan=False)
    return summary
