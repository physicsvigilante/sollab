"""Independent scientific audit for Phase B7 molecular effusion models.

Exposes ``audit(run)`` using the ``run(name, tag, end, step, refuse='', **params)``
callback from ``experiments/effusion-b7/native.py``. Uses unique ``audit*`` tags
and returns a JSON-compatible dictionary of metrics covering:

1. ``Probe`` (``Sollab.Fluids.molecularFlux``): independent 3-D Maxwell-Boltzmann
   speed-hemisphere quadrature, Graham mass scaling, simultaneous dimensional
   scaling invariance at constant ``theta / T``, and zero-concentration,
   unfiltered, small-``x``, and large-``x`` asymptotic limits.
2. ``Pair`` thermal filter crossover at fixed initial state: independent
   energy-spectrum quadrature (including spectral KL entropy production) across
   five thresholds bracketing the exact crossover ``theta* = 400 ln(16) K``,
   verifying simultaneous unimodal maximization of ``Jn(0)`` and ``Je(0)`` with
   strictly decreasing ``sigma(0)``.
3. ``Mixture`` adiabatic temperature reversal and left-right label swap: exact
   first-law ``Psi_theta(T1) - ln(N1 / N0)`` reversal identity, unique crossing
   location for unfiltered and filtered (``theta = 900 K``) mixtures, and full
   trajectory antisymmetry/symmetry under ``fraction <-> 1 - fraction``.
"""

import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

R = 8.31446261815324
M_HE = 0.004002602
M_AR = 0.039948
INVENTORY = 1.0e-5
VOLUME = 1.0e-5
PORES = 1.0e-8
BATH_T = 300.0

PAIR_HOT = 1200.0
PAIR_COLD = 300.0
PAIR_RATIO = 0.5
PAIR_C1 = PAIR_RATIO * (INVENTORY / VOLUME)
PAIR_C2 = INVENTORY / VOLUME
THETA_CROSSOVER = (
    (PAIR_HOT * PAIR_COLD / (PAIR_HOT - PAIR_COLD))
    * math.log((PAIR_C2 / PAIR_C1) * (PAIR_HOT / PAIR_COLD) ** 1.5)
)


def _err(x):
    return float(np.max(np.abs(x)))


def _rel(got, ref):
    return float(abs(got - ref) / abs(ref)) if ref != 0.0 else float(abs(got - ref))


def _dedup(t):
    """Mask keeping the post-event row at any repeated timestamp."""
    return np.r_[np.diff(t) > 0.0, True]


def _flux_speed_quad(c, T, area, molar_mass, theta):
    """Independent 3-D Maxwell-Boltzmann speed-hemisphere quadrature for (j, e).

    Integrates outward flux (1/4) A c v f_MB(v) and kinetic power (1/2) M v^2
    over total-energy-filtered speeds v >= sqrt(2 R theta / M) using the
    shifted dimensionless speed w = v / sqrt(2 R T / M) - sqrt(theta / T) >= 0.
    """
    if c == 0.0:
        return 0.0, 0.0
    x = theta / T
    s0 = math.sqrt(x)
    pref = area * c * math.sqrt(2.0 * R * T / (math.pi * molar_mass)) * math.exp(-x)

    j_int, j_est = quad(
        lambda w: ((s0 + w) ** 3) * math.exp(-w * (2.0 * s0 + w)),
        0.0,
        np.inf,
        epsabs=0.0,
        epsrel=1.0e-13,
        limit=200,
    )
    e_int, e_est = quad(
        lambda w: ((s0 + w) ** 5) * math.exp(-w * (2.0 * s0 + w)),
        0.0,
        np.inf,
        epsabs=0.0,
        epsrel=1.0e-13,
        limit=200,
    )
    assert j_est <= 1.0e-12 * abs(j_int) and e_est <= 1.0e-12 * abs(e_int), (
        j_est,
        j_int,
        e_est,
        e_int,
    )
    return float(pref * j_int), float(pref * R * T * e_int)


def _pair_spectral_quad(theta):
    """Independent reduced-energy spectral quadrature at Pair's default initial state."""
    inv_t_diff = 1.0 / PAIR_COLD - 1.0 / PAIR_HOT
    log_ratio = math.log((PAIR_C2 / PAIR_C1) * (PAIR_HOT / PAIR_COLD) ** 1.5)

    def spec(z, T, c):
        return (
            PORES
            * c
            * math.sqrt(R * T / (2.0 * math.pi * M_HE))
            * (z / (T * T))
            * math.exp(-z / T)
        )

    def one_side(T, c):
        j_val, j_est = quad(
            lambda u: spec(theta + u, T, c),
            0.0,
            np.inf,
            epsabs=1.0e-24,
            epsrel=1.0e-13,
            limit=200,
        )
        e_val, e_est = quad(
            lambda u: R * (theta + u) * spec(theta + u, T, c),
            0.0,
            np.inf,
            epsabs=1.0e-22,
            epsrel=1.0e-13,
            limit=200,
        )
        assert j_est <= 1.0e-12 * abs(j_val) and e_est <= 1.0e-12 * abs(e_val)
        return float(j_val), float(e_val)

    j1, e1 = one_side(PAIR_HOT, PAIR_C1)
    j2, e2 = one_side(PAIR_COLD, PAIR_C2)

    def sigma_integrand(u):
        z = theta + u
        ds = spec(z, PAIR_HOT, PAIR_C1) - spec(z, PAIR_COLD, PAIR_C2)
        return R * ds * (z * inv_t_diff - log_ratio)

    if theta < THETA_CROSSOVER:
        u_cross = THETA_CROSSOVER - theta
        s_lo, e_lo = quad(
            sigma_integrand,
            0.0,
            u_cross,
            epsabs=1.0e-24,
            epsrel=1.0e-13,
            limit=200,
        )
        s_hi, e_hi = quad(
            sigma_integrand,
            u_cross,
            np.inf,
            epsabs=1.0e-24,
            epsrel=1.0e-13,
            limit=200,
        )
        sig_val = s_lo + s_hi
        sig_est = e_lo + e_hi
    else:
        sig_val, sig_est = quad(
            sigma_integrand,
            0.0,
            np.inf,
            epsabs=1.0e-24,
            epsrel=1.0e-13,
            limit=200,
        )
    assert sig_est <= 1.0e-12 * abs(sig_val)
    return {
        "j1": j1,
        "j2": j2,
        "e1": e1,
        "e2": e2,
        "Jn": float(j1 - j2),
        "Je": float(e1 - e2),
        "sigma": float(sig_val),
    }


def _psi_invariant(T, theta):
    """Exact antiderivative Psi_theta(T) - Psi_theta(BATH_T) for Mixture reversal."""
    T_arr = np.asarray(T, dtype=float)
    if theta == 0.0:
        return 3.0 * np.log(T_arr / BATH_T)
    s7 = math.sqrt(7.0)
    num = T_arr * T_arr + theta * T_arr + 2.0 * theta * theta
    den = BATH_T * BATH_T + theta * BATH_T + 2.0 * theta * theta
    return 1.5 * np.log(num / den) + (3.0 / s7) * (
        np.arctan((2.0 * T_arr + theta) / (s7 * theta))
        - math.atan((2.0 * BATH_T + theta) / (s7 * theta))
    )


def _mean_energy_over_r(T, theta):
    T_arr = np.asarray(T, dtype=float)
    return theta + T_arr + (T_arr * T_arr) / (theta + T_arr)


def audit(run):
    """Run independent scientific qualification checks via ``run``."""
    seen = set()
    summary = {}

    def invoke(model, tag, end, step, **params):
        assert tag.startswith("audit") and tag.isalnum() and tag not in seen, tag
        seen.add(tag)
        return run(model, tag, end, step, **params)

    # ------------------------------------------------------------------
    # 1. One-way molecularFlux qualification via Probe (7 cases)
    # ------------------------------------------------------------------
    probe_out = {}

    def check_probe(tag, expected, overrides):
        t, y, m = invoke("Probe", tag, 1.0, 0.5, **overrides)
        for key, val in expected.items():
            got_p = y(key)
            assert np.isfinite(got_p).all(), (tag, key)
            assert _rel(float(got_p[0]), val) < 1.0e-12, (tag, key, got_p[0], val)

        j_arr = y("j")
        e_arr = y("e")
        assert len(j_arr) == len(t) and len(e_arr) == len(t)
        assert np.isfinite(j_arr).all() and np.isfinite(e_arr).all()
        assert float(np.ptp(j_arr)) == 0.0 and float(np.ptp(e_arr)) == 0.0

        j_val = float(j_arr[0])
        e_val = float(e_arr[0])
        j_ref, e_ref = _flux_speed_quad(
            expected["c"],
            expected["T"],
            expected["area"],
            expected["molarMass"],
            expected["theta"],
        )
        rel_j = _rel(j_val, j_ref)
        rel_e = _rel(e_val, e_ref)
        assert rel_j < 1.0e-12 and rel_e < 1.0e-12, (tag, rel_j, rel_e)

        alpha = float(e_val / (j_val * R * expected["T"])) if j_val > 0.0 else None
        m.update(
            params={k: float(v) for k, v in expected.items()},
            j=j_val,
            e=e_val,
            relErrJ=rel_j,
            relErrE=rel_e,
            alpha=alpha,
        )
        summary[tag] = m
        probe_out[tag] = (j_val, e_val, alpha, expected, m)
        return j_val, e_val, alpha, m

    # 1a. Baseline unfiltered Knudsen effusion limit (x = 0).
    j_base, e_base, a_base, m_base = check_probe(
        "auditProbeBase",
        {"c": 1.0, "T": 300.0, "area": PORES, "molarMass": M_HE, "theta": 0.0},
        {"c": 1.0, "T": 300.0, "molarMass": M_HE, "theta": 0.0},
    )
    j_knudsen = PORES * 1.0 * math.sqrt(R * 300.0 / (2.0 * math.pi * M_HE))
    assert _rel(j_base, j_knudsen) < 1.0e-13
    assert abs(a_base - 2.0) < 1.0e-13
    m_base["unfilteredCheck"] = {
        "relErrKnudsen": _rel(j_base, j_knudsen),
        "alphaErrFrom2": float(abs(a_base - 2.0)),
    }

    # 1b. Filtered total-energy threshold (x = 3), separating from normal barrier.
    j_filt, e_filt, a_filt, m_filt = check_probe(
        "auditProbeFilter",
        {"c": 1.0, "T": 300.0, "area": PORES, "molarMass": M_HE, "theta": 900.0},
        {"c": 1.0, "T": 300.0, "molarMass": M_HE, "theta": 900.0},
    )
    trans_ratio = j_filt / j_base
    expected_trans = 4.0 * math.exp(-3.0)
    assert _rel(trans_ratio, expected_trans) < 1.0e-13
    assert abs(a_filt - 4.25) < 1.0e-13
    m_filt["totalVsNormal"] = {
        "transmission": float(trans_ratio),
        "relErrTotal": _rel(trans_ratio, expected_trans),
        "ratioToNormalBarrier": float(trans_ratio / math.exp(-3.0)),
        "alphaErrFrom4p25": float(abs(a_filt - 4.25)),
    }

    # 1c. Pure Graham's law molar-mass scaling (M^{-1/2}) against auditProbeBase.
    j_mass, e_mass, a_mass, m_mass = check_probe(
        "auditProbeMass",
        {"c": 1.0, "T": 300.0, "area": PORES, "molarMass": M_AR, "theta": 0.0},
        {"c": 1.0, "T": 300.0, "molarMass": M_AR, "theta": 0.0},
    )
    graham = math.sqrt(M_HE / M_AR)
    graham_j_err = _rel(j_mass / j_base, graham)
    graham_e_err = _rel(e_mass / e_base, graham)
    assert graham_j_err < 1.0e-13 and graham_e_err < 1.0e-13
    assert abs(a_mass - a_base) < 1.0e-13
    m_mass["grahamScaling"] = {
        "expectedRatio": float(graham),
        "relErrJ": graham_j_err,
        "relErrE": graham_e_err,
    }

    # 1d. Simultaneous (c, area, T, molarMass, theta) scaling at fixed x = theta/T = 3.
    c_s, T_s, A_s, M_s, th_s = 2.5, 1200.0, 2.5e-6, M_AR, 3600.0
    j_scale, e_scale, a_scale, m_scale = check_probe(
        "auditProbeScale",
        {"c": c_s, "T": T_s, "area": A_s, "molarMass": M_s, "theta": th_s},
        {"c": c_s, "T": T_s, "area": A_s, "molarMass": M_s, "theta": th_s},
    )
    j_factor = (c_s / 1.0) * (A_s / PORES) * math.sqrt((T_s / 300.0) * (M_HE / M_s))
    e_factor = j_factor * (T_s / 300.0)
    scale_j_err = _rel(j_scale / j_filt, j_factor)
    scale_e_err = _rel(e_scale / e_filt, e_factor)
    scale_a_err = float(abs(a_scale - a_filt))
    assert scale_j_err < 1.0e-13 and scale_e_err < 1.0e-13 and scale_a_err < 1.0e-13
    m_scale["scaleInvariance"] = {
        "x": float(th_s / T_s),
        "relErrJ": scale_j_err,
        "relErrE": scale_e_err,
        "alphaDiff": scale_a_err,
    }

    # 1e. Zero-concentration vacuum limit (c = 0 -> j = 0, e = 0).
    j_zero, e_zero, _, m_zero = check_probe(
        "auditProbeZeroC",
        {"c": 0.0, "T": 600.0, "area": PORES, "molarMass": M_HE, "theta": 900.0},
        {"c": 0.0, "T": 600.0, "molarMass": M_HE, "theta": 900.0},
    )
    assert j_zero == 0.0 and e_zero == 0.0
    m_zero["zeroLimitExact"] = True

    # 1f. Small-x asymptotic limit (x = 1e-3): zero O(x) linear term.
    T_sm, th_sm = 1000.0, 1.0
    x_sm = th_sm / T_sm
    j_sm, _, a_sm, m_sm = check_probe(
        "auditProbeSmallX",
        {"c": 1.0, "T": T_sm, "area": PORES, "molarMass": M_HE, "theta": th_sm},
        {"c": 1.0, "T": T_sm, "molarMass": M_HE, "theta": th_sm},
    )
    j0_sm = j_base * math.sqrt(T_sm / 300.0)
    drop_sm = 1.0 - j_sm / j0_sm
    alpha_shift_sm = a_sm - 2.0
    assert abs(drop_sm - 0.5 * x_sm * x_sm) < x_sm**3
    assert abs(alpha_shift_sm - x_sm * x_sm) < 2.0 * (x_sm**3)
    m_sm["smallXLimit"] = {
        "x": float(x_sm),
        "fluxDrop": float(drop_sm),
        "quadraticDropResidual": float(abs(drop_sm - 0.5 * x_sm * x_sm)),
        "alphaShift": float(alpha_shift_sm),
        "quadraticAlphaResidual": float(abs(alpha_shift_sm - x_sm * x_sm)),
    }

    # 1g. Large-x Arrhenius asymptotic limit (x = 20, T = 180 K, theta = 3600 K).
    T_lg, th_lg = 180.0, 3600.0
    x_lg = th_lg / T_lg
    j_lg, _, a_lg, m_lg = check_probe(
        "auditProbeLargeX",
        {"c": 1.0, "T": T_lg, "area": PORES, "molarMass": M_HE, "theta": th_lg},
        {"c": 1.0, "T": T_lg, "molarMass": M_HE, "theta": th_lg},
    )
    j0_lg = j_base * math.sqrt(T_lg / 300.0)
    trans_lg = j_lg / j0_lg
    alpha_lg_exact = x_lg + 1.0 + 1.0 / (1.0 + x_lg)
    assert 0.0 < trans_lg < 1.0e-7
    assert x_lg + 1.0 < a_lg < x_lg + 1.0 + 1.0 / x_lg
    assert abs(a_lg - alpha_lg_exact) < 1.0e-12
    m_lg["largeXLimit"] = {
        "x": float(x_lg),
        "transmission": float(trans_lg),
        "alpha": float(a_lg),
        "excessAboveThetaPlusT": float(a_lg - (x_lg + 1.0)),
    }

    # ------------------------------------------------------------------
    # 2. Pair thermal filter crossover at fixed initial state (5 cases)
    # ------------------------------------------------------------------
    crossover_specs = (
        ("auditPairOpen", 0.0),
        ("auditPairBelow", 900.0),
        ("auditPairPeak", THETA_CROSSOVER),
        ("auditPairAbove", 1300.0),
        ("auditPairHigh", 1800.0),
    )
    pair_rows = {}
    for tag, th in crossover_specs:
        t, y, m = invoke("Pair", tag, 0.2, 0.05, theta=th)
        T1_0, T2_0 = float(y("T[1]")[0]), float(y("T[2]")[0])
        n1_0, n2_0 = float(y("n[1]")[0]), float(y("n[2]")[0])
        assert _rel(T1_0, PAIR_HOT) < 1.0e-12 and _rel(T2_0, PAIR_COLD) < 1.0e-12
        assert _rel(n1_0, PAIR_C1 * VOLUME) < 1.0e-12
        assert _rel(n2_0, PAIR_C2 * VOLUME) < 1.0e-12

        j1_0, j2_0 = float(y("j[1]")[0]), float(y("j[2]")[0])
        e1_0, e2_0 = float(y("e[1]")[0]), float(y("e[2]")[0])
        jn_0 = float(y("Jn")[0])
        je_0 = float(y("Je")[0])
        sig_0 = float(y("sigma")[0])
        assert abs(jn_0 - (j1_0 - j2_0)) < 1.0e-18
        assert abs(je_0 - (e1_0 - e2_0)) < 1.0e-15

        ref = _pair_spectral_quad(th)
        err_j1 = _rel(j1_0, ref["j1"])
        err_j2 = _rel(j2_0, ref["j2"])
        err_e1 = _rel(e1_0, ref["e1"])
        err_e2 = _rel(e2_0, ref["e2"])
        err_jn = float(abs(jn_0 - ref["Jn"]))
        err_je = float(abs(je_0 - ref["Je"]))
        err_sig = float(abs(sig_0 - ref["sigma"]))
        assert max(err_j1, err_j2, err_e1, err_e2) < 1.0e-12, (
            tag,
            err_j1,
            err_j2,
            err_e1,
            err_e2,
        )
        assert err_jn < 1.0e-14 and err_je < 1.0e-11 and err_sig < 1.0e-13, (
            tag,
            err_jn,
            err_je,
            err_sig,
        )

        m.update(
            theta=float(th),
            Jn0=jn_0,
            Je0=je_0,
            sigma0=sig_0,
            maxRelOneWayErr=float(max(err_j1, err_j2, err_e1, err_e2)),
            absErrJn=err_jn,
            absErrJe=err_je,
            absErrSigma=err_sig,
        )
        summary[tag] = m
        pair_rows[tag] = (jn_0, je_0, sig_0, m)

    jn_o, je_o, sig_o, _ = pair_rows["auditPairOpen"]
    jn_b, je_b, sig_b, _ = pair_rows["auditPairBelow"]
    jn_p, je_p, sig_p, m_peak = pair_rows["auditPairPeak"]
    jn_a, je_a, sig_a, _ = pair_rows["auditPairAbove"]
    jn_h, je_h, sig_h, _ = pair_rows["auditPairHigh"]

    assert abs(jn_o) < 1.0e-16 and je_o > 0.047
    assert jn_o < jn_b < jn_p and jn_p > jn_a > jn_h > 0.0
    assert je_o < je_b < je_p and je_p > je_a > je_h > je_o
    assert sig_o > sig_b > sig_p > sig_a > sig_h > 0.0

    je_boost = float((je_p - je_o) / je_o)
    sig_drop = float((sig_o - sig_p) / sig_o)
    assert je_boost > 0.148 and sig_drop > 0.249
    m_peak["crossover"] = {
        "thetaStar_K": float(THETA_CROSSOVER),
        "JeBoostFraction": je_boost,
        "sigmaDropFraction": sig_drop,
        "JnPeak_mol_s": float(jn_p),
        "JePeak_W": float(je_p),
        "sigmaPeak_W_K": float(sig_p),
    }

    # ------------------------------------------------------------------
    # 3. Mixture adiabatic temperature reversal and label swap (3 cases)
    # ------------------------------------------------------------------
    def check_mixture(tag, fraction, theta, end, step):
        t, y, m = invoke(
            "Mixture", tag, end, step, fraction=fraction, theta=theta, bathG=0.0
        )
        mask = _dedup(t)
        tu = t[mask]
        assert tu[0] == 0.0 and abs(tu[-1] - end) < 1.0e-9
        assert np.all(np.diff(tu) > 0.0)

        T1 = y("T[1]")[mask]
        T2 = y("T[2]")[mask]
        n11 = y("n[1,1]")[mask]
        n12 = y("n[1,2]")[mask]
        n21 = y("n[2,1]")[mask]
        n22 = y("n[2,2]")[mask]
        U1 = y("U[1]")[mask]
        U2 = y("U[2]")[mask]
        j11 = y("j[1,1]")[mask]
        j12 = y("j[1,2]")[mask]
        j21 = y("j[2,1]")[mask]
        j22 = y("j[2,2]")[mask]
        e11 = y("e[1,1]")[mask]
        e12 = y("e[1,2]")[mask]
        e21 = y("e[2,1]")[mask]
        e22 = y("e[2,2]")[mask]
        cur1 = y("current[1]")[mask]
        cur2 = y("current[2]")[mask]
        pwr = y("power")[mask]
        sig = y("sigma")[mask]
        sgen = y("Sgen")[mask]
        heat1 = y("heat[1]")[mask]
        heat2 = y("heat[2]")[mask]

        # Adiabatic species and energy conservation sanity checks.
        species_err = max(_err(n11 + n21 - INVENTORY), _err(n12 + n22 - INVENTORY))
        u_tot_ref = 2.0 * 1.5 * R * BATH_T * INVENTORY
        energy_err = _err(U1 + U2 - u_tot_ref)
        adiabatic_err = max(_err(heat1), _err(heat2))
        assert species_err < 1.0e-14 and energy_err < 1.0e-11 and adiabatic_err < 1.0e-14

        # Common-energy-per-mole prerequisite of the reversal theorem.
        eps1_ref = _mean_energy_over_r(T1, theta)
        eps2_ref = _mean_energy_over_r(T2, theta)
        eps1_got = (e11 + e12) / ((j11 + j12) * R)
        eps2_got = (e21 + e22) / ((j21 + j22) * R)
        common_eps_err = max(_err(eps1_got - eps1_ref), _err(eps2_got - eps2_ref))
        assert common_eps_err < 1.0e-11, (tag, common_eps_err)

        # Exact first-law reversal identity on cell 1:
        # d/dt [Psi_theta(T1) - ln(N1 / N0)] = Jin (eps(T2) - eps(T1)) / [N1 (eps(T1) - 1.5 T1)]
        N1 = n11 + n12
        Jin = j21 + j22
        rate = Jin * (eps2_ref - eps1_ref) / (N1 * (eps1_ref - 1.5 * T1))
        integral = CubicSpline(tu, rate).antiderivative()(tu)
        delta_psi = _psi_invariant(T1, theta) - np.log(N1 / INVENTORY)
        id_err = _err(delta_psi - integral)
        assert id_err < 1.0e-6, (tag, id_err)

        # Orientation-normalized temperature splitting: positive initially for fraction != 0.5.
        sign = 1.0 if fraction > 0.5 else -1.0
        gap = T2 - T1
        oriented = sign * gap
        i_peak = int(np.argmax(oriented))
        i_trough = int(np.argmin(oriented))
        t_peak = float(tu[i_peak])
        t_trough = float(tu[i_trough])
        peak_val = float(oriented[i_peak])
        trough_val = float(oriented[i_trough])

        # Locate the unique positive-to-negative reversal of oriented gap after the initial peak.
        cross_idx = np.where((oriented[:-1] > 0.0) & (oriented[1:] <= 0.0))[0]
        assert len(cross_idx) == 1, (tag, cross_idx)
        c0 = int(cross_idx[0])
        gap_spline = CubicSpline(tu, oriented)
        t_cross = float(brentq(gap_spline, float(tu[c0]), float(tu[c0 + 1]), xtol=1.0e-13))
        assert abs(float(gap_spline(t_cross))) < 1.0e-9
        assert 0.0 < t_peak < t_cross < t_trough < end

        # Reversal theorem turning point: |integral| peaks right at t_cross and decays toward 0.
        oriented_int = sign * integral
        i_int_peak = int(np.argmax(oriented_int))
        t_int_peak = float(tu[i_int_peak])
        int_peak = float(oriented_int[i_int_peak])
        assert int_peak > 0.03
        assert abs(t_int_peak - t_cross) <= 2.0 * step + 1.0e-9
        assert abs(float(delta_psi[-1])) < 1.0e-2 * int_peak

        m.update(
            fraction=float(fraction),
            theta=float(theta),
            peakGap_K=float(gap[i_peak]),
            tPeak_s=t_peak,
            tCross_s=t_cross,
            troughGap_K=float(gap[i_trough]),
            tTrough_s=t_trough,
            endGap_K=float(gap[-1]),
            identityErr=id_err,
            commonEnergyErr_K=common_eps_err,
            invariantPeak=int_peak,
            invariantEnd=float(delta_psi[-1]),
            speciesErr=species_err,
            energyErr=energy_err,
        )
        summary[tag] = m
        return {
            "t": tu,
            "T1": T1,
            "T2": T2,
            "gap": gap,
            "n": ((n11, n12), (n21, n22)),
            "cur": (cur1, cur2),
            "pwr": pwr,
            "sig": sig,
            "sgen": sgen,
            "t_cross": t_cross,
            "peak": peak_val,
            "trough": trough_val,
            "m": m,
        }

    # 3a. Unfiltered adiabatic reversal (fraction = 0.8, theta = 0).
    mix_plain = check_mixture("auditMixPlain", 0.8, 0.0, 60.0, 0.02)
    assert mix_plain["peak"] > 12.7 and mix_plain["trough"] < -3.4
    assert 4.8 < mix_plain["t_cross"] < 4.9
    assert abs(float(mix_plain["gap"][-1])) < 1.0e-3

    # 3b. Left-right label swap (fraction = 0.2, theta = 0) vs auditMixPlain.
    mix_swap = check_mixture("auditMixSwap", 0.2, 0.0, 60.0, 0.02)
    grid = np.linspace(0.0, 60.0, 3001)

    def interp(rec, arr):
        return CubicSpline(rec["t"], arr)(grid)

    t_swap_err = max(
        _err(interp(mix_swap, mix_swap["T1"]) - interp(mix_plain, mix_plain["T2"])),
        _err(interp(mix_swap, mix_swap["T2"]) - interp(mix_plain, mix_plain["T1"])),
    )
    gap_swap_err = _err(
        interp(mix_swap, mix_swap["gap"]) + interp(mix_plain, mix_plain["gap"])
    )
    n_swap_err = max(
        _err(
            interp(mix_swap, mix_swap["n"][0][k])
            - interp(mix_plain, mix_plain["n"][1][k])
        )
        for k in (0, 1)
    )
    n_swap_err = max(
        n_swap_err,
        max(
            _err(
                interp(mix_swap, mix_swap["n"][1][k])
                - interp(mix_plain, mix_plain["n"][0][k])
            )
            for k in (0, 1)
        ),
    )
    cur_swap_err = max(
        _err(
            interp(mix_swap, mix_swap["cur"][k])
            + interp(mix_plain, mix_plain["cur"][k])
        )
        for k in (0, 1)
    )
    pwr_swap_err = _err(
        interp(mix_swap, mix_swap["pwr"]) + interp(mix_plain, mix_plain["pwr"])
    )
    sig_swap_err = _err(
        interp(mix_swap, mix_swap["sig"]) - interp(mix_plain, mix_plain["sig"])
    )
    sgen_swap_err = _err(
        interp(mix_swap, mix_swap["sgen"]) - interp(mix_plain, mix_plain["sgen"])
    )
    cross_swap_err = float(abs(mix_swap["t_cross"] - mix_plain["t_cross"]))

    assert t_swap_err < 1.0e-6 and gap_swap_err < 1.0e-6
    assert n_swap_err < 1.0e-13 and cur_swap_err < 1.0e-13 and pwr_swap_err < 1.0e-10
    assert sig_swap_err < 1.0e-12 and sgen_swap_err < 1.0e-11 and cross_swap_err < 1.0e-6
    mix_swap["m"]["labelSwap"] = {
        "T_err_K": t_swap_err,
        "gap_err_K": gap_swap_err,
        "n_err_mol": n_swap_err,
        "current_err_mol_s": cur_swap_err,
        "power_err_W": pwr_swap_err,
        "sigma_err_W_K": sig_swap_err,
        "Sgen_err_J_K": sgen_swap_err,
        "cross_err_s": cross_swap_err,
    }

    # 3c. Filtered adiabatic reversal (fraction = 0.8, theta = 900 K).
    mix_filt = check_mixture("auditMixFiltered", 0.8, 900.0, 600.0, 0.05)
    assert mix_filt["peak"] > 35.9 and mix_filt["trough"] < -4.0
    assert 36.0 < mix_filt["t_cross"] < 36.6
    assert abs(float(mix_filt["gap"][-1])) < 0.02
    assert mix_filt["peak"] > 2.5 * mix_plain["peak"]
    assert mix_filt["t_cross"] > 5.0 * mix_plain["t_cross"]
    mix_filt["m"]["filterComparison"] = {
        "peakAmplification": float(mix_filt["peak"] / mix_plain["peak"]),
        "crossingDelayRatio": float(mix_filt["t_cross"] / mix_plain["t_cross"]),
    }

    # Guarantee strict JSON compatibility (no NaN/Inf, no non-serializable types).
    json.dumps(summary, allow_nan=False)
    return summary
