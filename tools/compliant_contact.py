"""Compliant-contact calibration and rigid-limit qualification utilities.

Pure-Python, engine-agnostic mathematical calibration for Sollab's non-adhesive
Kelvin-Voigt contact law (``Sollab.Mechanics.CompliantStop1D``), an exact
piecewise closed-form contrast helper for MSL 4.1.0 ``ElastoGap`` (symmetric
damping clamp), and a 3-gate observable-based rigid-limit qualification auditor:

  1. Calibration:
     - ``half_release_phase(zeta)``: unified smooth kernel phi(zeta) = w0*t_{N=0}/2
       with a 5th-order Taylor expansion around critical damping (|zeta - 1| <= 1e-3)
       and overflow-safe large-zeta asymptotics.
     - ``log_restitution_clipped_kv(zeta)`` / ``restitution_clipped_kv(zeta)``:
       exact closed-form restitution e(zeta) in (0, 1] for ``CompliantStop1D``,
       overflow-safe up to float64 max.
     - ``damping_for_restitution(e, c, m_eff)``: scalar inverse calibration solving
       ln e(zeta) = ln e using factored square roots and near-elastic Newton/Brent
       precision (fail-closed on e <= 0, e > 1, non-positive c/m_eff, or overflow).
     - ``predict_clipped_kv_impact(c, d, m_eff, v0, external_normal_force=0.0)``:
       companion zero-load impact predictor using log-domain penetration formulas
       so extreme-damping penetrations stay representable; distinguishes force
       release t_{N=0} from geometric clearance t_clear = t_{N=0} + 2*zeta/w0,
       peak penetration, peak normal load (zeta = 1/2 interior vs onset branch),
       residual compression delta_sep, clipped-unloading heat 0.5*c*delta_sep^2,
       and external-load impulse validity ratios.
     - ``restitution_elastogap(zeta)``: exact closed-form piecewise restitution for
       MSL 4.1.0 ``ElastoGap`` (n=1, symmetric clamp |f_d| <= |f_c|, large-beta
       asymptote 1/(sqrt(2)*beta) vs CompliantStop1D's 1/beta^2).

  2. Rigid-limit qualification protocol (observable-based, fail-closed):
     - ``reconstruct_active_delta(h, active)``: reconstructs nonnegative active
       penetration delta = max(0, -h) when active, else 0.
     - ``extract_contact_episodes(...)`` and ``extract_event_sequence(...)``:
       preserve duplicate-time event rows in file order, separate availability,
       geometric compression (delta), and force-bearing (N) intervals, compute
       coverage over the full impulse-bearing support (including any non-zero
       onset bracket), count scheduled interior times actually present in the
       trajectory, enforce per-episode and cumulative omitted-impulse budgets,
       and integrate exact overlap impulses (including sub-grid intervals).
     - ``audit_numerical_refinement(...)`` (Gate 1): independent solver-tolerance
       and output-grid refinement (forbidding confounded refinement) checking
       declared observables, matched pulses, pulse coverage, and event signatures.
     - ``audit_stiffness_convergence(...)`` (Gate 2): geometrically spaced
       stiffness refinement at a documented damping policy, log-normalized
       shrinkage, exact power-law empirical order (equal or unequal ratios, no
       upward order clamping), Richardson remaining-bias bound, event-sequence
       stability, and complete geometric/curvature penetration budgets.
     - ``audit_ratio_sensitivity(...)`` (Gate 3): independent per-path
       qualification, cross-gate tolerance checks, three-way pairwise separation
       bounds (``AGREED_WITHIN_TOL``, ``CONFIRMED_SHIFT``, ``UNRESOLVED``), and
       explicit single-path isolation/declared-ratio gating yielding
       ``CONVERGED_RIGID_LIKE``, ``CONVERGED_DECLARED_RATIO``,
       ``CONVERGED_PATH_DEPENDENT``, ``INCONCLUSIVE_WITHIN_PATH_UNCERTAINTY``,
       ``RATIO_UNEXPLORED``, or ``PATH_UNQUALIFIED``.
"""

from __future__ import annotations

import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.optimize import brentq


# ---------------------------------------------------------------------------
# 1. Exact clipped Kelvin-Voigt calibration (Sollab.Mechanics.CompliantStop1D)
# ---------------------------------------------------------------------------

_CRITICAL_SERIES_HALF_WIDTH = 1.0e-3
_LARGE_ZETA_ASYMP_THRESHOLD = 1.0e8


def _validate_finite(name: str, value: float) -> float:
    v = float(value)
    if not math.isfinite(v):
        raise ValueError(f"{name} must be finite; got {value!r}")
    return v


def _validate_nonneg(name: str, value: float) -> float:
    v = _validate_finite(name, value)
    if v < 0.0:
        raise ValueError(f"{name} must be >= 0; got {v}")
    return v


def _validate_pos(name: str, value: float) -> float:
    v = _validate_finite(name, value)
    if v <= 0.0:
        raise ValueError(f"{name} must be > 0; got {v}")
    return v


def _validate_nonneg_allow_inf(name: str, value: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float, np.floating, np.integer)):
        raise ValueError(f"{name} must be a nonnegative real number; got {value!r}")
    v = float(value)
    if math.isnan(v) or v < 0.0:
        raise ValueError(f"{name} must be >= 0 and non-NaN; got {value!r}")
    return v


def _safe_exp(log_x: float) -> float:
    """Exponentiate without OverflowError/UnderflowError (IEEE inf / 0.0 at limits)."""
    if log_x < -745.1332191019412:
        return 0.0
    if log_x > 709.782712893384:
        return math.inf
    return math.exp(log_x)


def half_release_phase(zeta: float) -> float:
    """Return phi(zeta) = omega0 * t_{N=0} / 2 for clipped Kelvin-Voigt contact.

    Exact definition:
      - zeta = 0: pi / 2
      - 0 < zeta < 1: arccos(zeta) / sqrt(1 - zeta^2)
      - zeta = 1: 1
      - zeta > 1: arccosh(zeta) / sqrt(zeta^2 - 1)

    Uses a 5th-order Taylor expansion in u = zeta - 1 for |u| <= 1e-3
    (machine-precision smooth across zeta = 1) and overflow-safe asymptotics
    for zeta > 1e8.
    """
    z = _validate_nonneg("zeta", zeta)
    if z == 0.0:
        return 0.5 * math.pi
    u = z - 1.0
    if abs(u) <= _CRITICAL_SERIES_HALF_WIDTH:
        return 1.0 + u * (
            -1.0 / 3.0
            + u * (
                2.0 / 15.0
                + u * (
                    -2.0 / 35.0
                    + u * (8.0 / 315.0 - (8.0 / 693.0) * u)
                )
            )
        )
    if z < 1.0:
        return math.acos(z) / math.sqrt((1.0 - z) * (1.0 + z))
    if z > _LARGE_ZETA_ASYMP_THRESHOLD:
        return (math.log(2.0) + math.log(z)) / z
    return math.acosh(z) / math.sqrt((z - 1.0) * (z + 1.0))


def log_restitution_clipped_kv(zeta: float) -> float:
    """Return ln(e_clipped(zeta)) = -2 * zeta * half_release_phase(zeta).

    Overflow-safe up to float64 max: for zeta > 1e8, uses the exact cancellation-free
    asymptote ``-2 * (ln 2 + ln zeta)`` without multiplying ``2 * zeta``.
    """
    z = _validate_nonneg("zeta", zeta)
    if z == 0.0:
        return 0.0
    if z > _LARGE_ZETA_ASYMP_THRESHOLD:
        return -2.0 * (math.log(2.0) + math.log(z))
    return -2.0 * z * half_release_phase(z)


def restitution_clipped_kv(zeta: float) -> float:
    """Exact isolated zero-load restitution e(zeta) in [0, 1] for CompliantStop1D."""
    log_e = log_restitution_clipped_kv(zeta)
    if log_e == 0.0:
        return 1.0
    return math.exp(log_e)


def damping_for_restitution(e: float, c: float, m_eff: float) -> dict[str, float]:
    """Invert e_clipped(zeta) for CompliantStop1D damping d at given (c, m_eff).

    Uses factored square roots ``sqrt(c)*sqrt(m_eff)`` and ``sqrt(c)/sqrt(m_eff)``
    to preserve representable values at extreme scales, and cancellation-free
    near-elastic inversion down to ``nextafter(1.0, 0.0)``.
    """
    e_val = _validate_finite("e", e)
    c_val = _validate_pos("c", c)
    m_val = _validate_pos("m_eff", m_eff)
    if e_val <= 0.0:
        raise ValueError(
            f"target restitution e must be > 0 for clipped Kelvin-Voigt (got {e_val}); "
            "CompliantStop1D has strictly positive restitution for all finite damping "
            "(use UnilateralStop1D(e=0) or an exact plastic impulse solve for e = 0)"
        )
    if e_val > 1.0:
        raise ValueError(f"target restitution e must be <= 1; got {e_val}")

    sqrt_c = math.sqrt(c_val)
    sqrt_m = math.sqrt(m_val)
    omega0 = sqrt_c / sqrt_m
    sqrt_cm = sqrt_c * sqrt_m
    if not (math.isfinite(omega0) and omega0 > 0.0 and math.isfinite(sqrt_cm) and sqrt_cm > 0.0):
        raise ValueError(
            f"omega0 or sqrt(c*m_eff) overflowed/underflowed for c={c_val}, m_eff={m_val}"
        )

    if e_val == 1.0:
        zeta = 0.0
        e_achieved = 1.0
    else:
        # Cancellation-free log(e) near e = 1
        delta_e = e_val - 1.0
        target_log_e = math.log1p(delta_e) if abs(delta_e) < 0.25 else math.log(e_val)
        if abs(delta_e) < 1.0e-10:
            # Near zeta -> 0+: -ln e = pi*zeta - 2*zeta^2 + (pi/6)*zeta^3 + O(zeta^4)
            # Two Newton steps give machine precision even at e = nextafter(1.0, 0.0).
            s = -target_log_e
            zeta = s / math.pi
            for _ in range(3):
                f_val = math.pi * zeta - 2.0 * zeta * zeta - s
                df_val = math.pi - 4.0 * zeta
                zeta -= f_val / df_val
            zeta = max(0.0, zeta)
        else:
            zeta_hi = max(1.0, 1.0 / math.sqrt(e_val))
            while log_restitution_clipped_kv(zeta_hi) > target_log_e:
                zeta_hi *= 2.0
                if not math.isfinite(zeta_hi):
                    raise ValueError(f"failed to bracket zeta for target restitution e={e_val}")
            z_scale = min(1.0, max(1.0e-15, -target_log_e / math.pi))
            zeta = float(
                brentq(
                    lambda z: log_restitution_clipped_kv(z) - target_log_e,
                    0.0,
                    zeta_hi,
                    xtol=max(1.0e-300, 1.0e-14 * z_scale),
                    rtol=1.0e-14,
                    maxiter=200,
                )
            )
        e_achieved = restitution_clipped_kv(zeta)

    d_val = 2.0 * zeta * sqrt_cm
    if not math.isfinite(d_val):
        raise ValueError(f"computed damping d overflowed for e={e_val}, c={c_val}, m_eff={m_val}")
    if e_val < 1.0 and d_val == 0.0:
        raise ValueError(
            f"computed damping d underflowed to 0.0 for e={e_val}, c={c_val}, m_eff={m_val}"
        )

    return {
        "e_target": e_val,
        "e_achieved": e_achieved,
        "zeta": zeta,
        "beta": 2.0 * zeta,
        "c": c_val,
        "m_eff": m_val,
        "d": d_val,
        "omega0": omega0,
    }


def predict_clipped_kv_impact(
    c: float,
    d: float,
    m_eff: float,
    v0: float,
    external_normal_force: float = 0.0,
) -> dict[str, Any]:
    """Predict isolated zero-load impact observables for CompliantStop1D.

    Uses log-domain penetration products so ``delta_max`` and ``delta_sep`` stay
    representable even when ``e`` underflows at extreme damping (e.g. zeta ~ 1e180).

    Distinguishes:
      - ``t_force_release`` (t_{N=0}): instant when N = c*delta + d*v_pen drops to 0.
        At this instant residual compression is ``delta_sep`` and remaining spring
        energy is ``stored_at_force_release = 0.5*c*delta_sep^2``.
      - ``t_clearance`` (t_clear = t_{N=0} + 2*zeta/omega0): instant when the body
        finishes coasting out of delta > 0 under zero external load. By clearance,
        the entire ``stored_at_force_release`` appears as additional clipped-unloading
        heat (``heat_clipped_unloading``).
      - ``N_max``: interior peak for zeta < 0.5; right-hand onset limit d*v0 for
        zeta >= 0.5 (flagged by ``N_max_at_onset = True``).
    """
    c_val = _validate_pos("c", c)
    d_val = _validate_nonneg("d", d)
    m_val = _validate_pos("m_eff", m_eff)
    v_val = _validate_pos("v0", v0)
    f_ext = _validate_finite("external_normal_force", external_normal_force)

    sqrt_c = math.sqrt(c_val)
    sqrt_m = math.sqrt(m_val)
    omega0 = sqrt_c / sqrt_m
    sqrt_cm = sqrt_c * sqrt_m
    if not (math.isfinite(omega0) and omega0 > 0.0 and math.isfinite(sqrt_cm) and sqrt_cm > 0.0):
        raise ValueError(f"omega0 or sqrt(c*m_eff) overflowed/underflowed for c={c_val}, m_eff={m_val}")

    zeta = (0.5 * d_val) / sqrt_cm
    if not math.isfinite(zeta):
        raise ValueError(f"zeta overflowed for c={c_val}, d={d_val}, m_eff={m_val}")

    phi = half_release_phase(zeta)
    log_e = log_restitution_clipped_kv(zeta)
    e = 1.0 if log_e == 0.0 else math.exp(log_e)

    t_peak_pen = phi / omega0
    t_force_release = (2.0 * phi) / omega0
    t_clearance = t_force_release + (2.0 * zeta) / omega0

    # Full log-domain products avoid intermediate overflow (e.g. v0/omega0) and underflow
    log_v0 = math.log(v_val)
    log_m = math.log(m_val)
    log_c = math.log(c_val)
    log_scale_len = log_v0 - math.log(omega0)
    delta_max = _safe_exp(log_scale_len + 0.5 * log_e)
    if zeta == 0.0:
        log_delta_sep = -math.inf
        delta_sep = 0.0
    else:
        log_delta_sep = log_scale_len + math.log(2.0) + math.log(zeta) + log_e
        delta_sep = _safe_exp(log_delta_sep)

    if zeta < 0.5:
        s = math.sqrt((1.0 - zeta) * (1.0 + zeta))
        t_peak_force = (3.0 * math.acos(zeta) - math.pi) / (omega0 * s)
        N_max = v_val * sqrt_cm * math.exp(-zeta * omega0 * t_peak_force)
        N_max_at_onset = False
    else:
        t_peak_force = 0.0
        N_max = d_val * v_val
        N_max_at_onset = True

    impulse = m_val * (1.0 + e) * v_val
    energy_in = _safe_exp(math.log(0.5) + log_m + 2.0 * log_v0)
    # Log-safe stored_at_force_release: 0.5 * c * delta_sep^2
    if zeta == 0.0:
        stored_at_force_release = 0.0
    else:
        stored_at_force_release = _safe_exp(math.log(0.5) + log_c + 2.0 * log_delta_sep)
    heat_total = energy_in * (1.0 - e * e)
    heat_clipped_unloading = stored_at_force_release
    heat_force_phase = max(0.0, heat_total - heat_clipped_unloading)

    f_ext_abs = abs(f_ext)
    ext_imp_force = f_ext_abs * t_force_release
    ext_imp_clear = f_ext_abs * t_clearance
    rebound_mom = _safe_exp(log_m + log_e + log_v0)
    ext_ratio_rebound = (
        ext_imp_clear / rebound_mom if rebound_mom > 0.0 else (0.0 if f_ext_abs == 0.0 else math.inf)
    )
    ext_ratio_approach = ext_imp_force / (m_val * v_val)

    return {
        "c": c_val,
        "d": d_val,
        "m_eff": m_val,
        "v0": v_val,
        "omega0": omega0,
        "zeta": zeta,
        "beta": 2.0 * zeta,
        "e": e,
        "log_e": log_e,
        "t_peak_penetration": t_peak_pen,
        "t_peak_force": t_peak_force,
        "t_force_release": t_force_release,
        "t_clearance": t_clearance,
        "delta_max": delta_max,
        "delta_sep": delta_sep,
        "N_max": N_max,
        "N_max_at_onset": N_max_at_onset,
        "impulse": impulse,
        "energy_in": energy_in,
        "stored_at_force_release": stored_at_force_release,
        "heat_force_phase": heat_force_phase,
        "heat_clipped_unloading": heat_clipped_unloading,
        "heat_total": heat_total,
        "external_normal_force": f_ext,
        "external_impulse_force_phase": ext_imp_force,
        "external_impulse_clearance": ext_imp_clear,
        "external_impulse_ratio_rebound": ext_ratio_rebound,
        "external_impulse_ratio_approach": ext_ratio_approach,
    }


def restitution_elastogap(zeta: float) -> float:
    """Exact closed-form piecewise restitution for MSL 4.1.0 ``ElastoGap`` (n=1, symmetric clamp).

    MSL ``ElastoGap`` clamps damping symmetrically on both compression and rebound
    (``|f_d| <= |f_c|``). Compression begins with ``f_d = +x`` (exact harmonic motion
    ``x'' + 2x = 0``) until ``tan(sqrt(2)*t1) = 2*sqrt(2)*zeta``, followed by linear
    Kelvin-Voigt motion ``x'' + 2*zeta*x' + x = 0`` until rebound force release
    ``x + 2*zeta*x' = 0``. Large-damping asymptote: ``1 / (sqrt(2) * 2 * zeta)``.
    """
    z = _validate_nonneg("zeta", zeta)
    if z == 0.0:
        return 1.0
    if z > _LARGE_ZETA_ASYMP_THRESHOLD:
        return (0.5 / math.sqrt(2.0)) / z

    d = 2.0 * z
    s2 = math.sqrt(2.0)
    theta1 = math.atan(s2 * d)
    x1 = math.sin(theta1) / s2
    v1 = math.cos(theta1)

    if abs(z - 1.0) <= 1.0e-3:
        # Exact closed-form universal entire-function kernel across critical damping z = 1:
        # q = 1 - z^2; S(q,t2)/C(q,t2) = R = (x1 + 2*z*v1) / (z*x1 + (2*z^2 - 1)*v1),
        # t2 = R * sum_{k>=0} (-q*R^2)^k / (2k+1), v_sep = exp(-z*t2) * (v1*C - (x1 + z*v1)*S).
        q = (1.0 - z) * (1.0 + z)
        r_ratio = (x1 + d * v1) / (z * x1 + (2.0 * z * z - 1.0) * v1)
        u2 = q * r_ratio * r_ratio
        term = 1.0
        t2_scale = 1.0
        for k in range(1, 10):
            term *= -u2
            t2_scale += term / (2 * k + 1)
        t2 = r_ratio * t2_scale

        qt2 = q * t2 * t2
        c_val = 1.0
        s_scale = 1.0
        c_term = 1.0
        s_term = 1.0
        for k in range(1, 9):
            c_term *= -qt2 / ((2 * k - 1) * (2 * k))
            s_term *= -qt2 / ((2 * k) * (2 * k + 1))
            c_val += c_term
            s_scale += s_term
        s_val = t2 * s_scale
        v_sep = math.exp(-z * t2) * (v1 * c_val - (x1 + z * v1) * s_val)
        return float(-v_sep)

    if z < 1.0:
        wd = math.sqrt((1.0 - z) * (1.0 + z))
        a_coef = x1
        b_coef = (v1 + z * x1) / wd
        c_cos = (z * z - wd * wd) * a_coef - 2.0 * z * wd * b_coef
        c_sin = (z * z - wd * wd) * b_coef + 2.0 * z * wd * a_coef
        ang = math.atan2(-c_cos, c_sin)
        if ang <= 0.0:
            ang += math.pi
        t2 = ang / wd
        v_sep = math.exp(-z * t2) * (
            (wd * b_coef - z * a_coef) * math.cos(wd * t2)
            - (wd * a_coef + z * b_coef) * math.sin(wd * t2)
        )
        return float(-v_sep)

    # Overdamped (z > 1 + 1e-4): cancellation-free roots r2 = -(z + g), r1 = -1/(z + g)
    g = math.sqrt((z - 1.0) * (z + 1.0))
    zp = z + g
    r2 = -zp
    r1 = -1.0 / zp
    c1 = (v1 - r2 * x1) / (2.0 * g)
    c2 = (r1 * x1 - v1) / (2.0 * g)
    # x''(t2) = 0 -> exp(2*g*t2) = (-c2/c1) * (r2/r1)^2 = (-c2/c1) * zp^4
    log_ratio = math.log(-c2 / c1) + 4.0 * math.log(zp)
    t2 = log_ratio / (2.0 * g)
    v_sep = c1 * r1 * (1.0 - r1 / r2) * math.exp(r1 * t2)
    return float(-v_sep)


def elastogap_large_beta_asymptote(zeta: float) -> float:
    """Large-damping asymptote 1 / (sqrt(2) * 2 * zeta) for MSL ElastoGap (beta >> 1 only)."""
    z = _validate_pos("zeta", zeta)
    return (0.5 / math.sqrt(2.0)) / z


# ---------------------------------------------------------------------------
# 2. Contact-episode and event-sequence extraction (order-preserving)
# ---------------------------------------------------------------------------

def _as_1d_finite(name: str, arr: Sequence[float], expected_len: int | None = None) -> np.ndarray:
    a = np.asarray(arr, dtype=float)
    if a.ndim != 1:
        raise ValueError(f"{name} must be 1-D; got shape {a.shape}")
    if a.size < 2:
        raise ValueError(f"{name} must have at least 2 samples; got {a.size}")
    if expected_len is not None and a.size != expected_len:
        raise ValueError(f"{name} length {a.size} does not match time length {expected_len}")
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} contains non-finite values")
    return a


def reconstruct_active_delta(h: Sequence[float], active: Sequence[float]) -> np.ndarray:
    """Reconstruct nonnegative active penetration delta = max(0, -h) when active, else 0.

    Use this whenever ``CompliantStop1D.delta`` is protected and not emitted to the
    MAT file: raw ``gap`` or ``h`` may be negative while a finite-surface port is
    unavailable (``active == False``).
    """
    h_arr = _as_1d_finite("h", h)
    act_arr = _as_1d_finite("active", active, h_arr.size)
    return np.where(act_arr >= 0.5, np.maximum(0.0, -h_arr), 0.0)


def _contiguous_runs(mask: np.ndarray) -> list[tuple[int, int]]:
    runs: list[tuple[int, int]] = []
    n = mask.size
    i = 0
    while i < n:
        if mask[i]:
            j = i
            while j + 1 < n and mask[j + 1]:
                j += 1
            runs.append((i, j))
            i = j + 1
        else:
            i += 1
    return runs


def _trapz_slice(t: np.ndarray, y: np.ndarray, i0: int, i1: int) -> float:
    """Order-preserving trapezoid quadrature on inclusive slice [i0, i1].

    Duplicate-time pre/post event rows have dt = 0 and contribute 0 cleanly.
    """
    if i1 <= i0:
        return 0.0
    dt = np.diff(t[i0 : i1 + 1])
    avg = 0.5 * (y[i0:i1] + y[i0 + 1 : i1 + 1])
    return float(np.dot(dt, avg))


def _unique_times_in_range(t_slice: np.ndarray, t_lo: float, t_hi: float) -> tuple[np.ndarray, int, float]:
    """Return unique timestamps in ``t_slice``, strictly-interior count on (t_lo, t_hi), and max_dt."""
    eps = 1.0e-15 * max(1.0, abs(t_lo), abs(t_hi))
    vals = [float(t_slice[0])]
    for x in t_slice[1:]:
        fx = float(x)
        if fx - vals[-1] > eps:
            vals.append(fx)
    uniq = np.asarray(vals, dtype=float)
    interior = int(np.sum((uniq > t_lo + eps) & (uniq < t_hi - eps)))
    if uniq.size >= 2:
        max_dt = float(np.max(np.diff(uniq)))
    else:
        max_dt = float(max(0.0, t_hi - t_lo))
    return uniq, interior, max_dt


def _count_present_scheduled_interior(
    uniq_times: np.ndarray,
    sched_sorted: np.ndarray,
    t_lo: float,
    t_hi: float,
) -> int:
    """Count distinct strictly-interior scheduled timestamps present in ``uniq_times``."""
    eps_end = 1.0e-15 * max(1.0, abs(t_lo), abs(t_hi))
    eps_match = 1.0e-11 * max(1.0, abs(t_lo), abs(t_hi))
    interior = uniq_times[(uniq_times > t_lo + eps_end) & (uniq_times < t_hi - eps_end)]
    if interior.size == 0 or sched_sorted.size == 0:
        return 0
    idx = np.searchsorted(sched_sorted, interior)
    matched_sched_indices: set[int] = set()
    for ti, pos in zip(interior, idx):
        t_val = float(ti)
        best_idx: int | None = None
        best_err = eps_match + 1.0
        for cand in (int(pos) - 1, int(pos)):
            if 0 <= cand < sched_sorted.size:
                sc = float(sched_sorted[cand])
                if not (t_lo + eps_end < sc < t_hi - eps_end):
                    continue
                err = abs(sc - t_val)
                if err <= eps_match and err < best_err:
                    best_err = err
                    best_idx = cand
        if best_idx is not None:
            matched_sched_indices.add(best_idx)
    return len(matched_sched_indices)


def extract_contact_episodes(
    name: str,
    t: Sequence[float],
    delta: Sequence[float],
    N: Sequence[float],
    *,
    gap_rate: Sequence[float] | None = None,
    available: Sequence[float] | None = None,
    active: Sequence[float] | None = None,
    N_tol: float = 1.0e-9,
    delta_tol: float = 1.0e-12,
    scheduled_times: Sequence[float] | None = None,
) -> dict[str, Any]:
    """Extract availability, geometric-compression, and force-bearing episodes.

    Preserves duplicate-time pre/post event rows in file order. Refuses negative
    ``delta`` or ``N``, nonzero ``delta`` or ``N`` while ``active`` is false, and
    non-finite tolerances or scheduled grids.

    Pulse coverage (``max_dt``, ``max_dt_fraction``, ``n_scheduled_interior``) is
    computed over the full support ``[t_bracket_start, t_off]`` used for impulse
    quadrature, so an unsampled onset bracket cannot be hidden from Gate 1.
    Scheduled interior counts only include scheduled timestamps actually present
    in the trajectory ``t``.
    """
    n_tol = _validate_nonneg("N_tol", N_tol)
    d_tol = _validate_nonneg("delta_tol", delta_tol)
    t_arr = _as_1d_finite("t", t)
    if np.any(np.diff(t_arr) < 0.0):
        raise ValueError("time array t must be non-decreasing")
    n = t_arr.size
    d_arr = _as_1d_finite("delta", delta, n)
    n_arr = _as_1d_finite("N", N, n)
    if float(np.min(d_arr)) < -d_tol:
        raise ValueError(
            f"contact {name!r}: delta has negative value {float(np.min(d_arr)):.3e}; "
            "pass nonnegative CompliantStop1D.delta (never raw gap)"
        )
    if float(np.min(n_arr)) < -n_tol:
        raise ValueError(f"contact {name!r}: normal force N has negative value {float(np.min(n_arr)):.3e}")

    gr_arr = _as_1d_finite("gap_rate", gap_rate, n) if gap_rate is not None else None
    avail_arr = _as_1d_finite("available", available, n) if available is not None else None
    act_arr = _as_1d_finite("active", active, n) if active is not None else None

    if act_arr is not None:
        inactive_mask = act_arr < 0.5
        if np.any(inactive_mask):
            if float(np.max(d_arr[inactive_mask])) > d_tol:
                raise ValueError(
                    f"contact {name!r}: delta={float(np.max(d_arr[inactive_mask])):.3e} > delta_tol while active==False; "
                    "reconstruct delta = max(0, -h) only while active"
                )
            if float(np.max(n_arr[inactive_mask])) > n_tol:
                raise ValueError(
                    f"contact {name!r}: N={float(np.max(n_arr[inactive_mask])):.3e} > N_tol while active==False"
                )

    sched_arr: np.ndarray | None = None
    if scheduled_times is not None:
        s_raw = np.asarray(scheduled_times, dtype=float)
        if s_raw.ndim != 1 or not np.all(np.isfinite(s_raw)):
            raise ValueError("scheduled_times must be a 1-D finite sequence")
        sched_arr = np.unique(s_raw)

    avail_intervals: list[dict[str, float]] = []
    if avail_arr is not None:
        for i0, i1 in _contiguous_runs(avail_arr >= 0.5):
            avail_intervals.append({"t_start": float(t_arr[i0]), "t_end": float(t_arr[i1])})

    compression_episodes: list[dict[str, Any]] = []
    for i0, i1 in _contiguous_runs(d_arr > d_tol):
        lo = max(0, i0 - 1) if (i0 > 0 and t_arr[i0 - 1] == t_arr[i0]) else i0
        hi = min(n - 1, i1 + 1) if (i1 + 1 < n and d_arr[i1 + 1] <= d_tol) else i1
        compression_episodes.append(
            {
                "contact": name,
                "t_on": float(t_arr[lo]),
                "t_off": float(t_arr[hi]),
                "duration": float(t_arr[hi] - t_arr[lo]),
                "delta_max": float(np.max(d_arr[lo : hi + 1])),
                "started_active": bool(i0 == 0),
                "truncated_at_end": bool(i1 == n - 1),
            }
        )

    force_episodes: list[dict[str, Any]] = []
    for i0, i1 in _contiguous_runs(n_arr > n_tol):
        lo = i0 - 1 if i0 > 0 else i0
        hi = i1 + 1 if i1 + 1 < n else i1
        has_onset_bracket = bool(i0 > 0 and t_arr[lo] < t_arr[i0])
        quad_lo = lo if has_onset_bracket else i0
        t_on = float(t_arr[i0])
        t_bracket_start = float(t_arr[quad_lo])
        t_off = float(t_arr[hi]) if (hi > i1 and n_arr[hi] <= n_tol) else float(t_arr[i1])
        support_duration = float(max(0.0, t_off - t_bracket_start))
        onset_bracket_dt = float(t_on - t_bracket_start)
        onset_impulse_uncertainty = 0.5 * float(n_arr[i0]) * onset_bracket_dt

        imp_inner = _trapz_slice(t_arr, n_arr, i0, hi)
        impulse = _trapz_slice(t_arr, n_arr, quad_lo, hi)

        # Coverage over the exact support [quad_lo, hi] integrated by ``impulse``
        t_slice = t_arr[quad_lo : hi + 1]
        uniq_t, n_interior, max_dt = _unique_times_in_range(t_slice, t_bracket_start, t_off)
        if sched_arr is not None:
            n_sched_int = _count_present_scheduled_interior(uniq_t, sched_arr, t_bracket_start, t_off)
        else:
            n_sched_int = n_interior
        max_dt_frac = max_dt / support_duration if support_duration > 0.0 else 1.0

        started_active = bool(i0 == 0)
        truncated_at_end = bool(i1 == n - 1)
        v_in: float | None = None
        v_out: float | None = None
        if gr_arr is not None:
            if not started_active:
                v_in = float(gr_arr[i0 - 1])
            if not truncated_at_end:
                v_out = float(gr_arr[hi])

        force_episodes.append(
            {
                "contact": name,
                "index_start": int(i0),
                "index_end": int(i1),
                "t_on": t_on,
                "t_bracket_start": t_bracket_start,
                "t_off": t_off,
                "duration": support_duration,
                "onset_bracket_dt": onset_bracket_dt,
                "onset_impulse_uncertainty": onset_impulse_uncertainty,
                "n_unique_interior": n_interior,
                "n_scheduled_interior": n_sched_int,
                "max_dt": max_dt,
                "max_dt_fraction": max_dt_frac,
                "delta_max": float(np.max(d_arr[quad_lo : hi + 1])),
                "N_max": float(np.max(n_arr[quad_lo : hi + 1])),
                "impulse": float(impulse),
                "impulse_inner": float(imp_inner),
                "v_in": v_in,
                "v_out": v_out,
                "started_active": started_active,
                "truncated_at_end": truncated_at_end,
            }
        )

    return {
        "contact": name,
        "t_start": float(t_arr[0]),
        "t_end": float(t_arr[-1]),
        "max_delta": float(np.max(d_arr)),
        "max_N": float(np.max(n_arr)),
        "total_impulse": _trapz_slice(t_arr, n_arr, 0, n - 1),
        "available_intervals": avail_intervals,
        "compression_episodes": compression_episodes,
        "force_episodes": force_episodes,
    }


def _interp_at(t: np.ndarray, y: np.ndarray, tq: float, side: str) -> float:
    """Linearly interpolate y(tq) on a non-decreasing (possibly duplicate-time) array.

    For duplicate timestamps at ``tq``, ``side='left'`` returns the right-hand limit
    (post-event row) for a left integration endpoint, and ``side='right'`` returns the
    left-hand limit (pre-event row) for a right integration endpoint.
    """
    if tq < t[0]:
        return float(y[0])
    if tq > t[-1]:
        return float(y[-1])
    if side == "left":
        pos = int(np.searchsorted(t, tq, side="right"))  # first index strictly > tq
        i_l = pos - 1
        if t[i_l] == tq:
            return float(y[i_l])  # rightmost duplicate at tq (post-event limit)
        i_r = pos
    else:
        pos = int(np.searchsorted(t, tq, side="left"))  # first index >= tq
        if t[pos] == tq:
            return float(y[pos])  # leftmost duplicate at tq (pre-event limit)
        i_l = pos - 1
        i_r = pos
    denom = float(t[i_r] - t[i_l])
    if denom <= 0.0:
        return float(y[i_l])
    return float(y[i_l] + (y[i_r] - y[i_l]) * (tq - t[i_l]) / denom)


def _window_impulse(t: np.ndarray, N: np.ndarray, t0: float, t1: float) -> float:
    """Integrate N(t) over [t0, t1] preserving duplicate-time rows and sub-grid intervals."""
    if t1 <= t0 or t.size < 2:
        return 0.0
    a = max(float(t0), float(t[0]))
    b = min(float(t1), float(t[-1]))
    if b <= a:
        return 0.0

    # Indices strictly inside (a, b)
    i_first = int(np.searchsorted(t, a, side="right"))
    i_last = int(np.searchsorted(t, b, side="left"))  # first index >= b
    n_a = _interp_at(t, N, a, side="left")
    n_b = _interp_at(t, N, b, side="right")

    if i_first >= i_last:
        # Entire window [a, b] lies inside a single grid interval (no strictly interior samples)
        return 0.5 * (n_a + n_b) * (b - a)

    tt = np.concatenate([np.array([a]), t[i_first:i_last], np.array([b])])
    nn = np.concatenate([np.array([n_a]), N[i_first:i_last], np.array([n_b])])
    return _trapz_slice(tt, nn, 0, tt.size - 1)


def extract_event_sequence(
    episodes_by_contact: Mapping[str, Mapping[str, Any]],
    *,
    signals_by_contact: Mapping[str, tuple[Sequence[float], Sequence[float]]] | None = None,
    time_tol: float = 1.0e-4,
    min_impulse: float = 0.0,
    max_omitted_impulse_total: float = 0.0,
    min_overlap_impulse: float = 0.0,
) -> dict[str, Any]:
    """Build raw and canonicalized multi-contact event sequence and overlap report.

    Grazing micro-episodes with ``impulse < min_impulse`` are suppressed from the
    comparison signature ONLY if the cumulative omitted impulse does not exceed
    ``max_omitted_impulse_total``; otherwise they are retained and
    ``omitted_impulse_budget_exceeded`` is set True.

    When ``min_overlap_impulse > 0``, ``signals_by_contact`` is required (refusing
    to substitute full-episode impulse for overlap impulse) and must cover every
    contact present in ``episodes_by_contact``.
    """
    t_tol = _validate_nonneg("time_tol", time_tol)
    m_imp = _validate_nonneg("min_impulse", min_impulse)
    max_omit = _validate_nonneg("max_omitted_impulse_total", max_omitted_impulse_total)
    min_ov = _validate_nonneg("min_overlap_impulse", min_overlap_impulse)

    if min_ov > 0.0 and signals_by_contact is None:
        raise ValueError(
            "signals_by_contact is required when min_overlap_impulse > 0 "
            "(will not substitute full-episode impulse for overlap impulse)"
        )

    sig_arrays: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    if signals_by_contact is not None:
        missing = sorted(set(episodes_by_contact.keys()) - set(signals_by_contact.keys()))
        if missing:
            raise ValueError(f"signals_by_contact is missing contacts present in episodes_by_contact: {missing}")
        for cname, (tt, nn) in signals_by_contact.items():
            t_a = _as_1d_finite(f"{cname}.t", tt)
            if np.any(np.diff(t_a) < 0.0):
                raise ValueError(f"signals_by_contact[{cname!r}].t must be non-decreasing")
            n_a = _as_1d_finite(f"{cname}.N", nn, t_a.size)
            if float(np.min(n_a)) < -1.0e-9:
                raise ValueError(f"signals_by_contact[{cname!r}].N contains negative values")
            sig_arrays[cname] = (t_a, n_a)

    raw_episodes: list[dict[str, Any]] = []
    for cname in sorted(episodes_by_contact.keys()):
        for ep in episodes_by_contact[cname].get("force_episodes", []):
            raw_episodes.append(dict(ep))
    raw_episodes.sort(key=lambda e: (e["t_on"], e["contact"], e["t_off"]))

    candidates_omit = [e for e in raw_episodes if e["impulse"] < m_imp]
    omitted_total = float(sum(e["impulse"] for e in candidates_omit))
    budget_exceeded = bool(m_imp > 0.0 and omitted_total > max_omit)

    if budget_exceeded:
        retained = list(raw_episodes)
        omitted: list[dict[str, Any]] = []
    else:
        retained = [e for e in raw_episodes if e["impulse"] >= m_imp]
        omitted = candidates_omit

    clusters: list[list[dict[str, Any]]] = []
    for ep in retained:
        if not clusters or (ep["t_on"] - clusters[-1][-1]["t_on"]) > t_tol:
            clusters.append([ep])
        else:
            clusters[-1].append(ep)

    cluster_signature = tuple(
        tuple(sorted(e["contact"] for e in cl)) for cl in clusters
    )

    overlaps: list[dict[str, Any]] = []
    sig_overlap_pairs: set[tuple[str, str]] = set()
    for i in range(len(retained)):
        e1 = retained[i]
        s1 = float(e1.get("t_bracket_start", e1["t_on"]))
        for j in range(i + 1, len(retained)):
            e2 = retained[j]
            if e1["contact"] == e2["contact"]:
                continue
            s2 = float(e2.get("t_bracket_start", e2["t_on"]))
            ov_start = max(s1, s2)
            ov_end = min(float(e1["t_off"]), float(e2["t_off"]))
            if ov_end <= ov_start:
                continue
            ov_dur = float(ov_end - ov_start)
            c1, c2 = e1["contact"], e2["contact"]
            pair = (c1, c2) if c1 <= c2 else (c2, c1)
            if sig_arrays:
                imp1 = _window_impulse(sig_arrays[c1][0], sig_arrays[c1][1], ov_start, ov_end)
                imp2 = _window_impulse(sig_arrays[c2][0], sig_arrays[c2][1], ov_start, ov_end)
                significant = bool(min(imp1, imp2) >= min_ov)
                ov_imps: dict[str, float] | None = {c1: float(imp1), c2: float(imp2)}
            else:
                # min_ov == 0.0 and no raw signals supplied: purely timing-based overlap
                significant = True
                ov_imps = None
            overlaps.append(
                {
                    "contacts": pair,
                    "t_start": float(ov_start),
                    "t_end": float(ov_end),
                    "duration": ov_dur,
                    "overlap_impulses": ov_imps,
                    "significant": significant,
                }
            )
            if significant:
                sig_overlap_pairs.add(pair)

    signature = (cluster_signature, tuple(sorted(sig_overlap_pairs)))

    return {
        "raw_episodes": raw_episodes,
        "retained_episodes": retained,
        "omitted_episodes": omitted,
        "omitted_impulse_total": omitted_total,
        "omitted_impulse_budget_exceeded": budget_exceeded,
        "clusters": [
            {
                "contacts": sorted(e["contact"] for e in cl),
                "t_on_min": float(min(e["t_on"] for e in cl)),
                "t_on_max": float(max(e["t_on"] for e in cl)),
                "unresolved_ordering": len(cl) > 1,
            }
            for cl in clusters
        ],
        "overlaps": overlaps,
        "signature": signature,
    }


# ---------------------------------------------------------------------------
# 3. Three-gate rigid-limit qualification auditor
# ---------------------------------------------------------------------------

def _compare_matched_pulses(
    ref_eps: Mapping[str, Mapping[str, Any]],
    cmp_eps: Mapping[str, Mapping[str, Any]],
    *,
    rel_tol: float,
    min_impulse: float,
    label: str,
) -> tuple[list[str], dict[str, Any]]:
    failures: list[str] = []
    details: dict[str, Any] = {}
    for cname in sorted(set(ref_eps.keys()) | set(cmp_eps.keys())):
        if cname not in ref_eps or cname not in cmp_eps:
            failures.append(f"{label}: contact {cname!r} missing in refined run")
            continue
        r_list = [e for e in ref_eps[cname].get("force_episodes", []) if e["impulse"] >= min_impulse]
        c_list = [e for e in cmp_eps[cname].get("force_episodes", []) if e["impulse"] >= min_impulse]
        if len(r_list) != len(c_list):
            failures.append(
                f"{label}: contact {cname!r} pulse count changed ({len(r_list)} vs {len(c_list)})"
            )
            continue
        c_det = []
        for idx, (re, ce) in enumerate(zip(r_list, c_list)):
            pulse_rec: dict[str, float] = {}
            for key in ("delta_max", "N_max", "impulse"):
                rv = _validate_finite(f"{cname}[{idx}].{key}", re[key])
                cv = _validate_finite(f"{cname}[{idx}].{key}", ce[key])
                scale = max(abs(cv), abs(rv), 1.0e-15)
                rel = abs(cv - rv) / scale
                pulse_rec[f"{key}_rel_diff"] = rel
                if rel > rel_tol:
                    failures.append(
                        f"{label}: {cname}[{idx}].{key} shifted by {rel:.3e} > {rel_tol:.3e} "
                        f"({rv:.6g} -> {cv:.6g})"
                    )
            c_det.append(pulse_rec)
        details[cname] = c_det
    return failures, details


def audit_numerical_refinement(
    baseline: Mapping[str, Any],
    tol_refined: Mapping[str, Any],
    grid_refined: Mapping[str, Any],
    observable_tols: Mapping[str, float],
    *,
    combined_refined: Mapping[str, Any] | None = None,
    pulse_rel_tol: float = 0.02,
    min_pulse_impulse: float = 0.0,
    min_scheduled_interior: int = 3,
    max_dt_fraction: float = 0.5,
    check_pulse_coverage_on: str = "grid_refined",
) -> dict[str, Any]:
    """Gate 1: independent solver-tolerance and output-grid refinement audit.

    Enforces independent-axis refinement (``tol_refined`` must keep ``step_size``
    fixed to ``baseline`` while strictly tightening ``tolerance``; ``grid_refined``
    must keep ``tolerance`` fixed to ``baseline`` while strictly shrinking
    ``step_size``). When a fourth ``combined_refined`` run at ``(step_fine, tol_fine)``
    supplies downstream Gate 2/3 observables, pass it here so Gate 1 verifies it
    against both ``tol_refined`` (pure grid refinement at fine tol) and
    ``grid_refined`` (pure tolerance refinement at fine grid) and folds its
    differences into ``u_num``. Also compares retained ``event_sequence`` signatures
    across all provided runs when present.
    """
    if not observable_tols:
        raise ValueError("observable_tols must declare at least one target observable")
    p_rel = _validate_nonneg("pulse_rel_tol", pulse_rel_tol)
    m_imp = _validate_nonneg("min_pulse_impulse", min_pulse_impulse)
    max_dtf = _validate_pos("max_dt_fraction", max_dt_fraction)
    if isinstance(min_scheduled_interior, bool) or not isinstance(min_scheduled_interior, int) or min_scheduled_interior < 0:
        raise ValueError(f"min_scheduled_interior must be an integer >= 0; got {min_scheduled_interior!r}")

    tol_b = _validate_pos("baseline.tolerance", baseline["tolerance"])
    tol_t = _validate_pos("tol_refined.tolerance", tol_refined["tolerance"])
    tol_g = _validate_pos("grid_refined.tolerance", grid_refined["tolerance"])
    step_b = _validate_pos("baseline.step_size", baseline["step_size"])
    step_t = _validate_pos("tol_refined.step_size", tol_refined["step_size"])
    step_g = _validate_pos("grid_refined.step_size", grid_refined["step_size"])

    if not (tol_t < tol_b):
        raise ValueError(f"tol_refined.tolerance ({tol_t}) must be strictly tighter than baseline.tolerance ({tol_b})")
    if abs(step_t - step_b) > 1.0e-12 * max(step_b, step_t):
        raise ValueError(
            f"confounded tolerance refinement: tol_refined.step_size ({step_t}) must match baseline.step_size ({step_b})"
        )
    if not (step_g < step_b):
        raise ValueError(f"grid_refined.step_size ({step_g}) must be strictly smaller than baseline.step_size ({step_b})")
    if abs(tol_g - tol_b) > 1.0e-12 * max(tol_b, tol_g):
        raise ValueError(
            f"confounded grid refinement: grid_refined.tolerance ({tol_g}) must match baseline.tolerance ({tol_b})"
        )

    if combined_refined is not None:
        tol_c = _validate_pos("combined_refined.tolerance", combined_refined["tolerance"])
        step_c = _validate_pos("combined_refined.step_size", combined_refined["step_size"])
        if abs(tol_c - tol_t) > 1.0e-12 * max(tol_c, tol_t):
            raise ValueError(
                f"combined_refined.tolerance ({tol_c}) must match tol_refined.tolerance ({tol_t})"
            )
        if abs(step_c - step_g) > 1.0e-12 * max(step_c, step_g):
            raise ValueError(
                f"combined_refined.step_size ({step_c}) must match grid_refined.step_size ({step_g})"
            )

    failures: list[str] = []
    u_num: dict[str, float] = {}
    obs_details: dict[str, dict[str, float]] = {}
    checked_tols: dict[str, float] = {}
    for obs, tol in observable_tols.items():
        t_val = _validate_pos(f"observable_tols[{obs!r}]", tol)
        checked_tols[obs] = t_val
        vb = _validate_finite(f"baseline[{obs}]", baseline["observables"][obs])
        vt = _validate_finite(f"tol_refined[{obs}]", tol_refined["observables"][obs])
        vg = _validate_finite(f"grid_refined[{obs}]", grid_refined["observables"][obs])
        dtol = abs(vt - vb)
        dgrid = abs(vg - vb)
        u_obs = max(dtol, dgrid)
        det: dict[str, float] = {
            "baseline": vb,
            "tol_refined": vt,
            "grid_refined": vg,
            "tol_diff": dtol,
            "grid_diff": dgrid,
            "u_num": u_obs,
            "tol": t_val,
        }
        if dtol > t_val:
            failures.append(f"tolerance refinement: {obs} shifted {dtol:.3e} > {t_val:.3e}")
        if dgrid > t_val:
            failures.append(f"grid refinement: {obs} shifted {dgrid:.3e} > {t_val:.3e}")
        if combined_refined is not None:
            vc = _validate_finite(f"combined_refined[{obs}]", combined_refined["observables"][obs])
            dc_grid = abs(vc - vt)
            dc_tol = abs(vc - vg)
            u_obs = max(u_obs, dc_grid, dc_tol)
            det["combined_refined"] = vc
            det["combined_grid_diff"] = dc_grid
            det["combined_tol_diff"] = dc_tol
            det["u_num"] = u_obs
            if dc_grid > t_val:
                failures.append(f"combined vs tol_refined grid shift: {obs} shifted {dc_grid:.3e} > {t_val:.3e}")
            if dc_tol > t_val:
                failures.append(f"combined vs grid_refined tol shift: {obs} shifted {dc_tol:.3e} > {t_val:.3e}")
        u_num[obs] = u_obs
        obs_details[obs] = det

    # Compare retained event signatures across all provided Gate 1 runs
    all_runs = [baseline, tol_refined, grid_refined] + ([combined_refined] if combined_refined is not None else [])
    has_sig = [r.get("event_sequence") is not None for r in all_runs]
    if any(has_sig):
        if not all(has_sig):
            raise ValueError("if event_sequence is provided on one Gate 1 run, it must be provided on all runs")
        sig_b = baseline["event_sequence"]["signature"]
        sig_t = tol_refined["event_sequence"]["signature"]
        sig_g = grid_refined["event_sequence"]["signature"]
        if sig_t != sig_b:
            failures.append(f"tolerance refinement changed event signature: {sig_b!r} -> {sig_t!r}")
        if sig_g != sig_b:
            failures.append(f"grid refinement changed event signature: {sig_b!r} -> {sig_g!r}")
        if combined_refined is not None:
            sig_c = combined_refined["event_sequence"]["signature"]
            if sig_c != sig_b:
                failures.append(f"combined refinement changed event signature: {sig_b!r} -> {sig_c!r}")

    tol_p_fail, tol_p_det = _compare_matched_pulses(
        baseline["episodes"],
        tol_refined["episodes"],
        rel_tol=p_rel,
        min_impulse=m_imp,
        label="tolerance refinement",
    )
    grid_p_fail, grid_p_det = _compare_matched_pulses(
        baseline["episodes"],
        grid_refined["episodes"],
        rel_tol=p_rel,
        min_impulse=m_imp,
        label="grid refinement",
    )
    failures.extend(tol_p_fail)
    failures.extend(grid_p_fail)
    if combined_refined is not None:
        cg_fail, _ = _compare_matched_pulses(
            tol_refined["episodes"],
            combined_refined["episodes"],
            rel_tol=p_rel,
            min_impulse=m_imp,
            label="combined vs tol_refined",
        )
        ct_fail, _ = _compare_matched_pulses(
            grid_refined["episodes"],
            combined_refined["episodes"],
            rel_tol=p_rel,
            min_impulse=m_imp,
            label="combined vs grid_refined",
        )
        failures.extend(cg_fail)
        failures.extend(ct_fail)

    cov_map: dict[str, Mapping[str, Any]] = {
        "baseline": baseline,
        "tol_refined": tol_refined,
        "grid_refined": grid_refined,
    }
    if combined_refined is not None:
        cov_map["combined_refined"] = combined_refined
    cov_target = cov_map.get(check_pulse_coverage_on)
    if cov_target is None:
        raise ValueError(f"invalid check_pulse_coverage_on={check_pulse_coverage_on!r}")

    coverage_details: dict[str, list[dict[str, Any]]] = {}
    for cname, rec in sorted(cov_target["episodes"].items()):
        c_cov = []
        for idx, ep in enumerate(rec.get("force_episodes", [])):
            if ep["impulse"] < m_imp:
                continue
            ok_int = ep["n_scheduled_interior"] >= min_scheduled_interior
            ok_dt = ep["max_dt_fraction"] <= max_dtf
            c_cov.append(
                {
                    "pulse": idx,
                    "duration": ep["duration"],
                    "n_scheduled_interior": ep["n_scheduled_interior"],
                    "max_dt_fraction": ep["max_dt_fraction"],
                    "onset_bracket_dt": ep.get("onset_bracket_dt", 0.0),
                    "truncated_at_end": ep["truncated_at_end"],
                    "passed": bool(ok_int and ok_dt),
                }
            )
            if not ok_int:
                failures.append(
                    f"pulse coverage ({check_pulse_coverage_on}): {cname}[{idx}] has "
                    f"{ep['n_scheduled_interior']} scheduled interior samples < {min_scheduled_interior}"
                )
            if not ok_dt:
                failures.append(
                    f"pulse coverage ({check_pulse_coverage_on}): {cname}[{idx}] max_dt_fraction "
                    f"{ep['max_dt_fraction']:.3f} > {max_dtf:.3f}"
                )
        coverage_details[cname] = c_cov

    passed = len(failures) == 0
    return {
        "passed": passed,
        "status": "PASS" if passed else "NUMERICAL_UNRESOLVED",
        "observable_tols": checked_tols,
        "u_num": u_num,
        "observable_details": obs_details,
        "pulse_tol_details": tol_p_det,
        "pulse_grid_details": grid_p_det,
        "pulse_coverage": coverage_details,
        "failures": failures,
    }


def _solve_empirical_order(abs_d_prev: float, abs_d_last: float, r_p: float, r_f: float) -> float:
    """Solve |d_prev|/|d_last| = (r_p^p - 1) / (1 - r_f^(-p)) for p in Q(c) = Q_inf + A*c^(-p).

    Assumes abs_d_prev > 0, abs_d_last > 0, r_p > 1, r_f > 1.
    Returns p > 0 when log-normalized rate shrinks (|d_prev|/ln(r_p) > |d_last|/ln(r_f)),
    0.0 at equality, and a negative value when the rate grows.
    """
    ratio_d = abs_d_prev / abs_d_last
    a = math.log(r_p)
    b = math.log(r_f)
    if abs(r_f - r_p) / max(r_f, r_p) < 1.0e-6:
        return math.log(ratio_d) / b

    # As p -> 0, g(p) = (e^(a*p) - 1) / (1 - e^(-b*p))
    #   = (a/b) * (1 + (a + b)*p/2 + (a^2 + 3*a*b + b^2)*p^2/12 + O(p^3)),
    # strictly increasing for all real p.
    lim0 = a / b
    if ratio_d == lim0 or abs(ratio_d - lim0) <= 1.0e-15 * lim0:
        return 0.0

    max_ab = max(a, b)
    c1 = 0.5 * (a + b)
    c2 = (2.0 * a * a + 3.0 * a * b + b * b) / 12.0

    def f_diff(p: float) -> float:
        if abs(p) * max_ab < 1.0e-6:
            return lim0 * (1.0 + p * (c1 + p * c2)) - ratio_d
        num = math.expm1(a * p)
        den = -math.expm1(-b * p)
        return (num / den) - ratio_d

    # Overflow-safe bounds ensuring a*p <= 650 and -b*p <= 650 inside expm1
    p_max = min(100.0, 650.0 / a)
    p_min = max(-100.0, -650.0 / b)

    if ratio_d > lim0:
        hi = min(1.0, p_max)
        while f_diff(hi) < 0.0 and hi < p_max:
            hi = min(2.0 * hi, p_max)
        if f_diff(hi) < 0.0:
            return hi
        return float(brentq(f_diff, 0.0, hi, xtol=1.0e-13, rtol=1.0e-13, maxiter=200))
    else:
        lo = max(-1.0, p_min)
        while f_diff(lo) > 0.0 and lo > p_min:
            lo = max(2.0 * lo, p_min)
        if f_diff(lo) > 0.0:
            return lo
        return float(brentq(f_diff, lo, 0.0, xtol=1.0e-13, rtol=1.0e-13, maxiter=200))


def audit_stiffness_convergence(
    levels: Sequence[Mapping[str, Any]],
    observable_tols: Mapping[str, float],
    geom_scales: Mapping[str, float],
    *,
    damping_policy: str,
    max_pen_ratio: float = 0.02,
    max_curvature_pen: float = 0.02,
    noise_floor_by_obs: Mapping[str, float] | None = None,
    min_levels: int = 3,
    min_step_ratio: float = 2.0,
    min_empirical_order: float = 0.2,
) -> dict[str, Any]:
    """Gate 2: geometrically spaced absolute-stiffness convergence & penetration audit.

    Enforces:
      - ``min_levels >= 3`` and ``r >= min_step_ratio > 1.0`` across all consecutive steps.
      - Complete contact budgeting (``geom_scales`` keys match ``max_delta_by_contact``
        and cover ``max_curvature_pen_by_contact``; nonnegative penetrations).
      - Event-sequence topology stability across the finest two levels.
      - Log-normalized shrinkage (``|d_last|/ln(r_f) < |d_prev|/ln(r_p)``), no sign
        reversal above noise, and exact empirical power-law remaining bias
        ``|d_last| / (r_f^p_emp - 1)`` (without upward clamping of slow orders; refuses
        when ``p_emp < min_empirical_order`` above noise).
    """
    if not damping_policy or not damping_policy.strip():
        raise ValueError("damping_policy must be explicitly documented (non-empty string)")
    if isinstance(min_levels, bool) or not isinstance(min_levels, int) or min_levels < 3:
        raise ValueError(f"min_levels must be an integer >= 3; got {min_levels!r}")
    if len(levels) < min_levels:
        raise ValueError(f"need at least {min_levels} stiffness levels; got {len(levels)}")
    if not observable_tols:
        raise ValueError("observable_tols must declare at least one target observable")
    if not geom_scales:
        raise ValueError("geom_scales must declare a positive geometric length scale for every contact")
    max_pr = _validate_pos("max_pen_ratio", max_pen_ratio)
    max_cp = _validate_pos("max_curvature_pen", max_curvature_pen)
    min_sr = _validate_pos("min_step_ratio", min_step_ratio)
    if min_sr <= 1.0:
        raise ValueError(f"min_step_ratio must be > 1.0; got {min_sr}")
    min_ord = _validate_pos("min_empirical_order", min_empirical_order)

    scales = [_validate_pos(f"levels[{i}].stiffness_scale", lv["stiffness_scale"]) for i, lv in enumerate(levels)]
    for i in range(1, len(scales)):
        if scales[i] <= scales[i - 1]:
            raise ValueError(f"stiffness_scale must be strictly increasing; got {scales}")

    step_ratios = [scales[i] / scales[i - 1] for i in range(1, len(scales))]
    for i, r_val in enumerate(step_ratios):
        if r_val < min_sr:
            raise ValueError(
                f"stiffness step ratio[{i}]={r_val:.3g} < min_step_ratio {min_sr:.3g} (scales={scales})"
            )

    finest = levels[-1]
    finest_deltas = finest["max_delta_by_contact"]
    if set(geom_scales.keys()) != set(finest_deltas.keys()):
        raise ValueError(
            f"geom_scales keys {sorted(geom_scales.keys())} must match finest max_delta_by_contact keys "
            f"{sorted(finest_deltas.keys())} (no unbudgeted contacts)"
        )
    curv_map = finest.get("max_curvature_pen_by_contact")
    if curv_map is not None:
        extra_curv = sorted(set(curv_map.keys()) - set(geom_scales.keys()))
        if extra_curv:
            raise ValueError(f"max_curvature_pen_by_contact contains unknown contacts not in geom_scales: {extra_curv}")

    if noise_floor_by_obs is not None:
        for ok, nv in noise_floor_by_obs.items():
            _validate_nonneg(f"noise_floor_by_obs[{ok!r}]", nv)

    failures: list[str] = []
    status_flags: list[str] = []

    # 1. Event-sequence stability across finest two levels
    sigs = [lv["event_sequence"]["signature"] for lv in levels]
    coarse_flips = [i for i in range(len(sigs) - 2) if sigs[i] != sigs[i + 1]]
    if sigs[-1] != sigs[-2]:
        status_flags.append("EVENT_REGIME_FLIP")
        failures.append(
            f"event topology flipped between finest levels {scales[-2]:.3g} and {scales[-1]:.3g}: "
            f"{sigs[-2]!r} -> {sigs[-1]!r}"
        )

    # 2. Complete geometric penetration & curvature-penetration budgets at the finest level
    pen_details: dict[str, dict[str, float]] = {}
    for cname, l_geom in sorted(geom_scales.items()):
        lg = _validate_pos(f"geom_scales[{cname!r}]", l_geom)
        d_max = _validate_nonneg(f"max_delta[{cname!r}]", finest_deltas[cname])
        ratio = d_max / lg
        rec: dict[str, float] = {"delta_max": d_max, "geom_scale": lg, "pen_ratio": ratio, "budget": max_pr}
        if ratio > max_pr:
            status_flags.append("PENETRATION_EXCEEDED")
            failures.append(
                f"contact {cname!r} penetration ratio {ratio:.4e} (delta={d_max:.4e}, L={lg:.4e}) "
                f"> budget {max_pr:.4e}"
            )
        if curv_map is not None and cname in curv_map:
            dk = _validate_nonneg(f"max_curvature_pen[{cname!r}]", curv_map[cname])
            rec["curvature_pen"] = dk
            rec["curvature_budget"] = max_cp
            if dk > max_cp:
                status_flags.append("PENETRATION_EXCEEDED")
                failures.append(
                    f"contact {cname!r} curvature-penetration delta*|kappa|={dk:.4e} > budget {max_cp:.4e}"
                )
        pen_details[cname] = rec

    # 3. Log-normalized shrinkage, exact empirical order, and remaining-bias bound
    r_f = step_ratios[-1]
    r_p = step_ratios[-2]
    denom_half = math.sqrt(r_f) - 1.0
    checked_tols: dict[str, float] = {}
    u_stiff: dict[str, float] = {}
    obs_details: dict[str, dict[str, Any]] = {}

    for obs, tol in observable_tols.items():
        t_val = _validate_pos(f"observable_tols[{obs!r}]", tol)
        checked_tols[obs] = t_val
        vals = [_validate_finite(f"levels[{i}].observables[{obs}]", lv["observables"][obs]) for i, lv in enumerate(levels)]
        diffs = [vals[i] - vals[i - 1] for i in range(1, len(vals))]
        d_prev = diffs[-2]
        d_last = diffs[-1]
        noise = float(noise_floor_by_obs.get(obs, 0.0)) if noise_floor_by_obs is not None else 0.0
        eff_noise = max(noise, 1.0e-15 * max(1.0, max(abs(v) for v in vals)))

        bias_half = abs(d_last) / denom_half
        both_above_noise = (abs(d_prev) > eff_noise) and (abs(d_last) > eff_noise)
        any_above_noise = max(abs(d_prev), abs(d_last)) > eff_noise

        rate_prev = abs(d_prev) / math.log(r_p)
        rate_last = abs(d_last) / math.log(r_f)
        p_emp: float | None = None
        if both_above_noise:
            p_emp = _solve_empirical_order(abs(d_prev), abs(d_last), r_p, r_f)

        # Conservative remaining-bias estimate using measured order when below 0.5 (never clamp upward!)
        if p_emp is not None and p_emp > 0.0 and p_emp < 0.5:
            bias_emp = abs(d_last) / math.expm1(p_emp * math.log(r_f))
            bias_est = max(bias_half, bias_emp)
        elif p_emp is not None and p_emp <= 0.0:
            bias_est = math.inf
        else:
            bias_est = bias_half

        u_stiff[obs] = bias_est
        obs_ok = True
        obs_notes: list[str] = []

        # Sign reversal when BOTH increments are individually resolved above noise
        if d_prev * d_last < 0.0 and both_above_noise:
            obs_ok = False
            obs_notes.append("signed_difference_reversal_above_noise")
            status_flags.append("UNCONVERGED_STIFFNESS")
            failures.append(
                f"{obs}: signed differences reversed above noise ({d_prev:+.3e} -> {d_last:+.3e}); "
                "add another stiffness level"
            )

        # Non-shrinking log-normalized rate above noise (no 0.1*tol loophole)
        if any_above_noise and rate_last >= rate_prev:
            obs_ok = False
            obs_notes.append("non_shrinking_log_rate")
            status_flags.append("UNCONVERGED_STIFFNESS")
            failures.append(
                f"{obs}: log-normalized step rate did not shrink ({rate_prev:.3e} -> {rate_last:.3e})"
            )

        # Too-slow or non-positive empirical order above noise
        if both_above_noise and p_emp is not None and p_emp < min_ord:
            obs_ok = False
            obs_notes.append("empirical_order_below_minimum")
            status_flags.append("UNCONVERGED_STIFFNESS")
            failures.append(
                f"{obs}: empirical convergence order p={p_emp:.4f} < min_empirical_order {min_ord:.3f}"
            )

        if bias_est > t_val:
            obs_ok = False
            obs_notes.append("bias_exceeds_tol")
            status_flags.append("UNCONVERGED_STIFFNESS")
            failures.append(
                f"{obs}: estimated remaining bias {bias_est:.3e} > tol {t_val:.3e} "
                f"(last_step={d_last:+.3e}, r={r_f:.3g}, p_emp={p_emp})"
            )

        obs_details[obs] = {
            "values": vals,
            "signed_diffs": diffs,
            "finest_value": vals[-1],
            "last_step": d_last,
            "bias_O_c_half": bias_half,
            "bias_est": bias_est,
            "p_empirical": p_emp,
            "noise_floor": noise,
            "tol": t_val,
            "passed": obs_ok,
            "notes": obs_notes,
        }

    if not failures:
        status = "PASS"
    elif "EVENT_REGIME_FLIP" in status_flags:
        status = "EVENT_REGIME_FLIP"
    elif "PENETRATION_EXCEEDED" in status_flags:
        status = "PENETRATION_EXCEEDED"
    else:
        status = "UNCONVERGED_STIFFNESS"

    return {
        "passed": len(failures) == 0,
        "status": status,
        "damping_policy": damping_policy,
        "observable_tols": checked_tols,
        "stiffness_scales": scales,
        "step_ratios": step_ratios,
        "finest_signature": sigs[-1],
        "coarse_level_flips": coarse_flips,
        "penetration_details": pen_details,
        "u_stiff": u_stiff,
        "observable_details": obs_details,
        "failures": failures,
    }


def _single_path_is_isolated(rep: Mapping[str, Any]) -> bool:
    """Return True iff the path report proves at most one contact with zero overlaps."""
    pen = rep["stiffness"].get("penetration_details", {})
    sig = rep["signature"]
    if len(pen) > 1:
        return False
    # signature = (cluster_signature, overlap_pairs)
    if isinstance(sig, tuple) and len(sig) == 2:
        clusters, overlaps = sig
        if overlaps:
            return False
        contacts_in_sig = {c for cl in clusters for c in cl}
        if len(contacts_in_sig) > 1:
            return False
    return True


def _path_identity(rep: Mapping[str, Any]) -> tuple[Any, Any]:
    """Canonical constitutive path identity ``(ratio, damping_policy)`` for duplicate-path detection.

    Normalizes equivalent numeric/string ratios (e.g. ``1``, ``1.0``, ``"1.0"``,
    ``"1e0"`` all map to ``1.0``) and trims ``damping_policy``. Missing or blank
    fields map to ``None`` (incomplete identity).
    """
    r_raw = rep.get("ratio")
    if isinstance(r_raw, bool):
        raise ValueError(f"path ratio must not be bool; got {r_raw!r}")
    if r_raw is None:
        r_key: Any = None
    elif isinstance(r_raw, (int, float, np.floating, np.integer)):
        rf = float(r_raw)
        if math.isnan(rf):
            raise ValueError("path ratio must not be NaN")
        r_key = 0.0 if rf == 0.0 else rf
    else:
        s_raw = str(r_raw).strip()
        if not s_raw:
            r_key = None
        else:
            try:
                rf = float(s_raw)
            except ValueError:
                r_key = s_raw
            else:
                if math.isnan(rf):
                    raise ValueError(f"path ratio must not be NaN; got {r_raw!r}")
                r_key = 0.0 if rf == 0.0 else rf

    dp_raw = rep.get("damping_policy")
    if dp_raw is None:
        stf = rep.get("stiffness")
        if isinstance(stf, Mapping):
            dp_raw = stf.get("damping_policy")
    if dp_raw is None:
        dp_key: str | None = None
    else:
        dp_s = str(dp_raw).strip()
        dp_key = dp_s if dp_s else None
    return (r_key, dp_key)


def audit_ratio_sensitivity(
    path_reports: Mapping[str, Mapping[str, Any]],
    observable_tols: Mapping[str, float],
    *,
    declared_ratio_only: bool = False,
    isolated_single_contact: bool = False,
) -> dict[str, Any]:
    """Gate 3: between-path stiffness-ratio sensitivity and final verdict.

    Verifies that every path passed Gate 1 and Gate 2 with documented
    ``observable_tols <= observable_tols`` (Gate 3) for each declared observable.
    Counts distinct constitutive path identities ``(ratio, damping_policy)`` so
    submitting the same path twice under different names cannot bypass the
    single-path guard.

    For multiple distinct paths (``>= 2``), evaluates **every pair** ``(p1, p2)`` on
    each observable using separation bounds ``[max(0, diff - u_pair), diff + u_pair]``:
      - ``CONFIRMED_SHIFT``: ``diff - u_pair > tol`` (lower bound exceeds tol).
      - ``AGREED_WITHIN_TOL``: ``diff + u_pair <= tol`` (upper bound within tol).
      - ``UNRESOLVED``: otherwise (comparison cannot resolve agreement vs shift).

    Verdicts:
      - ``PATH_UNQUALIFIED``: any path failed Gate 1/2, omitted/used looser Gate 1/2
        tolerances, or carried non-finite/excessive Gate 1/2 uncertainties.
      - ``CONVERGED_DECLARED_RATIO``: single distinct qualified path with ``declared_ratio_only=True``.
      - ``RATIO_UNEXPLORED``: single distinct qualified multi-contact path without ``declared_ratio_only=True``.
      - ``CONVERGED_PATH_DEPENDENT``: all paths qualified, and either resolved topologies differ
        or at least one observable pair has ``CONFIRMED_SHIFT``.
      - ``CONVERGED_RIGID_LIKE``: all paths qualified, topologies match, and every observable
        pair has ``AGREED_WITHIN_TOL`` (or verified isolated single contact).
      - ``INCONCLUSIVE_WITHIN_PATH_UNCERTAINTY``: all paths qualified and topologies match,
        no confirmed shift, but at least one observable pair is ``UNRESOLVED``.
    """
    if not path_reports:
        raise ValueError("path_reports must contain at least one path")
    if not observable_tols:
        raise ValueError("observable_tols must declare at least one target observable")

    checked_tols = {obs: _validate_pos(f"observable_tols[{obs!r}]", tol) for obs, tol in observable_tols.items()}
    pnames = sorted(path_reports.keys())

    # Validate finite observables and Gate 1/2 pass + tolerance consistency on ALL paths first
    unqualified: dict[str, dict[str, Any]] = {}
    for pname in pnames:
        rep = path_reports[pname]
        num = rep["numerical"]
        stf = rep["stiffness"]
        reasons: list[str] = []
        if not bool(num["passed"]):
            reasons.extend(list(num["failures"]))
        if not bool(stf["passed"]):
            reasons.extend(list(stf["failures"]))
        g1_tols = num.get("observable_tols")
        g2_tols = stf.get("observable_tols")
        for obs, tol in checked_tols.items():
            _validate_finite(f"{pname}.observables[{obs}]", rep["observables"][obs])
            if obs not in num["u_num"] or obs not in stf["u_stiff"]:
                reasons.append(f"observable {obs!r} was not audited by Gate 1 and Gate 2")
                continue
            if not isinstance(g1_tols, Mapping) or obs not in g1_tols:
                reasons.append(f"Gate 1 report missing observable_tols[{obs!r}]")
            else:
                g1_tol = _validate_pos(f"{pname}.numerical.observable_tols[{obs!r}]", g1_tols[obs])
                if g1_tol > tol * (1.0 + 1.0e-12):
                    reasons.append(f"Gate 1 audited {obs!r} at looser tol {g1_tol:.3e} > Gate 3 tol {tol:.3e}")
            if not isinstance(g2_tols, Mapping) or obs not in g2_tols:
                reasons.append(f"Gate 2 report missing observable_tols[{obs!r}]")
            else:
                g2_tol = _validate_pos(f"{pname}.stiffness.observable_tols[{obs!r}]", g2_tols[obs])
                if g2_tol > tol * (1.0 + 1.0e-12):
                    reasons.append(f"Gate 2 audited {obs!r} at looser tol {g2_tol:.3e} > Gate 3 tol {tol:.3e}")
            u_n = _validate_nonneg_allow_inf(f"{pname}.u_num[{obs}]", num["u_num"][obs])
            if not math.isfinite(u_n) or u_n > tol:
                reasons.append(f"Gate 1 u_num[{obs!r}]={u_n:.3e} > tol {tol:.3e}")
            u_s = _validate_nonneg_allow_inf(f"{pname}.u_stiff[{obs}]", stf["u_stiff"][obs])
            if not math.isfinite(u_s) or u_s > tol:
                reasons.append(f"Gate 2 u_stiff[{obs!r}]={u_s:.3e} > tol {tol:.3e}")
        if reasons:
            unqualified[pname] = {
                "numerical_status": num["status"],
                "stiffness_status": stf["status"],
                "failures": reasons,
            }

    if unqualified:
        return {
            "verdict": "PATH_UNQUALIFIED",
            "rigid_like": False,
            "path_dependent": False,
            "unqualified_paths": unqualified,
            "topology_differs": False,
            "observable_spreads": {},
            "shifted_observables": [],
            "unresolved_observables": [],
        }

    identities = {p: _path_identity(path_reports[p]) for p in pnames}
    complete_identities = {p: ident for p, ident in identities.items() if ident[0] is not None and ident[1] is not None}
    incomplete_paths = [p for p in pnames if p not in complete_identities]
    distinct_identities = set(complete_identities.values())

    if len(distinct_identities) < 2:
        if declared_ratio_only and not incomplete_paths:
            verdict = "CONVERGED_DECLARED_RATIO"
        elif isolated_single_contact and len(pnames) == 1 and _single_path_is_isolated(path_reports[pnames[0]]):
            verdict = "CONVERGED_RIGID_LIKE"
        else:
            verdict = "RATIO_UNEXPLORED"
        return {
            "verdict": verdict,
            "rigid_like": verdict == "CONVERGED_RIGID_LIKE",
            "path_dependent": False,
            "unqualified_paths": {},
            "topology_differs": False,
            "distinct_path_count": len(distinct_identities),
            "observable_spreads": {
                obs: {
                    "values": {p: float(path_reports[p]["observables"][obs]) for p in pnames},
                    "spread": max(float(path_reports[p]["observables"][obs]) for p in pnames)
                    - min(float(path_reports[p]["observables"][obs]) for p in pnames),
                    "tol": tol,
                    "within_path_uncertainty": max(
                        float(path_reports[p]["numerical"]["u_num"][obs] + path_reports[p]["stiffness"]["u_stiff"][obs])
                        for p in pnames
                    ),
                    "status": "SINGLE_PATH",
                    "significant_shift": False,
                }
                for obs, tol in checked_tols.items()
            },
            "shifted_observables": [],
            "unresolved_observables": [],
        }

    if incomplete_paths:
        return {
            "verdict": "PATH_UNQUALIFIED",
            "rigid_like": False,
            "path_dependent": False,
            "unqualified_paths": {
                p: {
                    "numerical_status": path_reports[p]["numerical"]["status"],
                    "stiffness_status": path_reports[p]["stiffness"]["status"],
                    "failures": ["incomplete path identity (missing ratio or damping_policy)"],
                }
                for p in incomplete_paths
            },
            "topology_differs": False,
            "observable_spreads": {},
            "shifted_observables": [],
            "unresolved_observables": [],
        }

    sigs = {p: path_reports[p]["signature"] for p in pnames}
    topology_differs = len(set(sigs.values())) > 1

    obs_spreads: dict[str, dict[str, Any]] = {}
    shifted_obs: list[str] = []
    unresolved_obs: list[str] = []

    for obs, tol in checked_tols.items():
        vals = {p: float(path_reports[p]["observables"][obs]) for p in pnames}
        u_each = {
            p: float(path_reports[p]["numerical"]["u_num"][obs] + path_reports[p]["stiffness"]["u_stiff"][obs])
            for p in pnames
        }
        pair_results: list[dict[str, Any]] = []
        any_shift = False
        any_unresolved = False
        for i in range(len(pnames)):
            for j in range(i + 1, len(pnames)):
                p1, p2 = pnames[i], pnames[j]
                diff = abs(vals[p2] - vals[p1])
                u_pair = u_each[p1] + u_each[p2]
                lower = max(0.0, diff - u_pair)
                upper = diff + u_pair
                if lower > tol:
                    p_status = "CONFIRMED_SHIFT"
                    any_shift = True
                elif upper <= tol:
                    p_status = "AGREED_WITHIN_TOL"
                else:
                    p_status = "UNRESOLVED"
                    any_unresolved = True
                pair_results.append(
                    {
                        "pair": (p1, p2),
                        "diff": diff,
                        "u_pair": u_pair,
                        "lower_bound": lower,
                        "upper_bound": upper,
                        "status": p_status,
                    }
                )

        p_min = min(pnames, key=lambda p: vals[p])
        p_max = max(pnames, key=lambda p: vals[p])
        spread = vals[p_max] - vals[p_min]
        u_minmax = u_each[p_min] + u_each[p_max]
        if any_shift:
            obs_status = "CONFIRMED_SHIFT"
            shifted_obs.append(obs)
        elif any_unresolved:
            obs_status = "UNRESOLVED"
            unresolved_obs.append(obs)
        else:
            obs_status = "AGREED_WITHIN_TOL"

        obs_spreads[obs] = {
            "values": vals,
            "min_path": p_min,
            "max_path": p_max,
            "spread": spread,
            "tol": tol,
            "within_path_uncertainty_pair": u_minmax,
            "status": obs_status,
            "significant_shift": any_shift,
            "pair_results": pair_results,
        }

    if topology_differs or shifted_obs:
        verdict = "CONVERGED_PATH_DEPENDENT"
    elif unresolved_obs:
        verdict = "INCONCLUSIVE_WITHIN_PATH_UNCERTAINTY"
    else:
        verdict = "CONVERGED_RIGID_LIKE"

    return {
        "verdict": verdict,
        "rigid_like": verdict == "CONVERGED_RIGID_LIKE",
        "path_dependent": verdict == "CONVERGED_PATH_DEPENDENT",
        "unqualified_paths": {},
        "topology_differs": topology_differs,
        "signatures_by_path": sigs,
        "observable_spreads": obs_spreads,
        "shifted_observables": shifted_obs,
        "unresolved_observables": unresolved_obs,
    }
