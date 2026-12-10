"""Compliant-contact calibration and rigid-limit qualification utilities.

Pure-Python, engine-agnostic mathematical calibration for Sollab's non-adhesive
Kelvin-Voigt contact law (``Sollab.Mechanics.CompliantStop1D``), an explicit
contrast helper for MSL ``ElastoGap`` (symmetric damping clamp), and a 3-gate
observable-based rigid-limit qualification auditor:

  1. Calibration:
     - ``half_release_phase(zeta)``: unified smooth kernel phi(zeta) = w0*t_{N=0}/2
       with a 5th-order Taylor expansion around critical damping (|zeta - 1| <= 1e-3)
       and overflow-safe large-zeta asymptotics.
     - ``restitution_clipped_kv(zeta)`` / ``log_restitution_clipped_kv(zeta)``:
       exact closed-form restitution e(zeta) in (0, 1] for ``CompliantStop1D``.
     - ``damping_for_restitution(e, c, m_eff)``: scalar inverse calibration solving
       ln e(zeta) = ln e (fail-closed on e <= 0, e > 1, non-positive c/m_eff).
     - ``predict_clipped_kv_impact(c, d, m_eff, v0, external_normal_force=0.0)``:
       companion zero-load impact predictor distinguishing force release t_{N=0}
       from geometric clearance t_clear = t_{N=0} + 2*zeta/w0, peak penetration,
       peak normal load (with the zeta = 1/2 interior vs onset transition),
       residual compression delta_sep, clipped-unloading heat 0.5*c*delta_sep^2,
       and external-load impulse validity ratios.
     - ``restitution_elastogap(zeta)``: separate contrast helper for MSL 4.1.0
       ``ElastoGap`` (n=1, symmetric clamp |f_d| <= |f_c|, large-beta asymptote
       1/(sqrt(2)*beta) vs CompliantStop1D's 1/beta^2).

  2. Rigid-limit qualification protocol (observable-based, fail-closed):
     - ``extract_contact_episodes(...)`` and ``extract_event_sequence(...)``:
       preserve duplicate-time event rows in file order, separate availability,
       geometric compression (delta), and force-bearing (N) intervals, count
       distinct strictly-interior output times and largest unsampled interval,
       flag window-truncated episodes, and enforce per-episode and cumulative
       omitted-impulse budgets plus overlap-impulse significance.
     - ``audit_numerical_refinement(...)`` (Gate 1): separate solver-tolerance
       and output-grid refinement on declared observables and matched pulses.
     - ``audit_stiffness_convergence(...)`` (Gate 2): geometrically spaced
       stiffness refinement at a documented damping policy, Richardson O(c^-1/2)
       remaining-bias test, signed-difference / rate consistency, event-sequence
       stability, and geometric penetration / curvature-penetration budgets.
     - ``audit_ratio_sensitivity(...)`` (Gate 3): independent per-path
       qualification followed by between-path comparison, distinguishing
       ``CONVERGED_RIGID_LIKE``, ``CONVERGED_DECLARED_RATIO``, and
       ``CONVERGED_PATH_DEPENDENT`` from fail-closed unconverged verdicts.
"""

from __future__ import annotations

import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.integrate import solve_ivp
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
    z = _validate_finite("zeta", zeta)
    if z < 0.0:
        raise ValueError(f"zeta must be >= 0; got {z}")
    if z == 0.0:
        return 0.5 * math.pi
    u = z - 1.0
    if abs(u) <= _CRITICAL_SERIES_HALF_WIDTH:
        # phi(1 + u) = 1 - u/3 + 2u^2/15 - 2u^3/35 + 8u^4/315 - 8u^5/693 + O(u^6)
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
    """Return ln(e_clipped(zeta)) = -2 * zeta * half_release_phase(zeta)."""
    z = _validate_finite("zeta", zeta)
    if z < 0.0:
        raise ValueError(f"zeta must be >= 0; got {z}")
    if z == 0.0:
        return 0.0
    return -2.0 * z * half_release_phase(z)


def restitution_clipped_kv(zeta: float) -> float:
    """Exact isolated zero-load restitution e(zeta) in (0, 1] for CompliantStop1D."""
    log_e = log_restitution_clipped_kv(zeta)
    if log_e == 0.0:
        return 1.0
    return math.exp(log_e)


def damping_for_restitution(e: float, c: float, m_eff: float) -> dict[str, float]:
    """Invert e_clipped(zeta) for CompliantStop1D damping d at given (c, m_eff).

    Parameters
    ----------
    e : float
        Target isolated coefficient of restitution, strictly in (0, 1].
        Clamped Kelvin-Voigt has e(zeta) > 0 for all finite damping, so e <= 0
        is refused fail-closed.
    c : float
        Normal contact stiffness [N/m], strictly positive.
    m_eff : float
        Effective normal mass 1 / W_nn [kg] with active bilateral constraints
        applied, strictly positive.

    Returns
    -------
    dict
        Scalar calibration parameters: ``e_target``, ``e_achieved``, ``zeta``,
        ``beta`` (= 2*zeta = d/sqrt(c*m_eff)), ``c``, ``m_eff``, ``d``, ``omega0``.
    """
    e_val = _validate_finite("e", e)
    c_val = _validate_finite("c", c)
    m_val = _validate_finite("m_eff", m_eff)
    if c_val <= 0.0:
        raise ValueError(f"stiffness c must be > 0; got {c_val}")
    if m_val <= 0.0:
        raise ValueError(f"effective mass m_eff must be > 0; got {m_val}")
    if e_val <= 0.0:
        raise ValueError(
            f"target restitution e must be > 0 for clipped Kelvin-Voigt (got {e_val}); "
            "CompliantStop1D has strictly positive restitution for all finite damping "
            "(use UnilateralStop1D(e=0) or an exact plastic impulse solve for e = 0)"
        )
    if e_val > 1.0:
        raise ValueError(f"target restitution e must be <= 1; got {e_val}")

    omega0 = math.sqrt(c_val / m_val)
    sqrt_cm = math.sqrt(c_val * m_val)
    if not (math.isfinite(omega0) and math.isfinite(sqrt_cm)):
        raise ValueError(f"overflow computing omega0/sqrt(c*m_eff) for c={c_val}, m_eff={m_val}")

    if e_val == 1.0:
        zeta = 0.0
        e_achieved = 1.0
    else:
        target_log_e = math.log(e_val)
        # Asymptote for large zeta: e ~ 1/(4*zeta^2) -> zeta ~ 1/(2*sqrt(e))
        zeta_hi = max(1.0, 1.0 / math.sqrt(e_val))
        while log_restitution_clipped_kv(zeta_hi) > target_log_e:
            zeta_hi *= 2.0
            if not math.isfinite(zeta_hi):
                raise ValueError(f"failed to bracket zeta for target restitution e={e_val}")
        zeta = float(
            brentq(
                lambda z: log_restitution_clipped_kv(z) - target_log_e,
                0.0,
                zeta_hi,
                xtol=1.0e-14,
                rtol=1.0e-14,
                maxiter=200,
            )
        )
        e_achieved = restitution_clipped_kv(zeta)

    d_val = 2.0 * zeta * sqrt_cm
    if not math.isfinite(d_val):
        raise ValueError(f"computed damping d overflowed for e={e_val}, c={c_val}, m_eff={m_val}")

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

    Distinguishes:
      - ``t_force_release`` (t_{N=0}): instant when N = c*delta + d*v_pen drops to 0.
        At this instant residual compression is ``delta_sep = 2*zeta*e*v0/omega0``
        and remaining spring energy is ``stored_at_force_release = 0.5*c*delta_sep^2``.
      - ``t_clearance`` (t_clear = t_{N=0} + 2*zeta/omega0): instant when the body
        finishes coasting out of delta > 0 under zero external load. By clearance,
        the entire ``stored_at_force_release`` appears as additional clipped-unloading
        heat (``heat_clipped_unloading``).
      - ``N_max``: interior peak for zeta < 0.5; right-hand onset limit d*v0 for
        zeta >= 0.5 (flagged by ``N_max_at_onset = True``).

    When ``external_normal_force`` is supplied, reports external-load impulses over
    both intervals and their ratio against ``m_eff * e * v0`` (and ``m_eff * v0``)
    to diagnose whether the zero-load isolated calibration remains valid.
    """
    c_val = _validate_finite("c", c)
    d_val = _validate_finite("d", d)
    m_val = _validate_finite("m_eff", m_eff)
    v_val = _validate_finite("v0", v0)
    f_ext = _validate_finite("external_normal_force", external_normal_force)
    if c_val <= 0.0:
        raise ValueError(f"c must be > 0; got {c_val}")
    if d_val < 0.0:
        raise ValueError(f"d must be >= 0; got {d_val}")
    if m_val <= 0.0:
        raise ValueError(f"m_eff must be > 0; got {m_val}")
    if v_val <= 0.0:
        raise ValueError(f"approach speed v0 must be > 0; got {v_val}")

    omega0 = math.sqrt(c_val / m_val)
    sqrt_cm = math.sqrt(c_val * m_val)
    zeta = d_val / (2.0 * sqrt_cm)
    phi = half_release_phase(zeta)
    e = restitution_clipped_kv(zeta)

    t_peak_pen = phi / omega0
    t_force_release = 2.0 * phi / omega0
    t_clearance = t_force_release + (2.0 * zeta / omega0)
    delta_max = (v_val / omega0) * math.sqrt(e)
    delta_sep = 2.0 * zeta * e * (v_val / omega0)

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
    energy_in = 0.5 * m_val * v_val * v_val
    stored_at_force_release = 0.5 * c_val * delta_sep * delta_sep
    heat_total = energy_in * (1.0 - e * e)
    heat_clipped_unloading = stored_at_force_release
    heat_force_phase = max(0.0, heat_total - heat_clipped_unloading)

    f_ext_abs = abs(f_ext)
    ext_imp_force = f_ext_abs * t_force_release
    ext_imp_clear = f_ext_abs * t_clearance
    rebound_mom = m_val * e * v_val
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


def restitution_elastogap(zeta: float, *, rtol: float = 1.0e-11, atol: float = 1.0e-13) -> float:
    """Isolated zero-load restitution for MSL 4.1.0 ``ElastoGap`` (n=1, symmetric clamp).

    MSL ``ElastoGap`` clamps damping symmetrically on both compression and rebound
    (``|f_d| <= |f_c|``), yielding ``e ~ 1/(sqrt(2)*beta)`` at large ``beta = 2*zeta``,
    distinct from ``CompliantStop1D``'s one-sided clipping (``e ~ 1/beta^2``).
    """
    z = _validate_finite("zeta", zeta)
    if z < 0.0:
        raise ValueError(f"zeta must be >= 0; got {z}")
    if z == 0.0:
        return 1.0
    d = 2.0 * z

    def rhs(_t: float, y: Sequence[float]) -> list[float]:
        x, v = y[0], y[1]
        if x > 0.0:
            fd = max(-x, min(x, d * v))
            n_force = x + fd
        else:
            n_force = 0.0
        return [v, -n_force]

    def ev_sep(_t: float, y: Sequence[float]) -> float:
        x, v = y[0], y[1]
        if v >= 0.0:
            return 1.0
        return min(x, x + d * v)

    ev_sep.terminal = True  # type: ignore[attr-defined]
    ev_sep.direction = -1  # type: ignore[attr-defined]

    t_max = max(20.0, 20.0 * z + 20.0)
    max_step = min(0.01, 0.25 / max(1.0, z))
    sol = solve_ivp(
        rhs,
        (0.0, t_max),
        [0.0, 1.0],
        events=ev_sep,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
    )
    if not sol.success or sol.t_events[0].size == 0:
        raise RuntimeError(f"restitution_elastogap failed to reach separation for zeta={z}")
    return float(-sol.y_events[0][0][1])


def elastogap_large_beta_asymptote(zeta: float) -> float:
    """Large-damping asymptote 1 / (sqrt(2) * 2 * zeta) for MSL ElastoGap (beta >> 1 only)."""
    z = _validate_finite("zeta", zeta)
    if z <= 0.0:
        raise ValueError(f"large-beta asymptote requires zeta > 0; got {z}")
    return 1.0 / (math.sqrt(2.0) * 2.0 * z)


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


def _unique_times_in_range(t_slice: np.ndarray, t_on: float, t_off: float) -> tuple[np.ndarray, int, float]:
    """Return unique timestamps in [t_on, t_off], count of strictly interior times, and max_dt."""
    eps = 1.0e-15 * max(1.0, abs(t_on), abs(t_off))
    vals = [float(t_slice[0])]
    for x in t_slice[1:]:
        fx = float(x)
        if fx - vals[-1] > eps:
            vals.append(fx)
    uniq = np.asarray(vals, dtype=float)
    interior = int(np.sum((uniq > t_on + eps) & (uniq < t_off - eps)))
    if uniq.size >= 2:
        max_dt = float(np.max(np.diff(uniq)))
    else:
        max_dt = float(max(0.0, t_off - t_on))
    return uniq, interior, max_dt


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
    ``delta`` or nonzero ``delta`` while ``active`` is false (catching accidental
    use of raw ``gap`` on finite-surface ports).

    If ``scheduled_times`` is supplied (e.g. the uniform output grid timestamps
    excluding solver event rows), ``n_scheduled_interior`` counts distinct
    scheduled interior output times inside each force-bearing pulse; otherwise
    distinct strictly-interior unique timestamps in ``t`` are counted.
    """
    t_arr = _as_1d_finite("t", t)
    if np.any(np.diff(t_arr) < 0.0):
        raise ValueError("time array t must be non-decreasing")
    n = t_arr.size
    d_arr = _as_1d_finite("delta", delta, n)
    n_arr = _as_1d_finite("N", N, n)
    if np.min(d_arr) < -delta_tol:
        raise ValueError(
            f"contact {name!r}: delta has negative value {float(np.min(d_arr)):.3e}; "
            "pass nonnegative CompliantStop1D.delta (never raw gap)"
        )
    if np.min(n_arr) < -N_tol:
        raise ValueError(f"contact {name!r}: normal force N has negative value {float(np.min(n_arr)):.3e}")

    gr_arr = _as_1d_finite("gap_rate", gap_rate, n) if gap_rate is not None else None
    avail_arr = _as_1d_finite("available", available, n) if available is not None else None
    act_arr = _as_1d_finite("active", active, n) if active is not None else None

    if act_arr is not None:
        inactive_mask = act_arr < 0.5
        if np.any(inactive_mask) and float(np.max(d_arr[inactive_mask])) > delta_tol:
            raise ValueError(
                f"contact {name!r}: delta={float(np.max(d_arr[inactive_mask])):.3e} > delta_tol while active==False; "
                "reconstruct delta = max(0, -h) only while active"
            )

    sched_arr: np.ndarray | None = None
    if scheduled_times is not None:
        sched_arr = np.unique(np.asarray(scheduled_times, dtype=float))

    avail_intervals: list[dict[str, float]] = []
    if avail_arr is not None:
        for i0, i1 in _contiguous_runs(avail_arr >= 0.5):
            avail_intervals.append({"t_start": float(t_arr[i0]), "t_end": float(t_arr[i1])})

    compression_episodes: list[dict[str, Any]] = []
    for i0, i1 in _contiguous_runs(d_arr > delta_tol):
        lo = max(0, i0 - 1) if (i0 > 0 and t_arr[i0 - 1] == t_arr[i0]) else i0
        hi = min(n - 1, i1 + 1) if (i1 + 1 < n and d_arr[i1 + 1] <= delta_tol) else i1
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
    for i0, i1 in _contiguous_runs(n_arr > N_tol):
        # Include immediately adjacent zero-load boundary rows so triangles to
        # exact release/onset event rows are captured without inflating duplicate times.
        lo = i0 - 1 if i0 > 0 else i0
        hi = i1 + 1 if i1 + 1 < n else i1
        t_on = float(t_arr[i0])
        t_off = float(t_arr[hi]) if (hi > i1 and n_arr[hi] <= N_tol) else float(t_arr[i1])
        duration = float(max(0.0, t_off - t_on))

        # Quadrature: use [i0, hi] when i0 already starts at an event row (duplicate time
        # or t_arr[lo] == t_arr[i0]), else include [lo, hi] while also reporting inner.
        imp_inner = _trapz_slice(t_arr, n_arr, i0, hi)
        imp_bracket = _trapz_slice(t_arr, n_arr, lo, hi)
        impulse = imp_inner if (i0 == 0 or t_arr[lo] == t_arr[i0]) else imp_bracket

        t_slice = t_arr[i0 : hi + 1]
        _, n_interior, max_dt = _unique_times_in_range(t_slice, t_on, t_off)
        eps_t = 1.0e-15 * max(1.0, abs(t_on), abs(t_off))
        if sched_arr is not None:
            n_sched_int = int(np.sum((sched_arr > t_on + eps_t) & (sched_arr < t_off - eps_t)))
        else:
            n_sched_int = n_interior
        max_dt_frac = max_dt / duration if duration > 0.0 else 1.0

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
                "t_off": t_off,
                "duration": duration,
                "n_unique_interior": n_interior,
                "n_scheduled_interior": n_sched_int,
                "max_dt": max_dt,
                "max_dt_fraction": max_dt_frac,
                "delta_max": float(np.max(d_arr[i0 : hi + 1])),
                "N_max": float(np.max(n_arr[i0 : hi + 1])),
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


def _window_impulse(t: np.ndarray, N: np.ndarray, t0: float, t1: float) -> float:
    """Integrate N(t) over [t0, t1] preserving duplicate-time rows."""
    if t1 <= t0:
        return 0.0
    # Restrict to indices inside [t0, t1] (with linear endpoint interpolation only if needed)
    mask = (t >= t0) & (t <= t1)
    idx = np.nonzero(mask)[0]
    if idx.size == 0:
        return 0.0
    ts = t[idx]
    ns = N[idx]
    # Add interpolated left/right boundary if t0/t1 fall strictly between grid points
    parts_t = [ts]
    parts_n = [ns]
    if ts[0] > t0 and idx[0] > 0:
        i_l = idx[0] - 1
        denom = t[idx[0]] - t[i_l]
        if denom > 0.0:
            n0 = N[i_l] + (N[idx[0]] - N[i_l]) * (t0 - t[i_l]) / denom
            parts_t.insert(0, np.array([t0]))
            parts_n.insert(0, np.array([n0]))
    if ts[-1] < t1 and idx[-1] + 1 < t.size:
        i_r = idx[-1] + 1
        denom = t[i_r] - t[idx[-1]]
        if denom > 0.0:
            n1 = N[idx[-1]] + (N[i_r] - N[idx[-1]]) * (t1 - t[idx[-1]]) / denom
            parts_t.append(np.array([t1]))
            parts_n.append(np.array([n1]))
    tt = np.concatenate(parts_t)
    nn = np.concatenate(parts_n)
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

    Episodes whose onset times lie within ``time_tol`` are grouped into an
    unordered simultaneous/unresolved cluster so sub-tolerance timing jitter
    cannot flip the signature. Pairwise overlaps between distinct contacts are
    qualified by overlap impulse as well as overlap duration.
    """
    if time_tol < 0.0 or min_impulse < 0.0 or max_omitted_impulse_total < 0.0 or min_overlap_impulse < 0.0:
        raise ValueError("tolerances and impulse budgets must be >= 0")

    raw_episodes: list[dict[str, Any]] = []
    for cname in sorted(episodes_by_contact.keys()):
        for ep in episodes_by_contact[cname].get("force_episodes", []):
            raw_episodes.append(dict(ep))
    raw_episodes.sort(key=lambda e: (e["t_on"], e["contact"], e["t_off"]))

    candidates_omit = [e for e in raw_episodes if e["impulse"] < min_impulse]
    omitted_total = float(sum(e["impulse"] for e in candidates_omit))
    budget_exceeded = bool(min_impulse > 0.0 and omitted_total > max_omitted_impulse_total)

    if budget_exceeded:
        retained = list(raw_episodes)
        omitted: list[dict[str, Any]] = []
    else:
        retained = [e for e in raw_episodes if e["impulse"] >= min_impulse]
        omitted = candidates_omit

    # Cluster onsets within time_tol (single-linkage in sorted onset order)
    clusters: list[list[dict[str, Any]]] = []
    for ep in retained:
        if not clusters or (ep["t_on"] - clusters[-1][-1]["t_on"]) > time_tol:
            clusters.append([ep])
        else:
            clusters[-1].append(ep)

    cluster_signature = tuple(
        tuple(sorted(e["contact"] for e in cl)) for cl in clusters
    )

    # Pre-convert signals for exact overlap-window impulse calculation
    sig_arrays: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    if signals_by_contact is not None:
        for cname, (tt, nn) in signals_by_contact.items():
            t_a = _as_1d_finite(f"{cname}.t", tt)
            n_a = _as_1d_finite(f"{cname}.N", nn, t_a.size)
            sig_arrays[cname] = (t_a, n_a)

    overlaps: list[dict[str, Any]] = []
    sig_overlap_pairs: set[tuple[str, str]] = set()
    for i in range(len(retained)):
        e1 = retained[i]
        for j in range(i + 1, len(retained)):
            e2 = retained[j]
            if e1["contact"] == e2["contact"]:
                continue
            ov_start = max(e1["t_on"], e2["t_on"])
            ov_end = min(e1["t_off"], e2["t_off"])
            if ov_end <= ov_start:
                continue
            ov_dur = float(ov_end - ov_start)
            c1, c2 = e1["contact"], e2["contact"]
            if c1 in sig_arrays and c2 in sig_arrays:
                imp1 = _window_impulse(sig_arrays[c1][0], sig_arrays[c1][1], ov_start, ov_end)
                imp2 = _window_impulse(sig_arrays[c2][0], sig_arrays[c2][1], ov_start, ov_end)
            else:
                imp1 = float(e1["impulse"])
                imp2 = float(e2["impulse"])
            significant = bool(min(imp1, imp2) >= min_overlap_impulse)
            pair = (c1, c2) if c1 <= c2 else (c2, c1)
            overlaps.append(
                {
                    "contacts": pair,
                    "t_start": float(ov_start),
                    "t_end": float(ov_end),
                    "duration": ov_dur,
                    "overlap_impulses": {c1: float(imp1), c2: float(imp2)},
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
                rv = float(re[key])
                cv = float(ce[key])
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
    pulse_rel_tol: float = 0.02,
    min_pulse_impulse: float = 0.0,
    min_scheduled_interior: int = 3,
    max_dt_fraction: float = 0.5,
    check_pulse_coverage_on: str = "grid_refined",
) -> dict[str, Any]:
    """Gate 1: independent solver-tolerance and output-grid refinement audit.

    Each run mapping must provide:
      - ``tolerance`` (float): solver tolerance
      - ``step_size`` (float): output grid interval
      - ``observables`` (Mapping[str, float]): declared target observables
      - ``episodes`` (Mapping[str, dict]): output of ``extract_contact_episodes`` per contact
    """
    if not observable_tols:
        raise ValueError("observable_tols must declare at least one target observable")

    failures: list[str] = []
    if not (float(tol_refined["tolerance"]) < float(baseline["tolerance"])):
        raise ValueError("tol_refined.tolerance must be strictly tighter than baseline.tolerance")
    if not (float(grid_refined["step_size"]) < float(baseline["step_size"])):
        raise ValueError("grid_refined.step_size must be strictly smaller than baseline.step_size")

    u_num: dict[str, float] = {}
    obs_details: dict[str, dict[str, float]] = {}
    for obs, tol in observable_tols.items():
        if tol <= 0.0 or not math.isfinite(tol):
            raise ValueError(f"observable tolerance for {obs!r} must be finite and > 0")
        vb = _validate_finite(f"baseline[{obs}]", baseline["observables"][obs])
        vt = _validate_finite(f"tol_refined[{obs}]", tol_refined["observables"][obs])
        vg = _validate_finite(f"grid_refined[{obs}]", grid_refined["observables"][obs])
        dtol = abs(vt - vb)
        dgrid = abs(vg - vb)
        u_obs = max(dtol, dgrid)
        u_num[obs] = u_obs
        obs_details[obs] = {
            "baseline": vb,
            "tol_refined": vt,
            "grid_refined": vg,
            "tol_diff": dtol,
            "grid_diff": dgrid,
            "u_num": u_obs,
            "tol": float(tol),
        }
        if dtol > tol:
            failures.append(f"tolerance refinement: {obs} shifted {dtol:.3e} > {tol:.3e}")
        if dgrid > tol:
            failures.append(f"grid refinement: {obs} shifted {dgrid:.3e} > {tol:.3e}")

    tol_p_fail, tol_p_det = _compare_matched_pulses(
        baseline["episodes"],
        tol_refined["episodes"],
        rel_tol=pulse_rel_tol,
        min_impulse=min_pulse_impulse,
        label="tolerance refinement",
    )
    grid_p_fail, grid_p_det = _compare_matched_pulses(
        baseline["episodes"],
        grid_refined["episodes"],
        rel_tol=pulse_rel_tol,
        min_impulse=min_pulse_impulse,
        label="grid refinement",
    )
    failures.extend(tol_p_fail)
    failures.extend(grid_p_fail)

    cov_target = {"baseline": baseline, "tol_refined": tol_refined, "grid_refined": grid_refined}.get(
        check_pulse_coverage_on
    )
    if cov_target is None:
        raise ValueError(f"invalid check_pulse_coverage_on={check_pulse_coverage_on!r}")

    coverage_details: dict[str, list[dict[str, Any]]] = {}
    for cname, rec in sorted(cov_target["episodes"].items()):
        c_cov = []
        for idx, ep in enumerate(rec.get("force_episodes", [])):
            if ep["impulse"] < min_pulse_impulse:
                continue
            ok_int = ep["n_scheduled_interior"] >= min_scheduled_interior
            ok_dt = ep["max_dt_fraction"] <= max_dt_fraction
            c_cov.append(
                {
                    "pulse": idx,
                    "duration": ep["duration"],
                    "n_scheduled_interior": ep["n_scheduled_interior"],
                    "max_dt_fraction": ep["max_dt_fraction"],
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
                    f"{ep['max_dt_fraction']:.3f} > {max_dt_fraction:.3f}"
                )
        coverage_details[cname] = c_cov

    passed = len(failures) == 0
    return {
        "passed": passed,
        "status": "PASS" if passed else "NUMERICAL_UNRESOLVED",
        "u_num": u_num,
        "observable_details": obs_details,
        "pulse_tol_details": tol_p_det,
        "pulse_grid_details": grid_p_det,
        "pulse_coverage": coverage_details,
        "failures": failures,
    }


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
) -> dict[str, Any]:
    """Gate 2: geometrically spaced absolute-stiffness convergence & penetration audit.

    Each element of ``levels`` must provide:
      - ``stiffness_scale`` (float): common positive stiffness multiplier c (strictly increasing)
      - ``observables`` (Mapping[str, float]): declared rigid-limit target observables
      - ``event_sequence`` (Mapping[str, Any]): output of ``extract_event_sequence``
      - ``max_delta_by_contact`` (Mapping[str, float]): max active penetration per contact
      - optional ``max_curvature_pen_by_contact`` (Mapping[str, float]): max_t(delta * |kappa|)

    Uses Richardson O(c^-1/2) remaining-bias estimation ``|Q_n - Q_{n-1}| / (sqrt(r) - 1)``
    at the finest level and checks signed-difference consistency across the top three levels.
    """
    if not damping_policy or not damping_policy.strip():
        raise ValueError("damping_policy must be explicitly documented (non-empty string)")
    if len(levels) < min_levels:
        raise ValueError(f"need at least {min_levels} stiffness levels; got {len(levels)}")
    if not observable_tols:
        raise ValueError("observable_tols must declare at least one target observable")
    if max_pen_ratio <= 0.0 or max_curvature_pen <= 0.0:
        raise ValueError("penetration budgets must be > 0")

    scales = [_validate_finite(f"levels[{i}].stiffness_scale", lv["stiffness_scale"]) for i, lv in enumerate(levels)]
    for i, sc in enumerate(scales):
        if sc <= 0.0:
            raise ValueError(f"stiffness_scale must be > 0; got {sc}")
        if i > 0 and sc <= scales[i - 1]:
            raise ValueError(f"stiffness_scale must be strictly increasing; got {scales}")

    step_ratios = [scales[i] / scales[i - 1] for i in range(1, len(scales))]
    if step_ratios[-1] < min_step_ratio:
        raise ValueError(
            f"finest stiffness step ratio {step_ratios[-1]:.3g} < min_step_ratio {min_step_ratio:.3g}"
        )

    failures: list[str] = []
    status_flags: list[str] = []

    # 1. Event-sequence stability across finest two levels (and flag coarse-level flips)
    sigs = [lv["event_sequence"]["signature"] for lv in levels]
    coarse_flips = [i for i in range(1, len(sigs) - 1) if sigs[i] != sigs[-1]]
    if sigs[-1] != sigs[-2]:
        status_flags.append("EVENT_REGIME_FLIP")
        failures.append(
            f"event topology flipped between finest levels {scales[-2]:.3g} and {scales[-1]:.3g}: "
            f"{sigs[-2]!r} -> {sigs[-1]!r}"
        )

    # 2. Geometric penetration & curvature-penetration budgets at the finest level
    finest = levels[-1]
    pen_details: dict[str, dict[str, float]] = {}
    for cname, l_geom in geom_scales.items():
        lg = _validate_finite(f"geom_scales[{cname}]", l_geom)
        if lg <= 0.0:
            raise ValueError(f"geom_scales[{cname!r}] must be > 0; got {lg}")
        d_max = _validate_finite(f"max_delta[{cname}]", finest["max_delta_by_contact"][cname])
        ratio = d_max / lg
        rec: dict[str, float] = {"delta_max": d_max, "geom_scale": lg, "pen_ratio": ratio, "budget": max_pen_ratio}
        if ratio > max_pen_ratio:
            status_flags.append("PENETRATION_EXCEEDED")
            failures.append(
                f"contact {cname!r} penetration ratio {ratio:.4e} (delta={d_max:.4e}, L={lg:.4e}) "
                f"> budget {max_pen_ratio:.4e}"
            )
        curv_map = finest.get("max_curvature_pen_by_contact")
        if curv_map is not None and cname in curv_map:
            dk = _validate_finite(f"max_curvature_pen[{cname}]", curv_map[cname])
            rec["curvature_pen"] = dk
            rec["curvature_budget"] = max_curvature_pen
            if dk > max_curvature_pen:
                status_flags.append("PENETRATION_EXCEEDED")
                failures.append(
                    f"contact {cname!r} curvature-penetration delta*|kappa|={dk:.4e} > budget {max_curvature_pen:.4e}"
                )
        pen_details[cname] = rec

    # 3. Signed-difference convergence & O(c^-1/2) Richardson remaining-bias test
    r_f = step_ratios[-1]
    r_p = step_ratios[-2]
    denom_half = math.sqrt(r_f) - 1.0
    u_stiff: dict[str, float] = {}
    obs_details: dict[str, dict[str, Any]] = {}

    for obs, tol in observable_tols.items():
        if tol <= 0.0 or not math.isfinite(tol):
            raise ValueError(f"observable tolerance for {obs!r} must be finite and > 0")
        vals = [_validate_finite(f"levels[{i}].observables[{obs}]", lv["observables"][obs]) for i, lv in enumerate(levels)]
        diffs = [vals[i] - vals[i - 1] for i in range(1, len(vals))]
        d_prev = diffs[-2]
        d_last = diffs[-1]
        noise = float(noise_floor_by_obs.get(obs, 0.0)) if noise_floor_by_obs is not None else 0.0

        bias_half = abs(d_last) / denom_half
        above_noise = max(abs(d_prev), abs(d_last)) > max(noise, 1.0e-15)
        sign_reversed = (d_prev * d_last < 0.0) and (min(abs(d_prev), abs(d_last)) > max(noise, 1.0e-15))

        # Empirical convergence order p in Q(c) = Q_inf + A * c^(-p)
        p_emp: float | None = None
        if abs(d_prev) > max(noise, 1.0e-15) and abs(d_last) > max(noise, 1.0e-15):
            # For geometric ratios r_p, r_f:
            # |d_prev| / |d_last| = ((r_p^p - 1)/(1 - r_f^-p)) * ... -> exact when r_p == r_f: r^p
            if abs(r_f - r_p) / max(r_f, r_p) < 1.0e-3:
                p_emp = math.log(abs(d_prev) / abs(d_last)) / math.log(r_f)
            else:
                p_emp = math.log(abs(d_prev) / abs(d_last)) / (0.5 * math.log(r_f * r_p))

        # If empirical rate is slower than 0.5 (and well above noise), inflate remaining bias conservatively
        if p_emp is not None and 0.0 < p_emp < 0.45 and abs(d_last) > max(noise, 1.0e-15):
            p_eff = max(p_emp, 0.25)
            bias_est = max(bias_half, abs(d_last) / (r_f**p_eff - 1.0))
        else:
            bias_est = bias_half

        u_stiff[obs] = bias_est
        obs_ok = True
        obs_notes: list[str] = []

        if sign_reversed and bias_est > 0.25 * tol:
            obs_ok = False
            obs_notes.append("signed_difference_reversal_above_noise")
            status_flags.append("UNCONVERGED_STIFFNESS")
            failures.append(
                f"{obs}: signed differences reversed above noise ({d_prev:+.3e} -> {d_last:+.3e}); "
                "add another stiffness level"
            )
        if above_noise and abs(d_last) >= abs(d_prev) and abs(d_last) > 0.1 * tol:
            obs_ok = False
            obs_notes.append("non_shrinking_differences")
            status_flags.append("UNCONVERGED_STIFFNESS")
            failures.append(
                f"{obs}: differences did not shrink ({abs(d_prev):.3e} -> {abs(d_last):.3e})"
            )
        if bias_est > tol:
            obs_ok = False
            obs_notes.append("bias_exceeds_tol")
            status_flags.append("UNCONVERGED_STIFFNESS")
            failures.append(
                f"{obs}: estimated remaining bias {bias_est:.3e} > tol {tol:.3e} "
                f"(last_step={d_last:+.3e}, r={r_f:.3g})"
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
            "tol": float(tol),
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
        "stiffness_scales": scales,
        "step_ratios": step_ratios,
        "finest_signature": sigs[-1],
        "coarse_level_flips": coarse_flips,
        "penetration_details": pen_details,
        "u_stiff": u_stiff,
        "observable_details": obs_details,
        "failures": failures,
    }


def audit_ratio_sensitivity(
    path_reports: Mapping[str, Mapping[str, Any]],
    observable_tols: Mapping[str, float],
    *,
    declared_ratio_only: bool = False,
) -> dict[str, Any]:
    """Gate 3: between-path stiffness-ratio sensitivity and final verdict.

    Each entry in ``path_reports`` must provide:
      - ``ratio``: descriptive stiffness ratio (float or dict)
      - ``damping_policy`` (str)
      - ``numerical`` (dict): output of ``audit_numerical_refinement``
      - ``stiffness`` (dict): output of ``audit_stiffness_convergence``
      - ``observables`` (Mapping[str, float]): finest-level observables on that path
      - ``signature``: finest-level canonical event signature on that path

    Verdicts:
      - ``PATH_UNQUALIFIED``: one or more paths failed Gate 1 or Gate 2.
      - ``CONVERGED_DECLARED_RATIO``: single qualified path with ``declared_ratio_only=True``.
      - ``CONVERGED_PATH_DEPENDENT``: all paths independently qualified, but between-path
        shifts exceed within-path numerical + stiffness uncertainty and observable tolerances,
        or separately resolved event topologies differ across paths.
      - ``CONVERGED_RIGID_LIKE``: multiple paths (or isolated single contact) all qualified
        and agreeing within observable tolerances and sharing the same event topology.
    """
    if not path_reports:
        raise ValueError("path_reports must contain at least one path")
    if not observable_tols:
        raise ValueError("observable_tols must declare at least one target observable")

    unqualified: dict[str, dict[str, Any]] = {}
    for pname, rep in sorted(path_reports.items()):
        num_ok = bool(rep["numerical"]["passed"])
        stf_ok = bool(rep["stiffness"]["passed"])
        if not (num_ok and stf_ok):
            unqualified[pname] = {
                "numerical_status": rep["numerical"]["status"],
                "stiffness_status": rep["stiffness"]["status"],
                "failures": list(rep["numerical"]["failures"]) + list(rep["stiffness"]["failures"]),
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
        }

    pnames = sorted(path_reports.keys())
    if len(pnames) == 1:
        verdict = "CONVERGED_DECLARED_RATIO" if declared_ratio_only else "CONVERGED_RIGID_LIKE"
        return {
            "verdict": verdict,
            "rigid_like": verdict == "CONVERGED_RIGID_LIKE",
            "path_dependent": False,
            "unqualified_paths": {},
            "topology_differs": False,
            "observable_spreads": {
                obs: {
                    "values": {pnames[0]: float(path_reports[pnames[0]]["observables"][obs])},
                    "spread": 0.0,
                    "tol": float(tol),
                    "within_path_uncertainty": float(
                        path_reports[pnames[0]]["numerical"]["u_num"][obs]
                        + path_reports[pnames[0]]["stiffness"]["u_stiff"][obs]
                    ),
                    "significant_shift": False,
                }
                for obs, tol in observable_tols.items()
            },
            "shifted_observables": [],
        }

    sigs = {p: path_reports[p]["signature"] for p in pnames}
    topology_differs = len(set(sigs.values())) > 1

    obs_spreads: dict[str, dict[str, Any]] = {}
    shifted_obs: list[str] = []
    for obs, tol in observable_tols.items():
        if tol <= 0.0 or not math.isfinite(tol):
            raise ValueError(f"observable tolerance for {obs!r} must be finite and > 0")
        vals = {p: _validate_finite(f"{p}.observables[{obs}]", path_reports[p]["observables"][obs]) for p in pnames}
        u_each = {
            p: float(path_reports[p]["numerical"]["u_num"][obs] + path_reports[p]["stiffness"]["u_stiff"][obs])
            for p in pnames
        }
        p_min = min(pnames, key=lambda p: vals[p])
        p_max = max(pnames, key=lambda p: vals[p])
        spread = vals[p_max] - vals[p_min]
        u_pair = u_each[p_min] + u_each[p_max]
        sig_shift = bool(spread > tol and spread > u_pair)
        obs_spreads[obs] = {
            "values": vals,
            "min_path": p_min,
            "max_path": p_max,
            "spread": spread,
            "tol": float(tol),
            "within_path_uncertainty_pair": u_pair,
            "significant_shift": sig_shift,
        }
        if sig_shift:
            shifted_obs.append(obs)

    if topology_differs or shifted_obs:
        verdict = "CONVERGED_PATH_DEPENDENT"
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
    }
