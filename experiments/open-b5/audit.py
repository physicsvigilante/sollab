"""Independent native scientific regression for Sollab.Thermo.OpenPhaseChangeStore (Phase B5).

Exposes ``audit(run)`` using the ``run(name, tag, end, step, refuse='', **params)``
interface from ``experiments/open-b5/cases.py``. Every test drives the standalone
``Audit`` harness (built from MSL thermal and signal blocks) with explicit warm
parameter overrides, and verifies states ``(M, H)``, outputs ``(T, liquid, solid, f_liq)``,
heat-port coupling, plateau boundary crossings, reversals, and open-system energy/mass
closure against independent closed-form analytical solutions (linear, rational,
exponential, and power-law ODEs) plus fail-closed guard refusals.
"""

import math

import numpy as np
from scipy.integrate import cumulative_trapezoid

DEFAULTS = {
    "M0": 1.0,
    "H0": -21000.0,
    "L": 334000.0,
    "c_s": 2100.0,
    "c_l": 4200.0,
    "T_m": 273.15,
    "T_min": 200.0,
    "T_max": 400.0,
    "m_min": 0.05,
    "net0": 0.0,
    "netStep": 0.0,
    "tNet": 1.0e9,
    "adv0": 0.0,
    "advStep": 0.0,
    "tAdv": 1.0e9,
    "Q0": 0.0,
    "QStep": 0.0,
    "tQ": 1.0e9,
    "G": 0.0,
    "T_bath": 273.15,
}
PARAMS = tuple(DEFAULTS)


def _pack(**kw):
    """Merge overrides onto clean defaults and validate every Audit parameter."""
    extra = sorted(set(kw) - set(PARAMS))
    if extra:
        raise ValueError(f"Unknown Audit parameter(s): {extra}")
    packed = {}
    for name in PARAMS:
        val = float(kw.get(name, DEFAULTS[name]))
        if not math.isfinite(val):
            raise ValueError(f"Non-finite parameter {name}={val!r}")
        packed[name] = 0.0 if val == 0.0 else val
    return packed


def _err(x):
    return float(np.max(np.abs(x)))


def _thermo_from_mh(M, H, p):
    """Exact constitutive map (M, H) -> (T, liquid, solid, f_liq), enthalpy datum at solid T_m."""
    L = p["L"]
    c_s = p["c_s"]
    c_l = p["c_l"]
    T_m = p["T_m"]
    M_arr = np.asarray(M, dtype=float)
    H_arr = np.asarray(H, dtype=float)
    J = M_arr * L

    solid = H_arr < 0.0
    liquid_only = H_arr > J

    T = np.where(
        solid,
        T_m + H_arr / (M_arr * c_s),
        np.where(liquid_only, T_m + (H_arr - J) / (M_arr * c_l), T_m),
    )
    f_liq = np.where(
        solid,
        0.0,
        np.where(liquid_only, 1.0, np.clip(H_arr / J, 0.0, 1.0)),
    )
    liquid = M_arr * f_liq
    ice = M_arr * (1.0 - f_liq)
    return T, liquid, ice, f_liq


def _eval_linear_ode(u, M_a, Y_a, mdot, G, c, A):
    """Exact solution of dY/dt = A - (G / (M(t) * c)) * Y with M(u) = M_a + mdot*u.

    Works identically for solid enthalpy Y = H (with c = c_s, A = A_S) and for
    liquid excess enthalpy Y = H - M*L (with c = c_l, A = A_L).
    """
    u_arr = np.asarray(u, dtype=float)
    M = M_a + mdot * u_arr
    if G == 0.0:
        return Y_a + A * u_arr
    if mdot == 0.0:
        lam = G / (M_a * c)
        Y_inf = A / lam
        return Y_inf + (Y_a - Y_inf) * np.exp(-lam * u_arr)
    theta_a = Y_a / (M_a * c)
    alpha = 1.0 + G / (mdot * c)
    if abs(alpha) <= 1.0e-12:
        theta = theta_a + (A / (mdot * c)) * np.log(M / M_a)
    else:
        theta_inf = A / (G + mdot * c)
        theta = theta_inf + (theta_a - theta_inf) * (M_a / M) ** alpha
    return M * c * theta


def _zero_exit_time(dt, M_a, Y_a, mdot, G, c, A):
    """Earliest u in (0, dt] where _eval_linear_ode reaches Y = 0, or None."""
    if Y_a == 0.0:
        return None
    if G == 0.0:
        if A == 0.0:
            return None
        u = -Y_a / A
        return u if 0.0 < u <= dt + 1.0e-12 else None
    if mdot == 0.0:
        lam = G / (M_a * c)
        Y_inf = A / lam
        if Y_inf == 0.0:
            return None
        ratio = 1.0 - Y_a / Y_inf
        if ratio <= 1.0:
            return None
        u = math.log(ratio) / lam
        return u if 0.0 < u <= dt + 1.0e-12 else None
    theta_a = Y_a / (M_a * c)
    alpha = 1.0 + G / (mdot * c)
    if abs(alpha) <= 1.0e-12:
        if A == 0.0:
            return None
        arg = -mdot * c * theta_a / A
        if abs(arg) > 500.0:
            return None
        M_star = M_a * math.exp(arg)
        u = (M_star - M_a) / mdot
        return u if 0.0 < u <= dt + 1.0e-12 else None
    theta_inf = A / (G + mdot * c)
    if theta_inf == 0.0:
        return None
    ratio = 1.0 - theta_a / theta_inf
    if ratio <= 0.0:
        return None
    M_star = M_a * (ratio ** (1.0 / alpha))
    u = (M_star - M_a) / mdot
    return u if 0.0 < u <= dt + 1.0e-12 else None


def _build_exact_segments(p, end):
    """Construct exact piecewise-analytical segments on [0, end] and crossing times."""
    L = p["L"]
    c_s = p["c_s"]
    c_l = p["c_l"]
    T_m = p["T_m"]
    G = p["G"]
    T_bath = p["T_bath"]

    knots = [0.0, float(end)]
    for t_key, step_key in (("tNet", "netStep"), ("tAdv", "advStep"), ("tQ", "QStep")):
        if p[step_key] != 0.0 and 0.0 < p[t_key] < end:
            knots.append(float(p[t_key]))
    knots = sorted(set(knots))

    M_cur = p["M0"]
    H_cur = p["H0"]
    M_in_cur = 0.0
    H_adv_cur = 0.0

    segments = []
    lower_crossings = []
    upper_crossings = []

    for idx in range(len(knots) - 1):
        t_cur = knots[idx]
        t_seg_end = knots[idx + 1]
        t_mid = 0.5 * (t_cur + t_seg_end)
        mdot = p["net0"] + (p["netStep"] if t_mid >= p["tNet"] else 0.0)
        adv = p["adv0"] + (p["advStep"] if t_mid >= p["tAdv"] else 0.0)
        Q_ext = p["Q0"] + (p["QStep"] if t_mid >= p["tQ"] else 0.0)

        A_P = Q_ext + adv + G * (T_bath - T_m)
        A_L = A_P - mdot * L

        guard = 0
        while t_cur < t_seg_end - 1.0e-13:
            guard += 1
            if guard > 16:
                raise RuntimeError("Exceeded maximum regime transitions in segment")
            dt = t_seg_end - t_cur
            J_cur = M_cur * L
            eps_h = 1.0e-11 * max(1.0, abs(J_cur), abs(H_cur))

            if H_cur < -eps_h or (abs(H_cur) <= eps_h and A_P < 0.0):
                regime = "S"
                u_exit = _zero_exit_time(dt, M_cur, H_cur, mdot, G, c_s, A_P)
                hit = "lower" if u_exit is not None else None
            elif H_cur > J_cur + eps_h or (abs(H_cur - J_cur) <= eps_h and A_L > 0.0):
                regime = "L"
                E_cur = H_cur - J_cur
                u_exit = _zero_exit_time(dt, M_cur, E_cur, mdot, G, c_l, A_L)
                hit = "upper" if u_exit is not None else None
            else:
                regime = "P"
                u_low = -H_cur / A_P if (H_cur > eps_h and A_P < 0.0) else None
                u_high = (
                    (J_cur - H_cur) / A_L
                    if (J_cur - H_cur > eps_h and A_L > 0.0)
                    else None
                )
                candidates = []
                if u_low is not None and 0.0 < u_low <= dt + 1.0e-12:
                    candidates.append((u_low, "lower"))
                if u_high is not None and 0.0 < u_high <= dt + 1.0e-12:
                    candidates.append((u_high, "upper"))
                if candidates:
                    u_exit, hit = min(candidates, key=lambda item: item[0])
                else:
                    u_exit, hit = None, None

            u_step = dt if u_exit is None else min(u_exit, dt)
            t_next = t_cur + u_step
            segments.append(
                {
                    "t0": t_cur,
                    "t1": t_next,
                    "regime": regime,
                    "M0": M_cur,
                    "H0": H_cur,
                    "M_in0": M_in_cur,
                    "H_adv0": H_adv_cur,
                    "mdot": mdot,
                    "adv": adv,
                    "Q_ext": Q_ext,
                    "A_P": A_P,
                    "A_L": A_L,
                }
            )

            M_next = M_cur + mdot * u_step
            if regime == "S":
                H_next = (
                    0.0
                    if hit == "lower"
                    else float(
                        _eval_linear_ode(u_step, M_cur, H_cur, mdot, G, c_s, A_P)
                    )
                )
            elif regime == "L":
                E_next = (
                    0.0
                    if hit == "upper"
                    else float(
                        _eval_linear_ode(
                            u_step, M_cur, H_cur - M_cur * L, mdot, G, c_l, A_L
                        )
                    )
                )
                H_next = M_next * L + E_next
            else:
                if hit == "lower":
                    H_next = 0.0
                elif hit == "upper":
                    H_next = M_next * L
                else:
                    H_next = H_cur + A_P * u_step

            if hit == "lower" and t_next < end - 1.0e-12:
                lower_crossings.append(t_next)
            elif hit == "upper" and t_next < end - 1.0e-12:
                upper_crossings.append(t_next)

            M_in_cur += mdot * u_step
            H_adv_cur += adv * u_step
            M_cur = M_next
            H_cur = H_next
            t_cur = t_next

    return segments, lower_crossings, upper_crossings


def _eval_exact(segments, p, t):
    """Evaluate exact analytical continuous trajectories at arbitrary timestamps t."""
    t_arr = np.asarray(t, dtype=float)
    M = np.empty_like(t_arr)
    H = np.empty_like(t_arr)
    M_in = np.empty_like(t_arr)
    H_adv = np.empty_like(t_arr)

    L = p["L"]
    c_s = p["c_s"]
    c_l = p["c_l"]
    G = p["G"]

    covered = np.zeros(len(t_arr), dtype=bool)
    for idx, seg in enumerate(segments):
        t0, t1 = seg["t0"], seg["t1"]
        if idx == 0:
            mask = (t_arr >= t0 - 1.0e-12) & (t_arr <= t1 + 1.0e-12)
        else:
            mask = (~covered) & (t_arr >= t0 - 1.0e-12) & (t_arr <= t1 + 1.0e-12)
        if not np.any(mask):
            continue
        u = np.clip(t_arr[mask] - t0, 0.0, t1 - t0)
        M_s = seg["M0"] + seg["mdot"] * u
        if seg["regime"] == "S":
            H_s = _eval_linear_ode(
                u, seg["M0"], seg["H0"], seg["mdot"], G, c_s, seg["A_P"]
            )
        elif seg["regime"] == "L":
            E_s = _eval_linear_ode(
                u, seg["M0"], seg["H0"] - seg["M0"] * L, seg["mdot"], G, c_l, seg["A_L"]
            )
            H_s = M_s * L + E_s
        else:
            H_s = seg["H0"] + seg["A_P"] * u

        M[mask] = M_s
        H[mask] = H_s
        M_in[mask] = seg["M_in0"] + seg["mdot"] * u
        H_adv[mask] = seg["H_adv0"] + seg["adv"] * u
        covered |= mask

    assert np.all(covered), "Some sample timestamps fell outside [0, end]"
    T, liquid, ice, f_liq = _thermo_from_mh(M, H, p)
    Q_cum = H - p["H0"] - H_adv
    return {
        "M": M,
        "H": H,
        "T": T,
        "liquid": liquid,
        "ice": ice,
        "f_liq": f_liq,
        "M_in": M_in,
        "H_adv_cum": H_adv,
        "Q_cum": Q_cum,
    }


def _find_zero_crossings(t, s, eps):
    """Locate genuine sign-reversal zero crossings of a continuous trace s(t)."""
    crossings = []
    last_sign = 0
    last_idx = None
    for idx, val in enumerate(s):
        if val > eps:
            sign = 1
        elif val < -eps:
            sign = -1
        else:
            continue
        if last_sign != 0 and sign != last_sign:
            if idx == last_idx + 1:
                s0, s1 = float(s[last_idx]), float(val)
                t_cross = float(t[last_idx]) + (-s0) / (s1 - s0) * (
                    float(t[idx]) - float(t[last_idx])
                )
            else:
                t_cross = float(np.mean(t[last_idx + 1 : idx]))
            if not crossings or abs(t_cross - crossings[-1]) > 1.0e-5:
                crossings.append(t_cross)
        last_sign = sign
        last_idx = idx
    return crossings


def audit(run):
    """Run independent scientific regression checks on Audit via ``run``."""
    seen = set()
    summary = {}

    def verify(tag, params, end, step, check_crossings=True):
        assert tag.startswith("audit") and tag.isalnum() and tag not in seen, tag
        seen.add(tag)

        t, y, m = run("Audit", tag, end, step, **params)
        M = y("store.M")
        H = y("store.H")
        T = y("store.T")
        liquid = y("store.liquid")
        ice = y("store.solid")
        f_liq = y("store.f_liq")
        T_port = y("tSensor.T")
        Q_port = y("qSensor.Q_flow")
        M_in = y("M_in")
        Q_cum = y("Q_cum")
        H_adv_cum = y("H_adv_cum")

        for arr in (
            M,
            H,
            T,
            liquid,
            ice,
            f_liq,
            T_port,
            Q_port,
            M_in,
            Q_cum,
            H_adv_cum,
        ):
            assert len(arr) == len(t) and np.isfinite(arr).all(), tag

        # 1. Domain guards and bounds on every recorded sample.
        assert float(np.min(M)) > params["m_min"], (
            tag,
            float(np.min(M)),
            params["m_min"],
        )
        assert float(np.min(T)) >= params["T_min"] - 1.0e-12, (tag, float(np.min(T)))
        assert float(np.max(T)) <= params["T_max"] + 1.0e-12, (tag, float(np.max(T)))
        assert (
            float(np.min(f_liq)) >= -1.0e-12 and float(np.max(f_liq)) <= 1.0 + 1.0e-12
        )
        assert float(np.min(liquid)) >= -1.0e-12 and float(np.min(ice)) >= -1.0e-12

        # 2. Exact pointwise constitutive thermodynamic identities and port coupling.
        scale_M = max(1.0, float(np.max(M)))
        scale_H = max(1.0, float(np.max(np.abs(H))), float(np.max(M)) * params["L"])
        H_recon = ice * params["c_s"] * (T - params["T_m"]) + liquid * (
            params["L"] + params["c_l"] * (T - params["T_m"])
        )
        phase_sum_err = _err(liquid + ice - M)
        frac_err = max(_err(liquid - M * f_liq), _err(ice - M * (1.0 - f_liq)))
        recon_err = _err(H - H_recon)
        port_T_err = _err(T_port - T)
        dT = T - params["T_m"]
        comp_liq = float(np.min(dT * liquid))
        comp_ice = float(np.max(dT * ice))

        assert phase_sum_err < 1.0e-10 * scale_M, (tag, phase_sum_err)
        assert frac_err < 1.0e-10 * scale_M, (tag, frac_err)
        assert recon_err < 1.0e-7 * scale_H, (tag, recon_err)
        assert port_T_err < 1.0e-11, (tag, port_T_err)
        assert comp_liq >= -1.0e-8 * scale_M and comp_ice <= 1.0e-8 * scale_M, (
            tag,
            comp_liq,
            comp_ice,
        )

        # 3. Open-system mass and first-law energy ledgers + independent quadrature.
        mass_balance_err = _err(M - params["M0"] - M_in)
        energy_balance_err = _err(H - params["H0"] - Q_cum - H_adv_cum)
        Q_trap = cumulative_trapezoid(Q_port, t, initial=0.0)
        quad_err = _err(Q_trap - Q_cum)
        scale_Q = max(
            1.0, float(np.max(np.abs(Q_cum))), float(np.max(np.abs(Q_port))) * end
        )

        assert mass_balance_err < 1.0e-9 * scale_M, (tag, mass_balance_err)
        assert energy_balance_err < max(1.0e-5, 1.0e-9 * scale_H), (
            tag,
            energy_balance_err,
        )
        assert quad_err < max(1.0e-4, 5.0e-5 * scale_Q), (tag, quad_err)

        # Instantaneous MSL heat-flow balance on all non-step samples.
        Q_ext_t = params["Q0"] + np.where(t < params["tQ"], 0.0, params["QStep"])
        Q_law = Q_ext_t + params["G"] * (params["T_bath"] - T)
        if params["QStep"] != 0.0 and 0.0 < params["tQ"] < end:
            interior = np.abs(t - params["tQ"]) > 1.0e-7
        else:
            interior = np.ones_like(t, dtype=bool)
        scale_P = max(1.0, float(np.max(np.abs(Q_law))))
        q_law_err = _err(Q_port[interior] - Q_law[interior])
        assert q_law_err < max(1.0e-7, 1.0e-8 * scale_P), (tag, q_law_err)

        # 4. Independent closed-form analytical solution verification.
        segments, ref_low, ref_high = _build_exact_segments(params, end)
        ref = _eval_exact(segments, params, t)

        err_M = _err(M - ref["M"])
        err_H = _err(H - ref["H"])
        err_T = _err(T - ref["T"])
        err_liq = _err(liquid - ref["liquid"])
        err_ice = _err(ice - ref["ice"])
        err_f = _err(f_liq - ref["f_liq"])
        err_Q_cum = _err(Q_cum - ref["Q_cum"])

        assert err_M < 1.0e-8 * scale_M, (tag, err_M)
        assert err_H < max(1.0e-4, 1.0e-7 * scale_H), (tag, err_H)
        assert err_T < 1.0e-5, (tag, err_T)
        assert err_liq < 1.0e-6 * scale_M, (tag, err_liq)
        assert err_ice < 1.0e-6 * scale_M, (tag, err_ice)
        assert err_f < 1.0e-6, (tag, err_f)
        assert err_Q_cum < max(1.0e-4, 1.0e-7 * scale_H), (tag, err_Q_cum)

        crossing_err = 0.0
        if check_crossings:
            eps_c = 1.0e-6 * scale_H
            got_low = _find_zero_crossings(t, H, eps_c)
            got_high = _find_zero_crossings(t, H - M * params["L"], eps_c)
            assert len(got_low) == len(ref_low), (tag, "lower", got_low, ref_low)
            assert len(got_high) == len(ref_high), (tag, "upper", got_high, ref_high)
            if ref_low:
                crossing_err = max(
                    crossing_err, _err(np.array(got_low) - np.array(ref_low))
                )
            if ref_high:
                crossing_err = max(
                    crossing_err, _err(np.array(got_high) - np.array(ref_high))
                )
            assert crossing_err < 1.0e-4, (
                tag,
                crossing_err,
                got_low,
                ref_low,
                got_high,
                ref_high,
            )
            m["lowerCrossings"] = [float(x) for x in got_low]
            m["upperCrossings"] = [float(x) for x in got_high]
            m["crossingError_s"] = crossing_err

        m.update(
            M_end=float(M[-1]),
            H_end=float(H[-1]),
            T_end=float(T[-1]),
            f_liq_end=float(f_liq[-1]),
            err_M=err_M,
            err_H=err_H,
            err_T=err_T,
            err_f=err_f,
            massBalanceErr=mass_balance_err,
            energyBalanceErr=energy_balance_err,
            quadErr=quad_err,
            reconErr=recon_err,
        )
        summary[tag] = m
        return (
            t,
            {
                "M": M,
                "H": H,
                "T": T,
                "liquid": liquid,
                "ice": ice,
                "f_liq": f_liq,
                "Q_cum": Q_cum,
                "H_adv_cum": H_adv_cum,
            },
            m,
            ref_low,
            ref_high,
        )

    # 1. Closed-system textbook solid -> plateau -> liquid heating (PhaseChangeBody limit).
    p_closed = _pack(M0=0.8, H0=-0.8 * 2100.0 * 10.0, Q0=5000.0)
    _, _, m1, low1, high1 = verify("auditClosedMelt", p_closed, 65.0, 0.05)
    assert abs(low1[0] - 3.36) < 1.0e-12 and abs(high1[0] - 56.8) < 1.0e-12
    assert m1["T_end"] > 280.0

    # 2. Adiabatic open-system pouring of hot liquid onto subcooled ice (moving H = M(t)*L).
    T_in_hot = 353.15
    h_in_hot = 334000.0 + 4200.0 * (T_in_hot - 273.15)
    mdot_hot = 0.02
    p_hot = _pack(
        M0=0.5,
        H0=-0.5 * 2100.0 * 20.0,
        net0=mdot_hot,
        adv0=mdot_hot * h_in_hot,
        Q0=0.0,
    )
    _, tr2, m2, _low2, high2 = verify("auditOpenHotMix", p_hot, 50.0, 0.05)
    # Counterexample gap: ignoring moving M(t)*L would exit the plateau > 13 s too early.
    t2_fixed_mass = (p_hot["M0"] * p_hot["L"] - p_hot["H0"]) / p_hot["adv0"]
    m2["movingBoundaryShift_s"] = float(high2[0] - t2_fixed_mass)
    assert m2["movingBoundaryShift_s"] > 13.0
    assert _err(tr2["Q_cum"]) < 1.0e-10 and m2["T_end"] > 290.0

    # 3. Pure mass-driven liquid -> plateau transition at strictly constant enthalpy (adv=0, Q=0).
    p_quench = _pack(
        M0=0.6,
        H0=0.6 * (334000.0 + 4200.0 * 30.0),
        net0=0.015,
        adv0=0.0,
        Q0=0.0,
    )
    _, tr3, m3, low3, high3 = verify("auditIceQuench", p_quench, 30.0, 0.03)
    assert len(low3) == 0 and len(high3) == 1
    assert _err(tr3["H"] - p_quench["H0"]) < 1.0e-8
    assert abs(m3["T_end"] - 273.15) < 1.0e-8 and 0.7 < m3["f_liq_end"] < 0.85

    # 4. Manufactured mass and energy sinks (no physical drain after freeze-out) + cooling from plateau into subcooled solid.
    p_drain = _pack(
        M0=1.2,
        H0=0.6 * 334000.0,
        net0=-0.015,
        adv0=-0.015 * 334000.0,
        Q0=-2000.0,
    )
    _, _, m4, low4, high4 = verify("auditDrainSolid", p_drain, 40.0, 0.04)
    assert len(low4) == 1 and len(high4) == 0 and m4["T_end"] < 220.0

    # 5. Exact initialization at lower plateau edge H0 = 0: hold then immediate subcooling.
    p_low_edge = _pack(M0=0.8, H0=0.0, Q0=0.0, QStep=-3000.0, tQ=4.0)
    t5, tr5, m5, _, _ = verify(
        "auditStartLowerEdge", p_low_edge, 10.0, 0.02, check_crossings=False
    )
    hold5 = t5 < 4.0 - 1.0e-7
    after5 = t5 > 4.0 + 1.0e-3
    assert _err(tr5["T"][hold5] - 273.15) < 1.0e-11
    assert _err(tr5["f_liq"][hold5]) < 1.0e-12
    assert _err(tr5["liquid"][hold5]) < 1.0e-12
    assert np.all(tr5["T"][after5] < 273.15)
    m5["postStepMinT"] = float(np.min(tr5["T"][after5]))

    # 6. Exact initialization at upper plateau edge H0 = M0*L: hold then immediate liquid superheating.
    p_high_edge = _pack(
        M0=0.8,
        H0=0.8 * 334000.0,
        Q0=0.0,
        QStep=4000.0,
        tQ=4.0,
        net0=0.0,
        netStep=-0.01,
        tNet=4.0,
        adv0=0.0,
        advStep=-0.01 * 334000.0,
        tAdv=4.0,
    )
    t6, tr6, m6, _, _ = verify(
        "auditStartUpperEdge", p_high_edge, 10.0, 0.02, check_crossings=False
    )
    hold6 = t6 < 4.0 - 1.0e-7
    after6 = t6 > 4.0 + 1.0e-3
    assert _err(tr6["T"][hold6] - 273.15) < 1.0e-11
    assert _err(tr6["f_liq"][hold6] - 1.0) < 1.0e-12
    assert _err(tr6["ice"][hold6]) < 1.0e-12
    assert np.all(tr6["T"][after6] > 273.15)
    m6["postStepMaxT"] = float(np.max(tr6["T"][after6]))

    # 7. Coupled conductive bath heating + open mass inflow across solid -> plateau -> liquid.
    p_cond_melt = _pack(
        M0=0.5,
        H0=-0.5 * 2100.0 * 15.0,
        net0=0.01,
        adv0=0.01 * (334000.0 + 4200.0 * 10.0),
        Q0=0.0,
        G=250.0,
        T_bath=333.15,
    )
    t7, tr7, m7, low7, high7 = verify(
        "auditConductiveOpenMelt", p_cond_melt, 25.0, 0.025
    )
    assert len(low7) == 1 and len(high7) == 1 and m7["T_end"] > 310.0

    # 8. Coupled conductive cooling + prescribed sinks across liquid -> plateau -> solid.
    p_cond_freeze = _pack(
        M0=1.0,
        H0=1.0 * (334000.0 + 4200.0 * 25.0),
        net0=-0.012,
        adv0=-0.012 * 334000.0,
        Q0=0.0,
        G=300.0,
        T_bath=233.15,
    )
    _, _, m8, low8, high8 = verify(
        "auditConductiveOpenFreeze", p_cond_freeze, 35.0, 0.025
    )
    assert (
        len(low8) == 1
        and len(high8) == 1
        and high8[0] < low8[0]
        and m8["T_end"] < 250.0
    )

    # 9. Full 4-crossing round-trip reversal: solid -> plateau -> liquid -> plateau -> solid.
    p_cycle = _pack(
        M0=0.6,
        H0=-0.6 * 2100.0 * 10.0,
        Q0=9000.0,
        QStep=-18000.0,
        tQ=30.0,
        net0=0.01,
        netStep=-0.02,
        tNet=30.0,
        adv0=0.01 * 334000.0,
        advStep=-0.02 * 334000.0,
        tAdv=30.0,
    )
    _, _, m9, low9, high9 = verify("auditFullCycleReversal", p_cycle, 62.0, 0.04)
    assert len(low9) == 2 and len(high9) == 2
    assert low9[0] < high9[0] < 30.0 < high9[1] < low9[1]
    assert m9["T_end"] < 260.0

    # 10. Mid-plateau reversal with staggered step times (tNet = tAdv = 10 s, tQ = 15 s).
    p_mid = _pack(
        M0=1.0,
        H0=0.5 * 334000.0,
        Q0=4000.0,
        QStep=-8000.0,
        tQ=15.0,
        net0=0.02,
        netStep=-0.04,
        tNet=10.0,
        adv0=0.02 * 0.5 * 334000.0,
        advStep=-0.04 * 0.5 * 334000.0,
        tAdv=10.0,
    )
    _, tr10, _m10, low10, high10 = verify("auditMidPlateauReversal", p_mid, 30.0, 0.03)
    assert len(low10) == 0 and len(high10) == 0
    assert _err(tr10["T"] - 273.15) < 1.0e-10
    assert 0.1 < float(np.min(tr10["f_liq"])) < float(np.max(tr10["f_liq"])) < 0.9

    # 11. Constant-mass throughflow (net = 0): exact port-heat / advection cancellation then melt.
    p_cancel = _pack(
        M0=0.5,
        H0=0.5 * 0.6 * 334000.0,
        net0=0.0,
        Q0=5000.0,
        adv0=-5000.0,
        advStep=9000.0,
        tAdv=10.0,
    )
    t11, tr11, m11, low11, high11 = verify(
        "auditZeroNetAdvectionCycle", p_cancel, 25.0, 0.025
    )
    steady11 = t11 < 10.0 - 1.0e-7
    assert _err(tr11["H"][steady11] - p_cancel["H0"]) < 1.0e-8
    assert _err(tr11["M"] - p_cancel["M0"]) < 1.0e-11
    assert len(low11) == 0 and len(high11) == 1 and m11["T_end"] > 290.0

    # 12. Non-water substance parameter variation (warm overrides on all 9 store parameters).
    p_nonwater = _pack(
        M0=0.9,
        H0=-0.9 * 1400.0 * 20.0,
        L=180000.0,
        c_s=1400.0,
        c_l=2600.0,
        T_m=335.0,
        T_min=280.0,
        T_max=450.0,
        m_min=0.25,
        net0=0.015,
        adv0=0.015 * (180000.0 + 2600.0 * 30.0),
        Q0=2000.0,
        G=120.0,
        T_bath=385.0,
    )
    _, _, m12, low12, high12 = verify("auditNonWaterMaterial", p_nonwater, 35.0, 0.035)
    assert len(low12) == 1 and len(high12) == 1 and m12["T_end"] > 360.0

    # 13. Warm-override extensive/intensive scaling invariance (scale extensive parameters by 2.5x).
    kappa = 2.5
    p_scaled = _pack(
        **{
            **p_cond_melt,
            "M0": kappa * p_cond_melt["M0"],
            "H0": kappa * p_cond_melt["H0"],
            "m_min": kappa * p_cond_melt["m_min"],
            "net0": kappa * p_cond_melt["net0"],
            "adv0": kappa * p_cond_melt["adv0"],
            "Q0": kappa * p_cond_melt["Q0"],
            "G": kappa * p_cond_melt["G"],
        }
    )
    t13, tr13, m13, low13, high13 = verify(
        "auditWarmScaleInvariance", p_scaled, 25.0, 0.025
    )
    # Cross-check directly against auditConductiveOpenMelt on shared output timestamps.
    grid = np.linspace(0.0, 25.0, 251)
    T_scale_err = _err(np.interp(grid, t13, tr13["T"]) - np.interp(grid, t7, tr7["T"]))
    f_scale_err = _err(
        np.interp(grid, t13, tr13["f_liq"]) - np.interp(grid, t7, tr7["f_liq"])
    )
    M_scale_err = _err(
        np.interp(grid, t13, tr13["M"]) - kappa * np.interp(grid, t7, tr7["M"])
    )
    H_scale_err = _err(
        np.interp(grid, t13, tr13["H"]) - kappa * np.interp(grid, t7, tr7["H"])
    )
    trans_scale_err = max(abs(low13[0] - low7[0]), abs(high13[0] - high7[0]))
    assert T_scale_err < 1.0e-5 and f_scale_err < 1.0e-6
    assert M_scale_err < 1.0e-8 and H_scale_err < 1.0e-2 and trans_scale_err < 1.0e-5
    m13["scaleInvariance"] = {
        "kappa": kappa,
        "T_err": T_scale_err,
        "f_liq_err": f_scale_err,
        "M_err": M_scale_err,
        "H_err": H_scale_err,
        "transition_err_s": trans_scale_err,
    }

    # 14-18. Fail-closed guard refusals (M > m_min > 0 and T_min <= T <= T_max).
    refusals = (
        (
            "auditRefuseMassRuntime",
            1.0,
            0.01,
            _pack(
                M0=0.5, H0=0.25 * 334000.0, m_min=0.2, net0=-0.5, adv0=-0.5 * 334000.0
            ),
        ),
        (
            "auditRefuseMassInit",
            1.0,
            0.05,
            _pack(M0=0.04, H0=0.0, m_min=0.1),
        ),
        (
            "auditRefuseMminZero",
            1.0,
            0.05,
            _pack(M0=1.0, H0=0.0, m_min=0.0),
        ),
        (
            "auditRefuseTempLow",
            5.0,
            0.05,
            _pack(M0=1.0, H0=-21000.0, T_min=250.0, Q0=-15000.0),
        ),
        (
            "auditRefuseTempHigh",
            5.0,
            0.05,
            _pack(
                M0=1.0,
                H0=334000.0 + 4200.0 * 20.0,
                T_max=310.0,
                Q0=30000.0,
            ),
        ),
    )
    for tag, end_r, step_r, bad_params in refusals:
        assert tag.startswith("audit") and tag.isalnum() and tag not in seen, tag
        seen.add(tag)
        message = (
            "Outside condensed temperature range"
            if "Temp" in tag
            else "Condensed mass reached lower limit"
            if "Runtime" in tag
            else "Positive fusion heat"
        )
        run("Audit", tag, end_r, step_r, message, **bad_params)
        summary[tag] = {"refused": message}

    return summary
