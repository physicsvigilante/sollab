"""Independent native regression for Sollab.Thermo.ReversibleConverter.

Exposes ``audit(run)`` using ``run('Audit', tag, end, step, **params) -> (t, y, m)``
matching ``experiments/wet-b9/native.py``. Checks identical assertions at both
``1e-9`` and ``1e-11`` solver tolerances against closed-form analytical trajectories,
pointwise constitutive laws, two-port momentum/work-energy budgets, Carnot ratios,
common speed-shift invariance, temperature-swap symmetry, reversal, equal speeds,
isothermal slip, small-k scaling, and external-torque regimes.
"""

import json
import math

import numpy as np
from scipy.interpolate import CubicSpline

DEFAULTS = {
    "k": 0.05,
    "Js": 0.8,
    "Jh": 2.4,
    "phiS0": 0.0,
    "phiH0": 0.0,
    "wS0": 0.0,
    "wH0": 0.0,
    "Ta": 450.0,
    "Tb": 300.0,
    "rA": 0.0,
    "rB": 0.0,
    "tauS": 0.0,
    "tauH": 0.0,
}
PARAMS = tuple(DEFAULTS)


def _pack(**kw):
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


def _peak(a):
    return float(np.max(np.abs(a)))


def _int_lin_quad(t, f0, f1, g0, g1, g2):
    """Exact integral from 0 to t of (f0 + f1*u) * (g0 + g1*u + g2*u^2) du."""
    return (
        (f0 * g0) * t
        + 0.5 * (f0 * g1 + f1 * g0) * t**2
        + ((f0 * g2 + f1 * g1) / 3.0) * t**3
        + 0.25 * (f1 * g2) * t**4
    )


def _exact(t, p):
    """Independent closed-form analytical solution for Audit."""
    k = p["k"]
    Js, Jh = p["Js"], p["Jh"]
    phiS0, phiH0 = p["phiS0"], p["phiH0"]
    wS0, wH0 = p["wS0"], p["wH0"]
    Ta0, Tb0 = p["Ta"], p["Tb"]
    rA, rB = p["rA"], p["rB"]
    tauS, tauH = p["tauS"], p["tauH"]

    dT0 = Ta0 - Tb0
    dr = rA - rB
    Ta = Ta0 + rA * t
    Tb = Tb0 + rB * t
    dT = dT0 + dr * t

    tau_c2s_0 = k * dT0
    tau_c2s_1 = k * dr
    tau_flange = -(tau_c2s_0 + tau_c2s_1 * t)
    tau_support = -tau_flange

    aS0 = (tau_c2s_0 + tauS) / Js
    bS = tau_c2s_1 / Js
    aH0 = (-tau_c2s_0 + tauH) / Jh
    bH = -tau_c2s_1 / Jh

    wS = wS0 + aS0 * t + 0.5 * bS * t**2
    wH = wH0 + aH0 * t + 0.5 * bH * t**2
    phiS = phiS0 + wS0 * t + 0.5 * aS0 * t**2 + (bS / 6.0) * t**3
    phiH = phiH0 + wH0 * t + 0.5 * aH0 * t**2 + (bH / 6.0) * t**3

    w0 = wS0 - wH0
    aRel = aS0 - aH0
    bRel = bS - bH
    w = wS - wH
    dPhiRel = (phiS - phiH) - (phiS0 - phiH0)

    j = k * w
    power = -tau_flange * w
    Qa_flow = Ta * j
    Qb_flow = -Tb * j

    Qa = _int_lin_quad(t, k * Ta0, k * rA, w0, aRel, 0.5 * bRel)
    Qb = _int_lin_quad(t, -k * Tb0, -k * rB, w0, aRel, 0.5 * bRel)
    Ws = _int_lin_quad(t, tau_c2s_0, tau_c2s_1, wS0, aS0, 0.5 * bS)
    Wh = _int_lin_quad(t, -tau_c2s_0, -tau_c2s_1, wH0, aH0, 0.5 * bH)
    WextS = tauS * (phiS - phiS0)
    WextH = tauH * (phiH - phiH0)
    Sa = k * dPhiRel
    Sb = -Sa

    return {
        "Ta": Ta,
        "Tb": Tb,
        "dT": dT,
        "tau_flange": tau_flange,
        "tau_support": tau_support,
        "wS": wS,
        "wH": wH,
        "phiS": phiS,
        "phiH": phiH,
        "w": w,
        "j": j,
        "power": power,
        "Qa_flow": Qa_flow,
        "Qb_flow": Qb_flow,
        "Qa": Qa,
        "Qb": Qb,
        "Ws": Ws,
        "Wh": Wh,
        "WextS": WextS,
        "WextH": WextH,
        "Sa": Sa,
        "Sb": Sb,
    }


def _integrate_num(t, arr):
    idx = np.r_[np.diff(t) > 0.0, True]
    return CubicSpline(t[idx], arr[idx]).antiderivative()(t)


def _align(t, arr, grid):
    if len(t) == len(grid) and _peak(t - grid) < 1.0e-12:
        return arr
    idx = np.r_[np.diff(t) > 0.0, True]
    return CubicSpline(t[idx], arr[idx])(grid)


def _record_finite(m, updates):
    for key, val in updates.items():
        fval = float(val)
        assert math.isfinite(fval), (key, val)
        m[key] = fval


def audit(run):
    """Run the full independent regression suite against Audit."""
    seen = set()
    summary = {}

    def check(tag, end, step, **kw):
        assert tag.startswith("audit") and tag.isalnum() and tag not in seen, tag
        seen.add(tag)
        p = _pack(**kw)
        t, y, m = run("Audit", tag, end, step, **p)
        t = np.asarray(t, dtype=float)
        ref = _exact(t, p)

        phiS = y("shaft.phi")
        wS = y("shaft.w")
        phiH = y("housing.phi")
        wH = y("housing.w")
        w = y("conv.w")
        j = y("conv.j")
        power = y("conv.power")
        tauF = y("conv.flange.tau")
        tauSup = y("conv.support.tau")
        phiF = y("conv.flange.phi")
        phiSup = y("conv.support.phi")
        Ta = y("conv.a.T")
        Tb = y("conv.b.T")
        Qa_flow = y("conv.a.Q_flow")
        Qb_flow = y("conv.b.Q_flow")
        Qa = y("Qa")
        Qb = y("Qb")
        Ws = y("Ws")
        Wh = y("Wh")
        WextS = y("WextS")
        WextH = y("WextH")
        Sa = y("Sa")
        Sb = y("Sb")

        k = p["k"]
        Js, Jh = p["Js"], p["Jh"]
        wS0, wH0 = p["wS0"], p["wH0"]
        phiS0, phiH0 = p["phiS0"], p["phiH0"]
        tauS, tauH = p["tauS"], p["tauH"]

        # 1. Pointwise connector, kinematic, constitutive, and reversible laws
        constit_checks = [
            (phiF - phiS, max(1.0, _peak(phiS))),
            (phiSup - phiH, max(1.0, _peak(phiH))),
            (w - (wS - wH), max(1.0, _peak(wS), _peak(wH))),
            (j - k * w, max(1.0, _peak(j))),
            (tauF + k * (Ta - Tb), max(1.0, _peak(tauF))),
            (tauSup + tauF, max(1.0, _peak(tauF))),
            (tauF + y("shaft.flange_a.tau"), max(1.0, _peak(tauF))),
            (tauSup + y("housing.flange_a.tau"), max(1.0, _peak(tauF))),
            (Ta - ref["Ta"], max(1.0, _peak(Ta))),
            (Tb - ref["Tb"], max(1.0, _peak(Tb))),
            (Ta - y("bathA.port.T"), max(1.0, _peak(Ta))),
            (Tb - y("bathB.port.T"), max(1.0, _peak(Tb))),
            (Qa_flow + y("bathA.port.Q_flow"), max(1.0, _peak(Qa_flow))),
            (Qb_flow + y("bathB.port.Q_flow"), max(1.0, _peak(Qb_flow))),
            (Qa_flow - Ta * j, max(1.0, _peak(Qa_flow))),
            (Qb_flow + Tb * j, max(1.0, _peak(Qb_flow))),
            (power + tauF * w, max(1.0, _peak(power))),
            ((-tauF * wS) + (-tauSup * wH) - power, max(1.0, _peak(power), _peak(tauF * wS))),
            (Qa_flow + Qb_flow - power, max(1.0, _peak(Qa_flow), _peak(Qb_flow), _peak(power))),
            (Qa_flow / Ta + Qb_flow / Tb, max(1.0, _peak(j))),
            (Qa_flow / Ta - j, max(1.0, _peak(j))),
            (Qb_flow / Tb + j, max(1.0, _peak(j))),
        ]
        constit_err = max(_peak(res) / scale for res, scale in constit_checks)
        assert constit_err < 1.0e-11, (tag, "constitutive", constit_err)

        # 2. Exact closed-form kinematics
        state_checks = [
            (phiS - ref["phiS"], max(1.0, _peak(ref["phiS"]))),
            (phiH - ref["phiH"], max(1.0, _peak(ref["phiH"]))),
            (wS - ref["wS"], max(1.0, _peak(ref["wS"]))),
            (wH - ref["wH"], max(1.0, _peak(ref["wH"]))),
            (w - ref["w"], max(1.0, _peak(ref["w"]))),
            (tauF - ref["tau_flange"], max(1.0, _peak(ref["tau_flange"]))),
            (j - ref["j"], max(1.0, _peak(ref["j"]))),
            (power - ref["power"], max(1.0, _peak(ref["power"]), k * _peak(ref["dT"]))),
            (Qa_flow - ref["Qa_flow"], max(1.0, _peak(ref["Qa_flow"]), k * _peak(ref["Ta"]))),
            (Qb_flow - ref["Qb_flow"], max(1.0, _peak(ref["Qb_flow"]), k * _peak(ref["Tb"]))),
        ]
        state_err = max(_peak(res) / scale for res, scale in state_checks)
        assert state_err < 1.0e-7, (tag, "state", state_err)

        # 3. Angular momentum conservation / external impulse budget
        L0 = Js * wS0 + Jh * wH0
        L = Js * wS + Jh * wH
        L_scale = max(1.0, _peak(L), abs(L0), abs(tauS + tauH) * end)
        mom_err = _peak((L - L0) - (tauS + tauH) * t) / L_scale
        assert mom_err < 1.0e-7, (tag, "momentum", mom_err)

        # 4. Per-body work-energy theorem on BOTH shaft and housing ports
        dKE_s = 0.5 * Js * (wS**2 - wS0**2)
        dKE_h = 0.5 * Jh * (wH**2 - wH0**2)
        we_s = _peak(dKE_s - (Ws + WextS)) / max(1.0, _peak(dKE_s), _peak(Ws), _peak(WextS))
        we_h = _peak(dKE_h - (Wh + WextH)) / max(1.0, _peak(dKE_h), _peak(Wh), _peak(WextH))
        work_energy_err = max(we_s, we_h)
        assert work_energy_err < 1.0e-6, (tag, "workEnergy", we_s, we_h)

        # 5. Cumulative First Law, Second Law, exact integrals, and quadrature check
        energy_checks = [
            (Qa - ref["Qa"], max(1.0, _peak(ref["Qa"]))),
            (Qb - ref["Qb"], max(1.0, _peak(ref["Qb"]))),
            (Ws - ref["Ws"], max(1.0, _peak(ref["Ws"]))),
            (Wh - ref["Wh"], max(1.0, _peak(ref["Wh"]))),
            (WextS - ref["WextS"], max(1.0, _peak(ref["WextS"]))),
            (WextH - ref["WextH"], max(1.0, _peak(ref["WextH"]))),
            (Qa + Qb - (Ws + Wh), max(1.0, _peak(Qa), _peak(Qb), _peak(Ws), _peak(Wh))),
            (
                (dKE_s + dKE_h) - (Qa + Qb + WextS + WextH),
                max(1.0, _peak(dKE_s), _peak(dKE_h), _peak(Qa), _peak(Qb)),
            ),
            (Qa - _integrate_num(t, Qa_flow), max(1.0, _peak(Qa))),
            (Qb - _integrate_num(t, Qb_flow), max(1.0, _peak(Qb))),
            ((Ws + Wh) - _integrate_num(t, power), max(1.0, _peak(Ws), _peak(Wh))),
        ]
        energy_err = max(_peak(res) / scale for res, scale in energy_checks)
        assert energy_err < 1.0e-6, (tag, "energy", energy_err)

        dPhiRel = (phiS - phiH) - (phiS0 - phiH0)
        s_scale = max(1.0, _peak(ref["Sa"]))
        entropy_err = max(
            _peak(Sa - ref["Sa"]) / s_scale,
            _peak(Sb - ref["Sb"]) / s_scale,
            _peak(Sa + Sb) / s_scale,
            _peak(Sa - k * dPhiRel) / s_scale,
        )
        assert entropy_err < 1.0e-7, (tag, "entropy", entropy_err)

        _record_finite(
            m,
            {
                "constitutiveErr": constit_err,
                "stateErr": state_err,
                "momentumErr": mom_err,
                "workEnergyErr": work_energy_err,
                "energyErr": energy_err,
                "entropyErr": entropy_err,
                "endW": w[-1],
                "endWs": Ws[-1],
                "endWh": Wh[-1],
            },
        )
        summary[tag] = m
        return {
            "t": t,
            "p": p,
            "m": m,
            "phiS": phiS,
            "wS": wS,
            "phiH": phiH,
            "wH": wH,
            "w": w,
            "j": j,
            "power": power,
            "tauF": tauF,
            "tauSup": tauSup,
            "Ta": Ta,
            "Tb": Tb,
            "Qa_flow": Qa_flow,
            "Qb_flow": Qb_flow,
            "Qa": Qa,
            "Qb": Qb,
            "Ws": Ws,
            "Wh": Wh,
            "Sa": Sa,
            "Sb": Sb,
        }

    # 1. Free shaft & housing from rest with unequal inertias (Carnot engine spin-up)
    r_rest = check(
        "auditFreeRest",
        1.5,
        0.01,
        Js=0.8,
        Jh=2.4,
        phiS0=0.25,
        phiH0=-0.4,
        wS0=0.0,
        wH0=0.0,
        Ta=480.0,
        Tb=300.0,
        k=0.05,
    )
    mask_pos = r_rest["t"] > 0.1
    eta_carnot = 1.0 - 300.0 / 480.0
    assert np.all(r_rest["wS"][mask_pos] > 0.0) and np.all(r_rest["wH"][mask_pos] < 0.0)
    assert np.all(r_rest["power"][mask_pos] > 0.0)
    assert np.all(r_rest["Qa_flow"][mask_pos] > 0.0) and np.all(r_rest["Qb_flow"][mask_pos] < 0.0)
    assert _peak(r_rest["power"][mask_pos] / r_rest["Qa_flow"][mask_pos] - eta_carnot) < 1.0e-11
    assert _peak(-r_rest["Qb_flow"][mask_pos] / r_rest["Qa_flow"][mask_pos] - 300.0 / 480.0) < 1.0e-11
    assert r_rest["Ws"][-1] > 0.0 and r_rest["Wh"][-1] > 0.0
    assert abs(r_rest["Ws"][-1] / r_rest["Wh"][-1] - 2.4 / 0.8) < 1.0e-6

    # 2. Opposite-sign work across the two mechanical ports with free inertias
    r_opp = check(
        "auditFreeOpposingWork",
        1.0,
        0.01,
        Js=0.6,
        Jh=1.8,
        wS0=6.0,
        wH0=4.0,
        Ta=460.0,
        Tb=310.0,
        k=0.04,
    )
    assert np.all(r_opp["wH"] > 0.0)
    assert r_opp["Ws"][-1] > 60.0 and r_opp["Wh"][-1] < -10.0
    assert (r_opp["Ws"][-1] + r_opp["Wh"][-1]) > 50.0

    # 3. Common speed shift (Galilean rotational-frame invariance)
    base_kw = dict(
        Js=0.7,
        Jh=1.9,
        phiS0=0.3,
        phiH0=-0.2,
        wS0=2.5,
        wH0=-1.5,
        Ta=500.0,
        Tb=320.0,
        k=0.03,
    )
    r_base = check("auditShiftBase", 1.5, 0.01, **base_kw)
    for tag_sh, omega in (("auditShiftPos", 14.0), ("auditShiftNeg", -18.0)):
        r_sh = check(
            tag_sh,
            1.5,
            0.01,
            **{**base_kw, "wS0": base_kw["wS0"] + omega, "wH0": base_kw["wH0"] + omega},
        )
        grid = r_base["t"]
        inv_keys = ("w", "j", "power", "tauF", "tauSup", "Qa_flow", "Qb_flow", "Qa", "Qb", "Sa", "Sb")
        inv_err = max(
            _peak(_align(r_sh["t"], r_sh[key], grid) - r_base[key]) / max(1.0, _peak(r_base[key]))
            for key in inv_keys
        )
        wtot_sh = _align(r_sh["t"], r_sh["Ws"] + r_sh["Wh"], grid)
        wtot_base = r_base["Ws"] + r_base["Wh"]
        inv_err = max(inv_err, _peak(wtot_sh - wtot_base) / max(1.0, _peak(wtot_base)))
        tau_c2s = base_kw["k"] * (base_kw["Ta"] - base_kw["Tb"])
        ws_shift_err = _peak(
            (_align(r_sh["t"], r_sh["Ws"], grid) - r_base["Ws"]) - tau_c2s * omega * grid
        ) / max(1.0, _peak(r_sh["Ws"]))
        wh_shift_err = _peak(
            (_align(r_sh["t"], r_sh["Wh"], grid) - r_base["Wh"]) + tau_c2s * omega * grid
        ) / max(1.0, _peak(r_sh["Wh"]))
        wspeed_err = max(
            _peak(_align(r_sh["t"], r_sh["wS"], grid) - (r_base["wS"] + omega)) / max(1.0, abs(omega)),
            _peak(_align(r_sh["t"], r_sh["wH"], grid) - (r_base["wH"] + omega)) / max(1.0, abs(omega)),
        )
        shift_err = max(inv_err, ws_shift_err, wh_shift_err, wspeed_err)
        assert shift_err < 1.0e-6, (tag_sh, shift_err)
        _record_finite(r_sh["m"], {"invarianceErr": shift_err})

    # 4. Swapped temperatures (Ta <-> Tb): sign flip, pump-to-engine reversal, exact port symmetry
    r_swap = check(
        "auditSwapAB",
        1.5,
        0.01,
        **{**base_kw, "Ta": base_kw["Tb"], "Tb": base_kw["Ta"]},
    )
    assert r_swap["tauF"][0] > 0.0 and r_swap["power"][0] < 0.0
    assert r_swap["Qa_flow"][0] > 0.0 and r_swap["Qb_flow"][0] < 0.0
    assert r_swap["w"][0] > 0.0 and r_swap["w"][-1] < 0.0 and r_swap["power"][-1] > 0.0

    r_swap_full = check(
        "auditSwapFull",
        1.5,
        0.01,
        **{
            **base_kw,
            "Ta": base_kw["Tb"],
            "Tb": base_kw["Ta"],
            "wS0": -base_kw["wS0"],
            "wH0": -base_kw["wH0"],
            "phiS0": -base_kw["phiS0"],
            "phiH0": -base_kw["phiH0"],
        },
    )
    grid = r_base["t"]
    sym_pairs = (
        ("w", "w", -1.0),
        ("j", "j", -1.0),
        ("tauF", "tauF", -1.0),
        ("tauSup", "tauSup", -1.0),
        ("power", "power", 1.0),
        ("Qa_flow", "Qb_flow", 1.0),
        ("Qb_flow", "Qa_flow", 1.0),
        ("Qa", "Qb", 1.0),
        ("Qb", "Qa", 1.0),
        ("Sa", "Sb", 1.0),
        ("Sb", "Sa", 1.0),
        ("Ws", "Ws", 1.0),
        ("Wh", "Wh", 1.0),
    )
    sym_err = max(
        _peak(_align(r_swap_full["t"], r_swap_full[k1], grid) - sgn * r_base[k2])
        / max(1.0, _peak(r_base[k2]))
        for k1, k2, sgn in sym_pairs
    )
    assert sym_err < 1.0e-6, ("auditSwapFull", sym_err)
    _record_finite(r_swap_full["m"], {"symmetryErr": sym_err})

    r_swap_rest = check(
        "auditSwapRest",
        1.5,
        0.01,
        Js=0.8,
        Jh=2.4,
        phiS0=-0.25,
        phiH0=0.4,
        wS0=0.0,
        wH0=0.0,
        Ta=300.0,
        Tb=480.0,
        k=0.05,
    )
    grid_r = r_rest["t"]
    rest_sym_err = max(
        _peak(_align(r_swap_rest["t"], r_swap_rest[k1], grid_r) - sgn * r_rest[k2])
        / max(1.0, _peak(r_rest[k2]))
        for k1, k2, sgn in sym_pairs
    )
    assert rest_sym_err < 1.0e-6, ("auditSwapRest", rest_sym_err)
    _record_finite(r_swap_rest["m"], {"symmetryErr": rest_sym_err})

    # 5. Free reversal across w = 0 with nonzero common velocity and full reversible round-trip
    r_rev = check(
        "auditReversalPumpToEngine",
        2.0,
        0.01,
        Js=0.5,
        Jh=1.5,
        wS0=-1.0,
        wH0=7.0,
        Ta=500.0,
        Tb=300.0,
        k=0.015,
    )
    t_rev = r_rev["t"]
    pre = t_rev < 0.95
    post = t_rev > 1.05
    mid = int(np.argmin(np.abs(t_rev - 1.0)))
    assert abs(t_rev[mid] - 1.0) < 1.0e-12
    assert np.all(r_rev["w"][pre] < 0.0) and np.all(r_rev["power"][pre] < 0.0)
    assert np.all(r_rev["Qa_flow"][pre] < 0.0) and np.all(r_rev["Qb_flow"][pre] > 0.0)
    assert np.all(r_rev["w"][post] > 0.0) and np.all(r_rev["power"][post] > 0.0)
    assert np.all(r_rev["Qa_flow"][post] > 0.0) and np.all(r_rev["Qb_flow"][post] < 0.0)
    assert abs(r_rev["w"][mid]) < 1.0e-7 and abs(r_rev["power"][mid]) < 1.0e-6
    assert abs(r_rev["wS"][mid] - 5.0) < 1.0e-7 and abs(r_rev["wH"][mid] - 5.0) < 1.0e-7
    assert abs(r_rev["tauF"][mid] + 3.0) < 1.0e-11
    assert abs(r_rev["w"][-1] + r_rev["w"][0]) < 1.0e-7
    assert abs(r_rev["Qa"][-1]) < 1.0e-5 and abs(r_rev["Qb"][-1]) < 1.0e-5
    assert abs(r_rev["Ws"][-1] + r_rev["Wh"][-1]) < 1.0e-5
    assert r_rev["Ws"][-1] > 29.9 and r_rev["Wh"][-1] < -29.9

    # 6. Time-varying temperatures crossing Ta(t) = Tb(t) mid-run (torque & power reversal)
    r_tx = check(
        "auditThermalCrossover",
        2.0,
        0.01,
        Js=0.5,
        Jh=1.0,
        wS0=2.0,
        wH0=-1.0,
        Ta=450.0,
        Tb=350.0,
        rA=-60.0,
        rB=40.0,
        k=0.02,
    )
    t_tx = r_tx["t"]
    mid_tx = int(np.argmin(np.abs(t_tx - 1.0)))
    assert abs(t_tx[mid_tx] - 1.0) < 1.0e-12
    assert np.all(r_tx["tauF"][t_tx < 0.95] < 0.0) and np.all(r_tx["tauF"][t_tx > 1.05] > 0.0)
    assert np.all(r_tx["power"][t_tx < 0.95] > 0.0) and np.all(r_tx["power"][t_tx > 1.05] < 0.0)
    assert abs(r_tx["tauF"][mid_tx]) < 1.0e-11 and abs(r_tx["power"][mid_tx]) < 1.0e-11
    assert r_tx["w"][mid_tx] > 5.0 and r_tx["j"][mid_tx] > 0.1

    # 7. Equal speeds and isothermal slip regimes
    r_iso = check(
        "auditEqualSpeedsIso",
        1.5,
        0.01,
        Js=0.9,
        Jh=1.7,
        wS0=7.5,
        wH0=7.5,
        Ta=360.0,
        Tb=360.0,
        k=0.08,
    )
    for key in ("tauF", "tauSup"):
        assert _peak(r_iso[key]) < 1.0e-11, ("auditEqualSpeedsIso", key, _peak(r_iso[key]))
    for key in ("w", "j", "power", "Qa_flow", "Qb_flow", "Qa", "Qb", "Ws", "Wh", "Sa", "Sb"):
        assert _peak(r_iso[key]) < 1.0e-6, ("auditEqualSpeedsIso", key, _peak(r_iso[key]))
    assert r_iso["phiS"][-1] > 11.0 and r_iso["phiH"][-1] > 11.0

    r_eqg = check(
        "auditEqualSpeedsGrad",
        1.0,
        0.01,
        Js=0.6,
        Jh=1.4,
        wS0=5.0,
        wH0=5.0,
        Ta=520.0,
        Tb=320.0,
        k=0.02,
    )
    assert abs(r_eqg["w"][0]) < 1.0e-12 and abs(r_eqg["j"][0]) < 1.0e-12
    assert abs(r_eqg["power"][0]) < 1.0e-12 and abs(r_eqg["Qa_flow"][0]) < 1.0e-12
    assert abs(r_eqg["tauF"][0] + 4.0) < 1.0e-11 and r_eqg["w"][-1] > 9.0

    r_slip = check(
        "auditEqualTempSlip",
        1.5,
        0.01,
        Js=0.8,
        Jh=1.6,
        wS0=5.0,
        wH0=-3.0,
        Ta=350.0,
        Tb=350.0,
        k=0.05,
    )
    for key in ("tauF", "tauSup", "power"):
        assert _peak(r_slip[key]) < 1.0e-11, ("auditEqualTempSlip", key, _peak(r_slip[key]))
    for key in ("Ws", "Wh"):
        assert _peak(r_slip[key]) < 1.0e-6, ("auditEqualTempSlip", key, _peak(r_slip[key]))
    assert _peak(r_slip["wS"] - 5.0) < 1.0e-7 and _peak(r_slip["wH"] + 3.0) < 1.0e-7
    assert _peak(r_slip["Qa_flow"] - 140.0) < 1.0e-5 and _peak(r_slip["Qb_flow"] + 140.0) < 1.0e-5

    # 8. Small-k scaling with relative precision checks on small physical outputs
    r_small = check(
        "auditSmallK",
        2.0,
        0.01,
        Js=0.2,
        Jh=0.5,
        wS0=5.0,
        wH0=-3.0,
        Ta=600.0,
        Tb=300.0,
        k=1.0e-6,
    )
    ref_small = _exact(r_small["t"], r_small["p"])
    small_constit_rel = max(
        _peak(r_small["tauF"] - ref_small["tau_flange"]) / _peak(ref_small["tau_flange"]),
        _peak(r_small["tauSup"] - ref_small["tau_support"]) / _peak(ref_small["tau_support"]),
        _peak(r_small["j"] - r_small["p"]["k"] * r_small["w"]) / _peak(ref_small["j"]),
        _peak(r_small["Qa_flow"] - r_small["Ta"] * r_small["j"]) / _peak(ref_small["Qa_flow"]),
        _peak(r_small["Qb_flow"] + r_small["Tb"] * r_small["j"]) / _peak(ref_small["Qb_flow"]),
        _peak(r_small["power"] + r_small["tauF"] * r_small["w"]) / _peak(ref_small["power"]),
    )
    small_traj_rel = max(
        _peak(r_small[k1] - ref_small[k2]) / _peak(ref_small[k2])
        for k1, k2 in (("j", "j"), ("Qa_flow", "Qa_flow"), ("Qb_flow", "Qb_flow"), ("power", "power"))
    )
    dwS_ref = ref_small["wS"][-1] - 5.0
    dwH_ref = ref_small["wH"][-1] + 3.0
    small_dyn_rel = max(
        abs((r_small["wS"][-1] - 5.0) - dwS_ref) / abs(dwS_ref),
        abs((r_small["wH"][-1] + 3.0) - dwH_ref) / abs(dwH_ref),
        abs(r_small["Qa"][-1] - ref_small["Qa"][-1]) / abs(ref_small["Qa"][-1]),
        abs(r_small["Qb"][-1] - ref_small["Qb"][-1]) / abs(ref_small["Qb"][-1]),
        abs(r_small["Ws"][-1] - ref_small["Ws"][-1]) / abs(ref_small["Ws"][-1]),
        abs(r_small["Wh"][-1] - ref_small["Wh"][-1]) / abs(ref_small["Wh"][-1]),
    )
    assert small_constit_rel < 1.0e-11 and small_traj_rel < 1.0e-7 and small_dyn_rel < 1.0e-4, (
        small_constit_rel,
        small_traj_rel,
        small_dyn_rel,
    )
    _record_finite(
        r_small["m"],
        {
            "smallConstitRelErr": small_constit_rel,
            "smallTrajRelErr": small_traj_rel,
            "smallDynRelErr": small_dyn_rel,
        },
    )

    # 9. External-torque regimes: static stall, steady Carnot heat pump, asymmetric load reversal
    r_stall = check(
        "auditSteadyStall",
        1.0,
        0.01,
        Js=0.8,
        Jh=1.2,
        wS0=0.0,
        wH0=0.0,
        Ta=500.0,
        Tb=300.0,
        k=0.05,
        tauS=-10.0,
        tauH=10.0,
    )
    assert _peak(r_stall["wS"]) < 1.0e-7 and _peak(r_stall["wH"]) < 1.0e-7
    assert _peak(r_stall["tauF"] + 10.0) < 1.0e-11 and _peak(r_stall["tauSup"] - 10.0) < 1.0e-11
    assert _peak(r_stall["Qa"]) < 1.0e-5 and _peak(r_stall["Qb"]) < 1.0e-5

    r_pump = check(
        "auditSteadyPump",
        1.5,
        0.01,
        Js=0.6,
        Jh=1.4,
        wS0=-2.0,
        wH0=3.0,
        Ta=450.0,
        Tb=300.0,
        k=0.04,
        tauS=-6.0,
        tauH=6.0,
    )
    assert _peak(r_pump["wS"] + 2.0) < 1.0e-7 and _peak(r_pump["wH"] - 3.0) < 1.0e-7
    assert _peak(r_pump["power"] + 30.0) < 1.0e-6
    assert _peak(r_pump["Qa_flow"] / r_pump["power"] - 450.0 / 150.0) < 1.0e-11
    assert _peak(-r_pump["Qb_flow"] / r_pump["power"] - 300.0 / 150.0) < 1.0e-11

    r_asym = check(
        "auditAsymTorque",
        1.5,
        0.01,
        Js=0.7,
        Jh=1.3,
        wS0=1.0,
        wH0=-2.0,
        Ta=480.0,
        Tb=330.0,
        k=0.03,
        tauS=-8.0,
        tauH=2.0,
    )
    assert r_asym["w"][0] > 0.0 and r_asym["w"][-1] < -1.5
    assert r_asym["power"][0] > 0.0 and r_asym["power"][-1] < 0.0

    json.dumps(summary, allow_nan=False)
    return summary
