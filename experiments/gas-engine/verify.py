"""Verification suite for GasEngine: slider-crank gas heat engine with flywheel.

Covers:
1. Closed-form slider-crank kinematics (position, velocity, open assembly branch)
   and warm top-level (theta0, omega0) seeding overrides across all four quadrants.
2. Periodic steady-state cycling: per-cycle W_load, W_pV, Q_in, Q_out, thermal
   efficiency eta vs Carnot bound (1 - T_c/T_h) and ideal unregenerated Stirling
   cycle estimate.
3. Multi-domain energy_ledger closure across PlanarMechanics, Rotational,
   IdealGasCylinder (U + p_amb*V), Convection, and FixedTemperature baths.
4. Local Second-Law entropy checks (continuous + per-cycle + negative control).
"""
from pathlib import Path
import sys
import tempfile

import numpy as np
from numpy.testing import assert_allclose

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))

from native_run import build_models
from sollab_analysis import energy_ledger, export_energy_instance, open_model

R_CRANK = 0.05
L_ROD = 0.20
N_MOL = 0.08
R_GAS = 8.314462618
GAMMA = 5.0 / 3.0
C_V = R_GAS / (GAMMA - 1.0)
A_PISTON = 0.01
V_MIN = 0.001
V_MAX = V_MIN + 2.0 * A_PISTON * R_CRANK
T_H = 600.0
T_C = 300.0

EXPECTED_AUDIT = (
    "GasEngine Equation: hotConv.Gc = 0.5*G_max*(1.0 - tanh(k_gate*sin(crank.phi)));\n"
    "coldConv.Gc = 0.5*G_max*(1.0 + tanh(k_gate*sin(crank.phi)));\n"
    'assert(rail.s > r_crank*cos(crank.phi), "Slider-crank left the open assembly branch");',
)


def x_open(theta):
    return R_CRANK * np.cos(theta) + np.sqrt(L_ROD**2 - (R_CRANK * np.sin(theta)) ** 2)


def xdot_open(theta, omega):
    root = np.sqrt(L_ROD**2 - (R_CRANK * np.sin(theta)) ** 2)
    return -R_CRANK * omega * np.sin(theta) * (1.0 + R_CRANK * np.cos(theta) / root)


def _cumtrapz(y, x):
    out = np.zeros_like(x, dtype=float)
    out[1:] = np.cumsum(0.5 * (y[:-1] + y[1:]) * np.diff(x))
    return out


def _interp_at_angle(phi, arr, target):
    idx = int(np.searchsorted(phi, target))
    assert 0 < idx < len(phi), f"Target angle {target} outside [{phi[0]}, {phi[-1]}]"
    frac = (target - phi[idx - 1]) / (phi[idx] - phi[idx - 1])
    return float(arr[idx - 1] + frac * (arr[idx] - arr[idx - 1]))


def _cycle_metrics(t, phi, p, V, T, Qh_cum, Qc_cum, Wload_cum, WpV_cum, th1, th2):
    t1 = _interp_at_angle(phi, t, th1)
    t2 = _interp_at_angle(phi, t, th2)
    T_cyc = t2 - t1
    Q_in = _interp_at_angle(phi, Qh_cum, th2) - _interp_at_angle(phi, Qh_cum, th1)
    Q_out = _interp_at_angle(phi, Qc_cum, th2) - _interp_at_angle(phi, Qc_cum, th1)
    W_load = _interp_at_angle(phi, Wload_cum, th2) - _interp_at_angle(phi, Wload_cum, th1)
    W_pV = _interp_at_angle(phi, WpV_cum, th2) - _interp_at_angle(phi, WpV_cum, th1)
    T1 = _interp_at_angle(phi, T, th1)
    T2 = _interp_at_angle(phi, T, th2)
    V1 = _interp_at_angle(phi, V, th1)
    V2 = _interp_at_angle(phi, V, th2)
    return dict(
        T_cyc=T_cyc,
        w_bar=2.0 * np.pi / T_cyc,
        W_load=W_load,
        W_pV=W_pV,
        Q_in=Q_in,
        Q_out=Q_out,
        Q_net=Q_in - Q_out,
        eta=W_load / Q_in,
        S_gen_cyc=Q_out / T_C - Q_in / T_H,
        dT=abs(T2 - T1),
        dV=abs(V2 - V1),
    )


def main(out: Path) -> None:
    mo = REPO / "experiments" / "gas-engine" / "GasEngine.mo"

    with open_model("GasEngine", [mo], out / "audit") as model:
        inst = export_energy_instance(model, "GasEngine", out / "GasEngine.instance.json")

    print("=== 1. Nominal Run: Kinematics, Open Branch, and Multi-Domain Energy Ledger ===")
    sim = build_models("GasEngine", [mo], out=out / "sim", stop=20.0, intervals=60000, tol=1e-10)
    r = sim.run("nominal")
    t = r.time
    phi = r.read("crank.phi")
    w = r.read("crank.w")
    s = r.read("rail.s")
    v = r.read("rail.v")
    T = r.read("gas.T")
    V = r.read("gas.V")
    p = r.read("gas.p")

    s_err = float(np.max(np.abs(s - x_open(phi))))
    v_err = float(np.max(np.abs(v - xdot_open(phi, w))))
    assert s_err < 1e-12, f"Slider position error {s_err}"
    assert v_err < 1e-10, f"Slider velocity error {v_err}"
    assert np.all(s > R_CRANK * np.cos(phi) + 0.1), "Slider left open assembly branch"
    assert np.all(w > 0.0), f"Crank stalled/reversed: min(w)={np.min(w)}"
    print(f"  [PASS] Kinematics: max|s - x_open(theta)|={s_err:.2e} m, max|v - xdot_open|={v_err:.2e} m/s")

    led = energy_ledger(r.mat, inst, energy_tol=1e-2, rope_power_tol=0, audited_equations=EXPECTED_AUDIT)
    max_res = float(np.max(np.abs(led.residual)))
    Qh_dot = -r.read("hotBath.port.Q_flow")
    Qc_dot_out = r.read("coldBath.port.Q_flow")
    Pload = r.read("load.lossPower")
    Qh_cum = _cumtrapz(Qh_dot, t)
    Qc_out_cum = _cumtrapz(Qc_dot_out, t)
    Wload_cum = _cumtrapz(Pload, t)
    WpV_cum = np.concatenate(([0.0], np.cumsum(0.5 * (p[:-1] + p[1:]) * np.diff(V))))
    rel_res = max_res / float(Qh_cum[-1])
    assert rel_res < 1e-6, f"Relative ledger residual too large: {rel_res}"
    print(
        f"  [PASS] Multi-domain energy_ledger: max|res|={max_res:.3e} J over Q_in_tot={Qh_cum[-1]:.1f} J "
        f"(rel={rel_res:.2e}, {len(EXPECTED_AUDIT)} audited equation block)"
    )

    print("\n=== 2. Periodic Steady-State Cycle: Work, Heat, Efficiency vs Carnot & Ideal Cycle ===")
    revs = (phi - phi[0]) / (2.0 * np.pi)
    k_end = int(np.floor(revs[-1]))
    assert k_end >= 40, f"Expected >= 40 cycles, got {k_end}"
    c_prev = _cycle_metrics(
        t, phi, p, V, T, Qh_cum, Qc_out_cum, Wload_cum, WpV_cum,
        phi[0] + 2.0 * np.pi * (k_end - 2), phi[0] + 2.0 * np.pi * (k_end - 1),
    )
    c_last = _cycle_metrics(
        t, phi, p, V, T, Qh_cum, Qc_out_cum, Wload_cum, WpV_cum,
        phi[0] + 2.0 * np.pi * (k_end - 1), phi[0] + 2.0 * np.pi * k_end,
    )

    # Periodic repeatability between final two cycles
    for key in ("T_cyc", "w_bar", "W_load", "W_pV", "Q_in", "Q_out", "eta"):
        assert_allclose(c_last[key], c_prev[key], rtol=1e-4, atol=0, err_msg=f"Not periodic in {key}")
    assert c_last["dT"] < 1e-2 and c_last["dV"] < 1e-7, f"Cycle endpoints drifted: dT={c_last['dT']}, dV={c_last['dV']}"

    # Three-way First-Law work consistency per cycle
    assert_allclose(c_last["W_load"], c_last["W_pV"], rtol=1e-3, atol=0)
    assert_allclose(c_last["W_load"], c_last["Q_net"], rtol=1e-3, atol=0)

    # Thermodynamic efficiency bounds: Carnot and ideal unregenerated isothermal-isochoric Stirling
    r_V = V_MAX / V_MIN
    eta_carnot = 1.0 - T_C / T_H
    W_ideal = N_MOL * R_GAS * (T_H - T_C) * np.log(r_V)
    Q_in_ideal = N_MOL * C_V * (T_H - T_C) + N_MOL * R_GAS * T_H * np.log(r_V)
    eta_ideal = W_ideal / Q_in_ideal
    assert 0.0 < c_last["eta"] < eta_ideal < eta_carnot
    assert 0.0 < c_last["W_load"] < W_ideal
    print(
        f"  [PASS] Steady cycle #{k_end - 1}: T_cyc={c_last['T_cyc']:.5f} s, w_bar={c_last['w_bar']:.4f} rad/s "
        f"(dT_cyc={c_last['dT']:.2e} K)"
    )
    print(
        f"  [PASS] Per-cycle work: W_load={c_last['W_load']:.4f} J, W_pV={c_last['W_pV']:.4f} J, "
        f"Q_in-Q_out={c_last['Q_net']:.4f} J (Q_in={c_last['Q_in']:.4f} J, Q_out={c_last['Q_out']:.4f} J)"
    )
    print(
        f"  [PASS] Efficiency hierarchy: eta={c_last['eta']:.5f} < eta_ideal(unregen Stirling)={eta_ideal:.5f} "
        f"< eta_Carnot={eta_carnot:.5f} (W_ideal={W_ideal:.2f} J)"
    )

    print("\n=== 3. Local Second-Law Entropy Check (Continuous + Per-Cycle + Negative Control) ===")
    dS_gas = N_MOL * C_V * np.log(T / T[0]) + N_MOL * R_GAS * np.log(V / V[0])
    # Heat entering gas from hot bath is +Qh_cum; heat entering gas from cold bath is -Qc_out_cum
    S_gen = dS_gas - Qh_cum / T_H + Qc_out_cum / T_C
    assert float(np.min(S_gen)) >= -1e-6, f"Second law violated: min S_gen={np.min(S_gen)}"
    assert np.all(np.diff(S_gen) >= -1e-5), f"Non-monotone S_gen: min step={np.min(np.diff(S_gen))}"
    S_gen_cyc_from_traj = (
        _interp_at_angle(phi, S_gen, phi[0] + 2.0 * np.pi * k_end)
        - _interp_at_angle(phi, S_gen, phi[0] + 2.0 * np.pi * (k_end - 1))
    )
    assert c_last["S_gen_cyc"] > 0.1
    assert_allclose(S_gen_cyc_from_traj, c_last["S_gen_cyc"], rtol=1e-3, atol=0)
    # Negative control: swapped bath temperatures violates Clausius inequality
    S_gen_swapped = c_last["Q_out"] / T_H - c_last["Q_in"] / T_C
    assert S_gen_swapped < -0.5, f"Expected negative control violation, got {S_gen_swapped}"
    print(
        f"  [PASS] Continuous S_gen: end={S_gen[-1]:.4f} J/K, min={np.min(S_gen):.2e}, "
        f"per-cycle={c_last['S_gen_cyc']:.5f} J/K (traj diff={abs(S_gen_cyc_from_traj - c_last['S_gen_cyc']):.2e})"
    )
    print(f"  [PASS] Second-law negative control (swapped bath T): S_gen_swapped={S_gen_swapped:.5f} J/K < 0")

    print("\n=== 4. Top-Level (theta0, omega0) Seeding Hook (Warm Overrides Across Quadrants) ===")
    seeds = [
        ("q1", np.pi / 6.0, 12.0),
        ("q2", 2.0 * np.pi / 3.0, 9.0),
        ("tdc", np.pi, 10.0),
        ("q4", -np.pi / 3.0, 11.0),
    ]
    for label, th0, w0 in seeds:
        rs = sim.run(f"seed_{label}", params={"theta0": th0, "omega0": w0})
        ph = rs.read("crank.phi")
        ww = rs.read("crank.w")
        ss = rs.read("rail.s")
        assert_allclose([ph[0], ww[0], ss[0]], [th0, w0, x_open(th0)], rtol=0, atol=1e-12)
        err = float(np.max(np.abs(ss - x_open(ph))))
        assert err < 1e-12 and np.all(ww > 0.0) and (ph[-1] - ph[0]) > 4.0 * np.pi
        print(
            f"  [PASS] Seed {label} (theta0={th0:+.4f}, omega0={w0:5.1f}): "
            f"s(0)={ss[0]:.6f} m, max|s-x_open|={err:.2e} m, revs={(ph[-1]-ph[0])/(2*np.pi):.2f}"
        )


if __name__ == "__main__":
    scratch = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="gas-engine-"))
    scratch.mkdir(parents=True, exist_ok=True)
    main(scratch)
    print("\nALL GAS-ENGINE KINEMATICS, THERMODYNAMICS, LEDGER, AND SECOND-LAW CHECKS PASSED!")
