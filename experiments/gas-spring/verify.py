"""Ruchardt thermal-mechanical oscillator (GasSpring) spectral and time-domain verification.

Verifies:
  1. Closed-form cubic characteristic polynomial lambda^3 + (1/tau)*lambda^2 + w_ad^2*lambda + w_iso^2/tau = 0
     against native spectral_point eigenvalues at 7 values of G (rel err <= 1e-8);
  2. Adiabatic (G -> 0) and isothermal (G -> inf) limits recovering gamma = (w_ad/w_iso)^2
     for gamma = 5/3 and 7/5;
  3. Thermal-relaxation damping maximum G* = n*C_v*w_iso*gamma^(3/4), zeta_max = (sqrt(gamma) - 1)/2:
     found both from the cubic / closed form AND independently via native_run.locate on
     finite-difference d(zeta)/dG of spectral_point;
  4. Time-domain release: energy_ledger closure (kinetic + gravity + gas U+p_amb*V - bath work),
     plus local Second-Law entropy generation S_gen = dS_gas - Q_bath/T0 >= 0 and a sign-flipped
     heat-path negative control that violates S_gen >= 0.

Run from the repo root (optional scratch dir argument):
  python experiments/gas-spring/verify.py [scratch_dir]
"""
import sys
import tempfile
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models, locate, spectral_point
from sollab_analysis import energy_ledger, export_energy_instance, open_model

M, G_ACC, N_MOL, R_GAS, A, T0, P_AMB = 2.0, 9.81, 0.05, 8.314462618, 0.002, 300.0, 101325.0
P0 = P_AMB + M * G_ACC / A
V0 = N_MOL * R_GAS * T0 / P0
W_ISO = np.sqrt(P0 * A**2 / (M * V0))


def cubic_roots(G_val: float, gamma: float) -> np.ndarray:
    """Roots of lambda^3 + (1/tau)*lambda^2 + w_ad^2*lambda + w_iso^2/tau = 0."""
    cv = R_GAS / (gamma - 1.0)
    inv_tau = G_val / (N_MOL * cv)
    w_ad2 = gamma * W_ISO**2
    return np.roots([1.0, inv_tau, w_ad2, W_ISO**2 * inv_tau])


def osc_damping_ratio(values: np.ndarray) -> float:
    """Damping ratio zeta = -Re(lambda)/|lambda| of the complex oscillatory pair."""
    osc = [z for z in values if abs(z.imag) > 1e-6]
    assert len(osc) == 2, f"Expected 1 complex conjugate pair, got {values}"
    lam = osc[0]
    return float(-lam.real / abs(lam))


def sort_eigs(values: np.ndarray) -> np.ndarray:
    return np.array(sorted(values, key=lambda z: (round(z.real, 5), round(z.imag, 5))))


def main(out: Path):
    mo = HERE / "GasSpring.mo"

    with open_model("GasSpring", [mo], out / "omc") as model:
        inst = export_energy_instance(model, "GasSpring", out / "GasSpring.instance.json")

        print("=== 1. Cubic Characteristic Polynomial vs Native spectral_point (7 values of G) ===")
        gamma = 5.0 / 3.0
        cv = R_GAS / (gamma - 1.0)
        G_star_exact = N_MOL * cv * W_ISO * (gamma ** 0.75)
        zeta_max_exact = 0.5 * (np.sqrt(gamma) - 1.0)
        G_grid = [1e-3, 0.1 * G_star_exact, 0.5 * G_star_exact, G_star_exact,
                  2.0 * G_star_exact, 10.0 * G_star_exact, 1e4]
        for G_val in G_grid:
            pt = spectral_point(model, {"G": G_val, "gamma": gamma, "x0": 0.0, "v0": 0.0},
                                must_be_zero=("guide.s", "guide.v", "guide.a"))
            num = sort_eigs(pt.spectrum.values)
            ana = sort_eigs(cubic_roots(G_val, gamma))
            rel_err = float(np.max(np.abs(num - ana)) / np.max(np.abs(ana)))
            assert rel_err < 1e-8, f"Eigenvalue mismatch at G={G_val}: rel_err={rel_err}"
            z_osc = max(num, key=lambda z: abs(z.imag))
            print(f"  [PASS] G={G_val:10.4f} W/K: w_d={abs(z_osc.imag):8.5f} rad/s, zeta={osc_damping_ratio(num):.6f}, rel_err={rel_err:.2e}")

        print("\n=== 2. Adiabatic (G->0) & Isothermal (G->inf) Limits: Ruchardt gamma = (w_ad/w_iso)^2 ===")
        for label, g_val in (("monatomic", 5.0 / 3.0), ("diatomic", 7.0 / 5.0)):
            pt_ad = spectral_point(model, {"G": 1e-8, "gamma": g_val, "x0": 0.0, "v0": 0.0})
            pt_iso = spectral_point(model, {"G": 1e8, "gamma": g_val, "x0": 0.0, "v0": 0.0})
            w_ad = max(abs(z.imag) for z in pt_ad.spectrum.values)
            w_iso = max(abs(z.imag) for z in pt_iso.spectrum.values)
            gamma_rec = (w_ad / w_iso) ** 2
            assert_allclose(w_ad, np.sqrt(g_val) * W_ISO, rtol=1e-8, atol=0)
            assert_allclose(w_iso, W_ISO, rtol=1e-8, atol=0)
            assert_allclose(gamma_rec, g_val, rtol=1e-8, atol=0)
            print(f"  [PASS] {label} (gamma={g_val:.6f}): w_ad={w_ad:.6f}, w_iso={w_iso:.6f} rad/s => (w_ad/w_iso)^2={gamma_rec:.9f}")

        print("\n=== 3. Damping Peak G*: Analytic/Cubic vs Independent native_run.locate on d(zeta)/dG ===")
        # Independent cubic numerical optimization
        opt = minimize_scalar(lambda g: -osc_damping_ratio(cubic_roots(g, gamma)),
                              bounds=(0.1 * G_star_exact, 10.0 * G_star_exact), method="bounded",
                              options={"xatol": 1e-11})
        G_cubic = float(opt.x)
        zeta_cubic = float(-opt.fun)
        assert_allclose(G_cubic, G_star_exact, rtol=1e-7, atol=0)
        assert_allclose(zeta_cubic, zeta_max_exact, rtol=1e-10, atol=0)

        # Independent native_run.locate bisecting sign of finite-difference d(zeta)/dG from spectral_point
        def dzeta_dG(G_val: float):
            h = 1e-4 * G_val
            p_lo = spectral_point(model, {"G": G_val - h, "gamma": gamma, "x0": 0.0, "v0": 0.0})
            p_hi = spectral_point(model, {"G": G_val + h, "gamma": gamma, "x0": 0.0, "v0": 0.0})
            return (osc_damping_ratio(p_hi.spectrum.values) - osc_damping_ratio(p_lo.spectrum.values)) / (2.0 * h)

        loc = locate(
            dzeta_dG, 0.2 * G_star_exact, 5.0 * G_star_exact,
            expect_low=lambda slope: slope > 0.0,
            expect_high=lambda slope: slope < 0.0,
            tol=1e-4,
        )
        G_loc = loc.midpoint
        pt_peak = spectral_point(model, {"G": G_loc, "gamma": gamma, "x0": 0.0, "v0": 0.0})
        zeta_loc = osc_damping_ratio(pt_peak.spectrum.values)
        w_n_peak = abs([z for z in pt_peak.spectrum.values if abs(z.imag) > 1e-6][0])
        tau_peak = N_MOL * cv / G_loc
        gap = abs(G_loc - G_star_exact)
        assert loc.width <= 1e-4 and gap < 1e-4
        assert_allclose(zeta_loc, zeta_max_exact, rtol=0, atol=1e-8)
        assert_allclose(w_n_peak * tau_peak, 1.0 / np.sqrt(gamma), rtol=1e-4, atol=0)
        print(f"  [PASS] Analytic/cubic: G*={G_star_exact:.6f} W/K, zeta_max={zeta_max_exact:.9f}")
        print(f"  [PASS] native_run.locate: bracket=[{loc.low:.6f}, {loc.high:.6f}] W/K (mid={G_loc:.6f}, |diff|={gap:.2e} W/K, runs={loc.runs}, zeta={zeta_loc:.9f})")
        print(f"  [PASS] Relaxation peak: w_n*tau = {w_n_peak*tau_peak:.6f} (exact gamma^(-1/2) = {1/np.sqrt(gamma):.6f} ~ O(1))")

    print("\n=== 4. Time-Domain Release: Energy Ledger + Local Second-Law Check + Negative Control ===")
    sim = build_models("GasSpring", [mo], out=out / "sim", stop=4.0, intervals=20000, tol=1e-11)
    r = sim.run("release", params={"G": G_star_exact, "gamma": gamma, "x0": 0.08, "v0": 0.0})
    led = energy_ledger(r.mat, inst, energy_tol=1e-5, rope_power_tol=0)

    # Local Second-Law check (not in ledger): S_gen(t) = dS_gas(t) - Q_bath(t)/T0 >= 0
    T_arr, V_arr = r.read("gas.T"), r.read("gas.V")
    Q_bath = led.work  # cumulative heat entering system from FixedTemperature bath (-bath.port.Q_flow)
    dS_gas = N_MOL * cv * np.log(T_arr / T_arr[0]) + N_MOL * R_GAS * np.log(V_arr / V_arr[0])
    S_gen = dS_gas - Q_bath / T0
    assert float(np.min(S_gen)) >= -1e-9, f"Second law violated: min S_gen={np.min(S_gen)}"
    assert float(S_gen[-1]) > 1e-4, f"Expected strictly positive entropy generation, got {S_gen[-1]}"
    assert np.all(np.diff(S_gen) >= -1e-8), "Expected monotone non-decreasing S_gen"
    print(f"  [PASS] Time-domain energy_ledger: max|res|={np.max(np.abs(led.residual)):.2e} J (0 audited eqs)")
    print(f"  [PASS] Second law (positive): S_gen(end)={S_gen[-1]:.6e} J/K > 0, min(S_gen)={np.min(S_gen):.2e}, Q_bath(end)={Q_bath[-1]:.5f} J")

    # Negative control: sign-flipped heat path (Q_bath -> -Q_bath) violates S_gen >= 0
    S_gen_flipped = dS_gas - (-Q_bath) / T0
    assert float(S_gen_flipped[-1]) < -1e-4, f"Expected sign-flipped heat path to violate S_gen >= 0, got {S_gen_flipped[-1]}"
    print(f"  [PASS] Second law negative control (flipped heat sign): S_gen_flipped(end)={S_gen_flipped[-1]:.6e} J/K < 0 (violation detected)")


if __name__ == "__main__":
    scratch = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="gas-spring-"))
    scratch.mkdir(parents=True, exist_ok=True)
    main(scratch)
    print("\nALL RUCHARDT GAS-SPRING SPECTRAL, TIME-DOMAIN, AND SECOND-LAW CHECKS PASSED!")
