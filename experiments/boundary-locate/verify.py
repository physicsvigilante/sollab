"""Three-domain boundary location and formula-conformance checks using native_run.locate.

Demonstrates domain-agnostic scalar bisection on:
  (a) Arm-cart friction endpoint (simulation outcome + 5-point formula conformance across mu_s);
  (b) DC-motor incline hoist stall mass (simulation outcome);
  (c) Coupled EM oscillator linear oscillatory instability threshold (Hopf-type spectral
      crossing under idealized active R < 0) R*(B) = -(B*ell)^2 / c_m
      (spectral criterion via operating_point/spectrum with declared neutral cal.T,
       zero time simulation, + 5-point formula conformance across B).

Run from the repo root (optional scratch dir argument):
  python experiments/boundary-locate/verify.py [scratch_dir]
"""
import sys
import tempfile
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models, is_stable, is_unstable, locate, spectral_point
from sollab_analysis import open_model

ARMCART_MSG = "Sticking refused: inspect N, forwardReserve and reverseReserve"


def check_armcart_endpoints(out):
    print("\n=== (a) Arm-cart friction endpoint: simulation outcome + formula conformance ===")
    sim = build_models(
        "ArmCart", [REPO / "experiments/investigation-armcart/ArmCart.mo"],
        out=out / "armcart", stop=1.0, intervals=50, tol=1e-9,
    )
    counter = [0]

    def probe(mu_s, force):
        counter[0] += 1
        r = sim.run(f"ac_{counter[0]}", params={"mu_s": mu_s, "F": force}, allow_fail=True)
        assert r.returncode == 0 and "simulation finished successfully" in r.log, r.log
        return r

    # Formula conformance across 5 values of mu_s < 4/3: F_min(mu_s) = -40*mu_s / (4 - 3*mu_s)
    tol = 1e-4
    for mu_s in (0.2, 0.4, 0.6, 0.8, 1.0):
        expected = -40.0 * mu_s / (4.0 - 3.0 * mu_s)
        low_init = min(expected - 5.0, 2.0 * expected)
        loc = locate(
            lambda f, m=mu_s: probe(m, f),
            low_init, 0.0,
            expect_low=lambda r: r.stop_reason == ARMCART_MSG,
            expect_high=lambda r: r.stop_reason is None,
            tol=tol,
        )
        assert loc.width <= tol and loc.low <= expected <= loc.high
        err = abs(loc.midpoint - expected)
        print(f"  [PASS] mu_s={mu_s:.1f}: bracket=[{loc.low:.6f}, {loc.high:.6f}] N "
              f"(exact {expected:.6f} N, |mid-exact|={err:.2e} N, runs={loc.runs})")


def check_dcmotor_stall(out):
    print("\n=== (b) DC-motor incline hoist stall mass: simulation outcome ===")
    sim = build_models(
        "DCMotorInclineHoist", [REPO / "experiments/multidomain/DCMotorInclineHoist.mo"],
        out=out / "hoist", stop=6.0, intervals=600, tol=1e-11,
    )
    Va, Ra, ke, G_tot, g = 24.0, 1.2, 0.4, 50.0, 9.81
    m_stall_exact = (ke * (Va / Ra) * G_tot) / (g * 0.5)
    counter = [0]

    def probe(m_load):
        counter[0] += 1
        return sim.run(f"m_{counter[0]}", params={"m_load": m_load, "v0": 0.0, "i0": 0.0})

    tol = 1e-3
    loc = locate(
        probe, 20.0, 140.0,
        expect_low=lambda r: float(r.read("rail.v")[-1]) > 0.0,
        expect_high=lambda r: float(r.read("rail.v")[-1]) < 0.0,
        tol=tol,
    )
    assert loc.width <= tol and loc.low <= m_stall_exact <= loc.high
    err = abs(loc.midpoint - m_stall_exact)
    print(f"  [PASS] m_stall: bracket=[{loc.low:.6f}, {loc.high:.6f}] kg "
          f"(exact {m_stall_exact:.6f} kg, |mid-exact|={err:.2e} kg, runs={loc.runs})")


def check_spectral_hopf_onset(out):
    print("\n=== (c) Coupled EM oscillator linear oscillatory instability threshold (Hopf-type spectral crossing) ===")
    # At resonance w_m = w_e = w = 4 rad/s (m=1, k_s=16, L_c=0.25, C=0.25, ell=1),
    # with mechanical damping c_m = 2.0 (gamma_m = 2.0 s^-1) and kappa = (B*ell)^2/(m*L_c) = 4*B^2:
    # For kappa < gamma_m^2 = 4.0 (B < 1.0 T), Routh-Hurwitz gives Hopf onset at
    # gamma_e* = -kappa/gamma_m  =>  R*(B) = -L_c * kappa / gamma_m = -(B*ell)^2 / c_m,
    # with crossing eigenvalues lambda = +/- i*w = +/- 4i.
    m, k_s, ell, L_c, C, c_m = 1.0, 16.0, 1.0, 0.25, 0.25, 2.0
    w = np.sqrt(k_s / m)
    gamma_m = c_m / m
    tol = 1e-6

    with open_model("CoupledEMOscillator", [REPO / "experiments/multidomain/CoupledEMOscillator.mo"], out / "omc") as model:
        for B_val in (0.2, 0.4, 0.6, 0.8, 0.9):
            kappa = (B_val * ell) ** 2 / (m * L_c)
            assert kappa < gamma_m**2, f"Expected Hopf regime kappa < gamma_m^2 at B={B_val}"
            r_exact = -L_c * kappa / gamma_m
            assert_allclose(r_exact, -(B_val * ell) ** 2 / c_m, rtol=0, atol=1e-15)

            loc = locate(
                lambda r_val, b=B_val: spectral_point(
                    model, {"B": b, "c_m": c_m, "R": r_val, "x0": 0.0, "v0": 0.0, "vc0": 0.0, "i0": 0.0},
                    neutral=("cal.T",), neutral_count=1,
                ),
                -0.6, 0.2,
                expect_low=is_unstable(),
                expect_high=is_stable(),
                tol=tol,
            )
            assert loc.width <= tol and loc.low <= r_exact <= loc.high
            # Verify crossing eigenvalue pair sits at +/- i*w
            near_imag = [z for z in loc.high_result.spectrum.values if abs(z) > 1e-8 and abs(z.real) < 1e-3]
            assert len(near_imag) == 2
            assert_allclose(sorted(abs(z.imag) for z in near_imag), [w, w], rtol=0, atol=1e-4)
            err = abs(loc.midpoint - r_exact)
            print(f"  [PASS] B={B_val:.1f} T (kappa={kappa:.2f}): bracket=[{loc.low:.7f}, {loc.high:.7f}] Ohm "
                  f"(exact {r_exact:.7f} Ohm, |mid-exact|={err:.2e}, w_hopf={abs(near_imag[0].imag):.6f}, runs={loc.runs})")


if __name__ == "__main__":
    scratch = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="boundary-locate-"))
    scratch.mkdir(parents=True, exist_ok=True)
    check_armcart_endpoints(scratch)
    check_dcmotor_stall(scratch)
    check_spectral_hopf_onset(scratch)
    print("\nALL THREE-DOMAIN BOUNDARY LOCATION & FORMULA CONFORMANCE CHECKS PASSED!")
