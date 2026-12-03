"""Buoyancy qualification suite for Sollab.Fluids.SubmergedBody1D.

Verifies against sim_fl exact rational benchmarks:
  1. Wide-reservoir flotation equilibrium & harmonic heave (omega^2 = rho_f*g*A/m = 200/3);
  2. Finite-tank heave matching sim_fl Gate 2A System 2A (A_tank=0.20, z_eq=19/50=0.38 m,
     omega^2 = 500/6, z(t) = 0.38 + 0.04*cos(omega*t));
  3. Three-regime clamped immersion [0, h] crossing both full submersion and air emergence
     with C1 potential energy closure in energy_ledger;
  4. Accelerated container under e = (-a_x, -g - a_z): vertical elevator frequency shift
     (a_z = 2.5 => g_eff = 12.5, invariant draft 3/20, omega^2 = 500/6) and 3-4-5 oblique
     tethered submerged benchmark (a_x = 7.5, g = 10 => g_eff = 12.5, T = 100 N, tan(alpha) = 3/4);
  5. Overhead MSL Spring flange composition + energy_ledger closure;
  6. Fail-closed floor penetration guard, emergence guard, and ledger negative control
     (zeroing body.draft rejects closure).

Run from the repo root (optional scratch dir argument):
  python experiments/buoyancy/verify.py [scratch_dir]
"""
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.io import loadmat, savemat

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models
from sollab_analysis import energy_ledger, export_energy_instance, open_model, operating_point, spectrum


def _zero_channel(src: Path, dst: Path, var_name: str):
    raw = loadmat(src, chars_as_strings=False)
    names = ["".join(c).strip() for c in raw["name"].T]
    idx = names.index(var_name)
    tbl = int(raw["dataInfo"][0, idx])
    m = loadmat(src, chars_as_strings=True)
    key = f"data_{tbl}"
    zero_row = np.zeros((1, m[key].shape[1]), dtype=m[key].dtype)
    m[key] = np.vstack([m[key], zero_row])
    m["dataInfo"][1, idx] = m[key].shape[0]
    savemat(dst, {k: m[k] for k in ("Aclass", "name", "dataInfo", "data_1", "data_2")}, format="4")


def main(out: Path):
    mo = HERE / "BuoyancyCases.mo"

    print("\n=== 1. Wide-reservoir flotation equilibrium & heave (omega^2 = rho_f*g*A/m) ===")
    # Exact rationals: rho_f=1000, g=10, A=1/25, m=6 => draft_eq = 3/20 = 0.15 m,
    # z_eq = 1/2 - 3/20 = 7/20 = 0.35 m, omega^2 = 1000*10*(1/25)/6 = 200/3.
    draft_eq = Fraction(6, 1000) / Fraction(1, 25)
    z_eq_wide = Fraction(1, 2) - draft_eq
    omega_wide = np.sqrt(float(Fraction(1000 * 10, 6) * Fraction(1, 25)))

    with open_model("BuoyancyCases.FreeHeave", [mo], out / "omc") as model:
        inst_free = export_energy_instance(model, "BuoyancyCases.FreeHeave", out / "FreeHeave.instance.json")
        op = operating_point(
            model, {"z0": float(z_eq_wide), "v0": 0.0, "A_tank": 0.0},
            observables=("body.draft", "body.buoyancy", "body.a"),
            must_be_zero=("body.v", "body.a"),
        )
        assert_allclose(op.row["body.draft"], float(draft_eq), rtol=0, atol=1e-12)
        assert_allclose(op.row["body.buoyancy"], 60.0, rtol=0, atol=1e-12)
        omegas = sorted(z.imag for z in spectrum(op).values if z.imag > 1e-6)
        assert_allclose(omegas, [omega_wide], rtol=0, atol=1e-8)

        # Finite-tank linearization (sim_fl System 2A: A_tank=0.20, lambda=4/5, z_eq=19/50=0.38, omega^2=500/6)
        omega_2a = np.sqrt(float(Fraction(500, 6)))
        op_2a = operating_point(
            model, {"z0": float(Fraction(19, 50)), "v0": 0.0, "A_tank": 0.20},
            observables=("body.draft", "body.surfaceZ", "body.a"),
            must_be_zero=("body.v", "body.a"),
        )
        assert_allclose(op_2a.row["body.draft"], float(Fraction(3, 20)), rtol=0, atol=1e-12)
        assert_allclose(op_2a.row["body.surfaceZ"], float(Fraction(53, 100)), rtol=0, atol=1e-12)
        assert_allclose([z.imag for z in spectrum(op_2a).values if z.imag > 1e-6], [omega_2a], rtol=0, atol=1e-8)

    sim = build_models([("BuoyancyCases.FreeHeave", "FreeHeave")], [mo], out=out / "free",
                       stop=1.5, intervals=1500, tol=1e-11)
    r_wide = sim.run("wide", params={"z0": float(z_eq_wide) + 0.04, "v0": 0.0, "A_tank": 0.0})
    assert_allclose(r_wide.read("body.z"), float(z_eq_wide) + 0.04 * np.cos(omega_wide * r_wide.time), rtol=0, atol=1e-7)
    led_wide = energy_ledger(r_wide.mat, inst_free, energy_tol=1e-7, rope_power_tol=0)
    print(f"  [PASS] Wide heave: z_eq={float(z_eq_wide):.3f} m, omega={omega_wide:.6f} rad/s, ledger res={np.max(np.abs(led_wide.residual)):.2e} J")

    print("\n=== 2. sim_fl Gate 2A System 2A finite-tank heave benchmark ===")
    r_2a = sim.run("sys2a", params={"z0": 0.42, "v0": 0.0, "A_tank": 0.20})
    assert_allclose(r_2a.read("body.z"), 0.38 + 0.04 * np.cos(omega_2a * r_2a.time), rtol=0, atol=1e-7)
    led_2a = energy_ledger(r_2a.mat, inst_free, energy_tol=1e-7, rope_power_tol=0)
    print(f"  [PASS] sim_fl System 2A: z_eq=0.380 m, omega={omega_2a:.6f} rad/s (sqrt(500/6)), ledger res={np.max(np.abs(led_2a.residual)):.2e} J")

    print("\n=== 3. Three-regime clamped draft [0, h] + C1 energy_ledger closure ===")
    # Disable emergence guard and drop from above water (z0=0.58 > surfaceZ0=0.50) so body crosses
    # emerged (d=0) -> floating (0<d<h) -> fully submerged (d=h=0.30, z<0.20) -> rebounds!
    clamp_mo = out / "ClampedCrossing.mo"
    clamp_mo.write_text(
        "model ClampedCrossing\n  extends BuoyancyCases.FreeHeave(guardEmergence=false, surfaceZ0=0.60, z0=0.68, v0=-1.0);\nend ClampedCrossing;\n",
        encoding="utf8",
    )
    with open_model("ClampedCrossing", [mo, clamp_mo], out / "omc") as m_cl:
        inst_cl = export_energy_instance(m_cl, "ClampedCrossing", out / "ClampedCrossing.instance.json")
    sim_cl = build_models("ClampedCrossing", [mo, clamp_mo], out=out / "clamp", stop=1.0, intervals=2000, tol=1e-11)
    r_cl = sim_cl.run("cross")
    d_cl = r_cl.read("body.draft")
    assert np.any(d_cl == 0.0) and np.any((d_cl > 0.05) & (d_cl < 0.25)) and np.any(d_cl == 0.3)
    assert np.all((d_cl >= 0.0) & (d_cl <= 0.3))
    led_cl = energy_ledger(r_cl.mat, inst_cl, energy_tol=1e-6, rope_power_tol=0)
    print(f"  [PASS] 3-regime clamp [0, h]: min(d)={np.min(d_cl):.3f}, max(d)={np.max(d_cl):.3f} m, ledger res={np.max(np.abs(led_cl.residual)):.2e} J")

    print("\n=== 4. Accelerated container: e = (-a_x, -g - a_z) ===")
    # (a) Vertical elevator a_z = 2.5 => g_eff = 12.5, invariant draft 0.15 m, omega^2 = 1000*12.5*0.04/6 = 500/6
    r_az = sim.run("elev_az", params={"z0": 0.39, "v0": 0.0, "a_z": 2.5, "A_tank": 0.0})
    omega_az = np.sqrt(float(Fraction(1000 * 25, 2 * 6) * Fraction(1, 25)))
    assert_allclose(r_az.read("body.z"), 0.35 + 0.04 * np.cos(omega_az * r_az.time), rtol=0, atol=1e-7)
    led_az = energy_ledger(r_az.mat, inst_free, energy_tol=1e-7, rope_power_tol=0)
    print(f"  [PASS] Vertical accel (a_z=2.5): g_eff=12.5, omega={omega_az:.6f} rad/s, ledger res={np.max(np.abs(led_az.residual)):.2e} J")

    # (b) Oblique 3-4-5 tethered benchmark (sim_fl PlanarTether contract):
    # a_x = 15/2, g = 10 => e = (-7.5, -10), g_eff = 25/2 = 12.5, tan(alpha) = 3/4,
    # m_d = 1000*0.04*0.3 = 12 kg, m = 4 kg => exact rational tether tension T = (12 - 4)*12.5 = 100 N!
    sim_t = build_models([("BuoyancyCases.TetheredSubmerged", "TetheredSubmerged")], [mo], out=out / "tether",
                         stop=0.2, intervals=20, tol=1e-11)
    r_t = sim_t.run("tether_345")
    assert_allclose(r_t.read("body.g_eff"), 12.5, rtol=0, atol=1e-12)
    assert_allclose(np.tan(r_t.read("body.surfaceTilt")), 0.75, rtol=0, atol=1e-12)
    assert_allclose(-r_t.read("body.bottom.f"), 100.0, rtol=0, atol=1e-10)
    print(f"  [PASS] Oblique 3-4-5 tether (a_x=7.5): g_eff=12.5, tan(alpha)={np.tan(r_t.read('body.surfaceTilt')[0]):.6f}, T={-r_t.read('body.bottom.f')[0]:.6f} N (exact 100 N)")

    print("\n=== 5. Flange composition with MSL Spring + energy_ledger ===")
    with open_model("BuoyancyCases.SpringCoupledHeave", [mo], out / "omc") as m_sp:
        inst_sp = export_energy_instance(m_sp, "BuoyancyCases.SpringCoupledHeave", out / "SpringCoupledHeave.instance.json")
    sim_sp = build_models([("BuoyancyCases.SpringCoupledHeave", "SpringCoupledHeave")], [mo], out=out / "spring",
                          stop=1.5, intervals=1500, tol=1e-11)
    r_sp = sim_sp.run("coupled")
    # Effective stiffness k_tot = k_s + rho_f*g*A = 200 + 400 = 600 N/m, omega = sqrt(600/6) = 10 rad/s,
    # Equilibrium: 400*(0.50 - z_eq) + 200*(1.0 - (z_eq + 0.3) - 0.35) - 60 = 0 => 200 + 70 - 60 = 600*z_eq => z_eq = 210/600 = 0.35 m!
    assert_allclose(r_sp.read("body.z"), 0.35 + 0.05 * np.cos(10.0 * r_sp.time), rtol=0, atol=1e-7)
    led_sp = energy_ledger(r_sp.mat, inst_sp, energy_tol=1e-7, rope_power_tol=0)
    print(f"  [PASS] SpringCoupledHeave: omega=10.0 rad/s, ledger res={np.max(np.abs(led_sp.residual)):.2e} J (0 audited eqs)")

    print("\n=== 6. Fail-closed guards & ledger potential negative control ===")
    # Floor penetration refusal (heavy block m=15 kg > m_d=12 kg sinks to floorZ=0)
    fail_floor = sim.run("sink_floor", params={"m": 15.0, "z0": 0.10, "v0": -0.5}, allow_fail=True)
    assert fail_floor.returncode != 0 and "penetrated container floor" in fail_floor.log, fail_floor.log
    print("  [PASS] neg_floor_guard: refused floor penetration fail-closed")

    # Full emergence refusal (upward kick clears surfaceZ0=0.50)
    fail_emerge = sim.run("pop_emerge", params={"z0": 0.45, "v0": 2.0}, allow_fail=True)
    assert fail_emerge.returncode != 0 and "emerged completely" in fail_emerge.log, fail_emerge.log
    print("  [PASS] neg_emergence_guard: refused full emergence fail-closed")

    # Ledger negative control: suppress body.draft -> omits buoyant potential U_b -> closure MUST fail
    mat_nodraft = out / "wide_nodraft.mat"
    _zero_channel(r_wide.mat, mat_nodraft, "body.draft")
    try:
        energy_ledger(mat_nodraft, inst_free, energy_tol=1e-5, rope_power_tol=0)
        raise AssertionError("Zeroed body.draft unexpectedly closed in energy_ledger!")
    except ValueError as err:
        assert "Energy closure exceeds tolerance" in str(err), str(err)
        print(f"  [PASS] neg_omit_buoyancy_potential: {err}")


if __name__ == "__main__":
    scratch = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="buoyancy-"))
    scratch.mkdir(parents=True, exist_ok=True)
    main(scratch)
    print("\nALL BUOYANCY BENCHMARKS, GUARDS, AND LEDGER CONTROLS PASSED!")
