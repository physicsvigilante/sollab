"""Positive and negative energy_ledger verification for Clutch (dissipator) and FixedRotation (passive).

Run from the worktree with a scratch directory argument:
  python experiments/m3-native-analysis/ledger_clutch_fixedrot.py <scratch_dir>
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat, savemat

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))

from sollab_analysis import energy_ledger, export_energy_instance, open_model

from trajectory_checks import read_trajectory, require_coverage

# Reviewed guards, diagnostic bindings and the counted clutch's engagement input.
EXPECTED_AUDITS = json.loads((HERE / "expected_audits.json").read_text(encoding="utf8"))

out = Path(sys.argv[1]).resolve()
out.mkdir(parents=True, exist_ok=True)


def zero_channel(src_mat: Path, dst_mat: Path, var_name: str):
    """Set a single time-varying channel to 0 in a v4 MAT file without disturbing other channels."""
    raw = loadmat(src_mat, chars_as_strings=False)
    names = ["".join(chars).strip() for chars in raw["name"].T]
    idx = names.index(var_name)
    tbl = int(raw["dataInfo"][0, idx])
    row = abs(int(raw["dataInfo"][1, idx])) - 1
    assert tbl == 2, f"Expected time-varying channel for {var_name}, got table {tbl}"
    m = loadmat(src_mat, chars_as_strings=True)
    # Append a dedicated zero row so shared aliases (if any) are untouched
    zero_row = np.zeros((1, m["data_2"].shape[1]), dtype=m["data_2"].dtype)
    m["data_2"] = np.vstack([m["data_2"], zero_row])
    m["dataInfo"][1, idx] = m["data_2"].shape[0]
    keep = {k: m[k] for k in ("Aclass", "name", "dataInfo", "data_1", "data_2")}
    savemat(dst_mat, keep, format="4")


print("=== 1. CoaxialDiskClutch (Rotational.Components.Clutch dissipator + HeatCapacitor) ===")
clutch_mo = HERE / "CoaxialDiskClutch.mo"
with open_model("CoaxialDiskClutch", [clutch_mo], out / "builds") as m:
    inst_c = export_energy_instance(m, "CoaxialDiskClutch", out / "CoaxialDiskClutch.json")
    mat_c = out / "CoaxialDiskClutch.mat"
    m.setSimulationOptions(stopTime=3.5, stepSize=0.001, tolerance=1e-10)
    m.simulate(resultfile=mat_c)
    req_c = EXPECTED_AUDITS["CoaxialDiskClutch"]
    led_c = energy_ledger(mat_c, inst_c, energy_tol=1e-4, rope_power_tol=1e-8, audited_equations=req_c)

    # Verify the fixed horizon and the locked, slipping and free modes.
    time_c, read_col = read_trajectory(mat_c)
    require_coverage(time_c, 3.5, 0.001, "CoaxialDiskClutch")
    # Friction torque changes the relative speed at tau * (1/I1 + 1/I2).
    t_lock = 0.20 + 8.0 / (4.0 * (1.0 / 3.5 + 1.0 / 1.5))
    np.testing.assert_allclose(read_col("t_lock")[-1], t_lock, rtol=0, atol=1e-5,
                               err_msg="CoaxialDiskClutch: incorrect lock time")
    mode = np.round(read_col("clutch.mode")).astype(int)
    p_loss = read_col("clutch.lossPower")
    q_cal = read_col("Q_heat")
    free_mask = mode == 2
    slip_mask = (mode == 1) | (mode == -1)
    lock_mask = mode == 0
    assert np.any(free_mask) and np.any(slip_mask) and np.any(lock_mask), f"Missing modes: {np.unique(mode)}"
    np.testing.assert_allclose(time_c[np.flatnonzero(lock_mask)[0]], t_lock, rtol=0, atol=1e-5,
                               err_msg="CoaxialDiskClutch: first locked row at wrong time")
    max_free_p = float(np.max(np.abs(p_loss[free_mask])))
    max_lock_p = float(np.max(np.abs(p_loss[lock_mask])))
    min_slip_p = float(np.min(p_loss[slip_mask]))
    q_exact = 0.5 * (3.5 * 1.5 / (3.5 + 1.5)) * (8.0 - 0.0) ** 2  # 33.6 J
    q_err = abs(float(led_c.thermal[-1]) - q_exact)
    cal_err = abs(float(q_cal[-1]) - q_exact)
    assert max_free_p <= 1e-12 and max_lock_p <= 1e-12 and min_slip_p >= -1e-11
    assert q_err < 1e-4 and cal_err < 1e-4 and float(np.max(np.abs(led_c.heat))) == 0.0
    print(f"  [PASS] CoaxialDiskClutch: max|res|={np.max(np.abs(led_c.residual)):.3e} J, Q_thermal={led_c.thermal[-1]:.6f} J (exact {q_exact:.1f} J, err {q_err:.2e}), Q_ambient={led_c.heat[-1]:.1e}, Q_cal_err={cal_err:.2e}")
    print(f"         modes={sorted(set(mode.tolist()))}: free max|P|={max_free_p:.2e}, slip min P={min_slip_p:.2e}, locked max|P|={max_lock_p:.2e}")

    # Negative controls:
    # (a) suppress calorimeter thermal store (calorimeter.T -> 0) => energy closure MUST fail (~33.6 J)!
    mat_notherm = out / "CoaxialDiskClutch_notherm.mat"
    zero_channel(mat_c, mat_notherm, "calorimeter.T")
    try:
        energy_ledger(mat_notherm, inst_c, energy_tol=1e-4, rope_power_tol=1e-8, audited_equations=req_c)
    except ValueError as err:
        assert "Energy closure exceeds tolerance" in str(err), str(err)
        print(f"  [PASS] neg_calorimeter_suppressed: {err}")
    else:
        raise AssertionError("Suppressed calorimeter store was accepted!")

    # (b) suppress clutch.lossPower while heatPort.Q_flow remains => heatPort flux check MUST fail!
    mat_suppressed = out / "CoaxialDiskClutch_noheat.mat"
    zero_channel(mat_c, mat_suppressed, "clutch.lossPower")
    try:
        energy_ledger(mat_suppressed, inst_c, energy_tol=1e-4, rope_power_tol=1e-8, audited_equations=req_c)
    except ValueError as err:
        assert "heatPort flux mismatch" in str(err), str(err)
        print(f"  [PASS] neg_clutch_heat_suppressed: {err}")
    else:
        raise AssertionError("Suppressed clutch heat was accepted!")

def require_wedge_boundary(mat_path, step):
    time, read = read_trajectory(mat_path)
    assert read("reachedBottom")[-1] == 1.0, "BlockOnFreeWedge: missing reachedBottom latch"
    assert read("refusedNormal")[-1] == 0.0, "BlockOnFreeWedge: lost unilateral normal reaction"
    np.testing.assert_allclose(time[-1], read("t_refusal")[-1], rtol=0, atol=1e-8,
                               err_msg="BlockOnFreeWedge: final time differs from t_refusal")

    # With block travel s down the slope and wedge position X, P_x=0 gives
    # Xdot=-m*cos(theta)*sdot/(M+m). Eliminating X leaves effective mass
    # m*(M+m*sin(theta)^2)/(M+m) along s, driven by m*g*sin(theta).
    mass, wedge = (read(name)[0] for name in ("m_block", "M_wedge"))
    theta, height, gravity = (read(name)[0] for name in ("theta", "h_travel", "g"))
    sin_theta = np.sin(theta)
    travel = height / sin_theta
    accel = gravity * sin_theta * (wedge + mass) / (wedge + mass * sin_theta**2)
    end = np.sqrt(2 * travel / accel)
    require_coverage(time, end, step, "BlockOnFreeWedge", end_tol=1e-5)
    np.testing.assert_allclose(read("s_rel")[-1], travel, rtol=0, atol=1e-5,
                               err_msg="BlockOnFreeWedge: incorrect final slope position")
    return end


print("\n=== 2. BlockOnFreeWedge (PlanarMechanics.Parts.FixedRotation passive) ===")
wedge_mo = HERE / "BlockOnFreeWedge.mo"
with open_model("BlockOnFreeWedge", [wedge_mo], out / "builds") as m:
    inst_w = export_energy_instance(m, "BlockOnFreeWedge", out / "BlockOnFreeWedge.json")
    mat_w = out / "BlockOnFreeWedge.mat"
    m.setSimulationOptions(stopTime=1.5, stepSize=0.001, tolerance=1e-10)
    m.simulate(resultfile=mat_w)
    t_expected = require_wedge_boundary(mat_w, 0.001)
    req_w = EXPECTED_AUDITS["BlockOnFreeWedge"]
    led_w = energy_ledger(mat_w, inst_w, energy_tol=1e-6, rope_power_tol=1e-8, audited_equations=req_w)
    print(f"  [PASS] BlockOnFreeWedge: t_end={led_w.time[-1]:.6f} s (analytic {t_expected:.6f} s), max|res|={np.max(np.abs(led_w.residual)):.3e} J, K_end={led_w.kinetic[-1]:.4f} J, dU={led_w.gravity[-1]-led_w.gravity[0]:.4f} J, n_audit={len(req_w)}")

# Reproduce the review's two-sample MAT, preserving every recorded channel.
raw = loadmat(mat_w, chars_as_strings=True)
raw["data_2"] = raw["data_2"][:, :2]
np.testing.assert_allclose(raw["data_2"][0], [0.0, 0.001], rtol=0, atol=1e-10)
truncated = out / "BlockOnFreeWedge_truncated.mat"
savemat(truncated, {k: v for k, v in raw.items() if not k.startswith("__")}, format="4")
try:
    require_wedge_boundary(truncated, 0.001)
except AssertionError as err:
    assert "missing reachedBottom latch" in str(err), str(err)
    print(f"  [PASS] neg_wedge_truncated: {err}")
else:
    raise AssertionError("BlockOnFreeWedge: accepted a two-sample MAT")

print("\nALL CLUTCH & FIXEDROTATION LEDGER CHECKS PASSED!")
