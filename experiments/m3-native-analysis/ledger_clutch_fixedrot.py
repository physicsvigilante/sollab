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

from sollab_analysis import _audit_items, energy_ledger, export_energy_instance, open_model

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
    req_c = tuple(_audit_items(json.loads(inst_c.read_text(encoding="utf8"))))
    assert not any("disk1Vis" in s or "disk2Vis" in s or "shaftVis" in s for s in req_c), f"Visualizer audit leak: {req_c}"
    led_c = energy_ledger(mat_c, inst_c, energy_tol=1e-4, rope_power_tol=1e-8, audited_equations=req_c)

    # Verify locked, slipping, and free mode lossPower directly from native MAT
    raw = loadmat(mat_c, chars_as_strings=False)
    names = ["".join(chars).strip() for chars in raw["name"].T]
    def read_col(nm):
        idx = names.index(nm)
        t_id, r_s = int(raw["dataInfo"][0, idx]), int(raw["dataInfo"][1, idx])
        vals = raw[f"data_{t_id}"][abs(r_s) - 1].astype(float) * np.sign(r_s)
        return np.broadcast_to(vals[0] if t_id == 1 else vals, led_c.time.shape)

    mode = np.round(read_col("clutch.mode")).astype(int)
    p_loss = read_col("clutch.lossPower")
    q_cal = read_col("Q_heat")
    free_mask = mode == 2
    slip_mask = (mode == 1) | (mode == -1)
    lock_mask = mode == 0
    assert np.any(free_mask) and np.any(slip_mask) and np.any(lock_mask), f"Missing modes: {np.unique(mode)}"
    max_free_p = float(np.max(np.abs(p_loss[free_mask])))
    max_lock_p = float(np.max(np.abs(p_loss[lock_mask])))
    min_slip_p = float(np.min(p_loss[slip_mask]))
    q_exact = 0.5 * (3.5 * 1.5 / (3.5 + 1.5)) * (8.0 - 0.0) ** 2  # 33.6 J
    q_err = abs(float(led_c.heat[-1]) - q_exact)
    cal_err = abs(float(q_cal[-1]) - q_exact)
    print(f"  [PASS] CoaxialDiskClutch: max|res|={np.max(np.abs(led_c.residual)):.3e} J, Q_ledger={led_c.heat[-1]:.6f} J (exact {q_exact:.1f} J, err {q_err:.2e}), Q_cal_err={cal_err:.2e}")
    print(f"         modes={sorted(set(mode.tolist()))}: free max|P|={max_free_p:.2e}, slip min P={min_slip_p:.2e}, locked max|P|={max_lock_p:.2e}")
    assert max_free_p <= 1e-12 and max_lock_p <= 1e-12 and min_slip_p >= -1e-11 and q_err < 1e-4

    # Negative control: suppress clutch heat (lossPower -> 0) => energy closure MUST fail (~33.6 J)!
    mat_suppressed = out / "CoaxialDiskClutch_noheat.mat"
    zero_channel(mat_c, mat_suppressed, "clutch.lossPower")
    try:
        energy_ledger(mat_suppressed, inst_c, energy_tol=1e-4, rope_power_tol=1e-8, audited_equations=req_c)
        raise AssertionError("Suppressed clutch heat was accepted!")
    except ValueError as err:
        assert "Energy closure exceeds tolerance" in str(err), str(err)
        print(f"  [PASS] neg_clutch_heat_suppressed: {err}")

print("\n=== 2. BlockOnFreeWedge (PlanarMechanics.Parts.FixedRotation passive) ===")
wedge_mo = HERE / "BlockOnFreeWedge.mo"
with open_model("BlockOnFreeWedge", [wedge_mo], out / "builds") as m:
    inst_w = export_energy_instance(m, "BlockOnFreeWedge", out / "BlockOnFreeWedge.json")
    mat_w = out / "BlockOnFreeWedge.mat"
    m.setSimulationOptions(stopTime=1.5, stepSize=0.001, tolerance=1e-10)
    m.simulate(resultfile=mat_w)
    req_w = tuple(_audit_items(json.loads(inst_w.read_text(encoding="utf8"))))
    assert not any("Vis" in s for s in req_w), f"Visualizer audit leak: {req_w}"
    led_w = energy_ledger(mat_w, inst_w, energy_tol=1e-6, rope_power_tol=1e-8, audited_equations=req_w)
    print(f"  [PASS] BlockOnFreeWedge: t_end={led_w.time[-1]:.6f} s, max|res|={np.max(np.abs(led_w.residual)):.3e} J, K_end={led_w.kinetic[-1]:.4f} J, dU={led_w.gravity[-1]-led_w.gravity[0]:.4f} J, n_audit={len(req_w)}")

print("\nALL CLUTCH & FIXEDROTATION LEDGER CHECKS PASSED!")
