#!/usr/bin/env python3
"""Lean qualification and raw-data export harness for Sollab Milestone 2 Phase 2B.

Covers the composition-seam stress tests (CS1a, CS1b-B1, CS1b-B2, CS2-C1, CS2-C2;
CS1c is intentionally deferred until Astra/Opus derivations are reconciled):
  - checkModel (globally balanced, 0 warnings)
  - simulation on OpenModelica 1.28-dev (configurable via --omc / --appdata)
  - generic physical invariants (rope length drift, energy+heat balance, heat
    monotonicity, Coulomb sign/cone consistency, momentum-impulse, guard/refusal
    behaviour, animate=false invariance, warm -override parity, fail-closed
    stopOnRefusal=false refusal controls)
  - JSON + dense CSV export of events, refusals, and required observables
  - clearly marked oracle-comparison hook for post-reconciliation checking
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

TESTS_DIR = Path(__file__).resolve().parent.parent
if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))

from _sollab_qual import (  # noqa: E402
    DEFAULT_APPDATA_128,
    DEFAULT_OMC_128,
    DEFAULT_PLANAR,
    DEFAULT_SOLLAB,
    OMCRunner,
    check_anim_invariance,
    check_bound,
    export_csv,
    finite_max,
    finite_min,
    get_changeable,
    load_mat,
    summarize_info_json,
    validate_traj,
)

# =============================================================================
# ORACLE COMPARISON HOOK (populate after Astra + Opus reconciliation)
# =============================================================================
# Expected structure once reconciled:
#   ORACLE_TABLES = {
#       "CS1a": {
#           "events": [{"name": "...", "t": ..., "tol": 1e-6}, ...],
#           "checkpoints": [{"t": ..., "vars": {"s": ..., "T": ...}, "rtol": 1e-6, "atol": 1e-7}, ...],
#       },
#       ...
#   }
ORACLE_TABLES: dict[str, dict[str, Any]] = {}


def compare_against_oracles(scenario_id: str, rows: list[dict[str, float]], events: list[dict[str, Any]]) -> dict[str, Any]:
    """Compare exported trajectory/events against reconciled oracle tables once populated."""
    oracle = ORACLE_TABLES.get(scenario_id)
    if not oracle:
        return {"status": "pending_reconciliation", "checks": []}
    # Hook body: evaluate checkpoint & event tolerances from docs/phase2b/CS-PROBLEM-SPECS.md
    return {"status": "not_implemented_yet", "checks": []}


# =============================================================================
# Generic invariant & event extraction helpers
# =============================================================================

def extract_mode_events(
    rows: list[dict[str, float]],
    state_cols: list[str],
    *,
    mode_col: str = "frictionMode",
    locked_col: str = "isLocked",
) -> list[dict[str, Any]]:
    """Record every change in frictionMode or isLocked with pre/post snapshots."""
    events: list[dict[str, Any]] = []
    prev_key: tuple[int, int] | None = None
    for idx, r in enumerate(rows):
        m = int(round(r[mode_col]))
        lk = int(round(r.get(locked_col, 1.0 if m == 0 else 0.0)))
        key = (m, lk)
        if key != prev_key:
            ev: dict[str, Any] = {
                "index": idx,
                "time": r["time"],
                "from_mode": prev_key[0] if prev_key is not None else None,
                "to_mode": m,
                "from_locked": bool(prev_key[1]) if prev_key is not None else None,
                "to_locked": bool(lk),
                "post": {c: r[c] for c in state_cols if c in r},
            }
            if idx > 0:
                ev["pre"] = {c: rows[idx - 1][c] for c in state_cols if c in rows[idx - 1]}
                ev["pre_time"] = rows[idx - 1]["time"]
            events.append(ev)
            prev_key = key
    return events


def check_coulomb_consistency(
    rows: list[dict[str, float]],
    *,
    vel_col: str,
    f_col: str,
    n_col: str,
    mu_s: float,
    mu_k: float,
    mode_col: str = "frictionMode",
    locked_col: str = "isLocked",
) -> dict[str, Any]:
    """Verify Coulomb kinetic force law while slipping and static cone while locked."""
    max_slip_err = 0.0
    max_cone_excess = 0.0
    for r in rows:
        m = int(round(r[mode_col]))
        lk = bool(round(r.get(locked_col, 1.0 if m == 0 else 0.0)))
        n_val = r[n_col]
        f_val = r[f_col]
        v_val = r[vel_col]
        if m in (-1, 1) and abs(v_val) > 1e-11 and n_val > 0.0:
            expected_f = -math.copysign(mu_k * n_val, v_val)
            max_slip_err = max(max_slip_err, abs(f_val - expected_f))
        elif lk and n_val > 0.0:
            excess = abs(f_val) - mu_s * n_val
            if excess > max_cone_excess:
                max_cone_excess = excess
    return {
        "max_slip_law_err": max_slip_err,
        "max_static_cone_excess": max_cone_excess,
        "ok": check_bound(max_slip_err, 1e-7) and check_bound(max_cone_excess, 1e-7),
    }


def check_heat_monotonic(rows: list[dict[str, float]], col: str = "dissipatedHeat") -> tuple[bool, float, float]:
    vals = [r[col] for r in rows]
    min_val = finite_min(vals)
    max_drop = finite_max([vals[i] - vals[i + 1] for i in range(len(vals) - 1)]) if len(vals) > 1 else 0.0
    ok = math.isfinite(min_val) and min_val >= -1e-11 and check_bound(max_drop, 1e-10)
    return ok, min_val, max_drop


def check_common_invariants(
    rows: list[dict[str, float]],
    *,
    expect_refusal: bool,
    expected_stop: float | None,
    vel_col: str,
    mu_s: float,
    mu_k: float,
    req_cols: list[str],
) -> dict[str, Any]:
    traj_ok, traj_msg = validate_traj(rows, req_cols, min_distinct_t=20, expected_stop=expected_stop)
    eb0 = rows[0]["energyBudget"]
    eb_drift = finite_max(abs(r["energyBudget"] - eb0) for r in rows)
    rope_drift = finite_max(abs(r["L_rope_drift"]) for r in rows)
    heat_ok, heat_min, heat_drop = check_heat_monotonic(rows)
    t_min = finite_min(r["T"] for r in rows)
    # Exclude exact terminal refusal instant when checking pre-refusal N > 0
    n_rows = rows[:-1] if expect_refusal and len(rows) > 1 else rows
    n_min_active = finite_min(r["N"] for r in n_rows)
    n_end = rows[-1]["N"]
    t_refusal = rows[-1]["t_refusal"]
    coul = check_coulomb_consistency(rows, vel_col=vel_col, f_col="f_friction", n_col="N", mu_s=mu_s, mu_k=mu_k)

    refusal_ok = (t_refusal > 0.0) if expect_refusal else (t_refusal < 0.0)
    taut_ok = math.isfinite(t_min) and t_min > 0.0
    n_ok = math.isfinite(n_min_active) and n_min_active > -1e-9

    inv = {
        "traj_ok": traj_ok,
        "traj_msg": traj_msg,
        "t_end": rows[-1]["time"],
        "n_rows": len(rows),
        "energy_drift_J": eb_drift,
        "energy_ok": check_bound(eb_drift, 1e-6),
        "rope_length_drift_m": rope_drift,
        "rope_length_ok": check_bound(rope_drift, 1e-8),
        "heat_end_J": rows[-1]["dissipatedHeat"],
        "heat_min_J": heat_min,
        "heat_max_drop_J": heat_drop,
        "heat_ok": heat_ok,
        "T_min_N": t_min,
        "T_max_N": finite_max(r["T"] for r in rows),
        "taut_ok": taut_ok,
        "N_min_active_N": n_min_active,
        "N_end_N": n_end,
        "N_ok": n_ok,
        "t_refusal": t_refusal,
        "refusal_ok": refusal_ok,
        "coulomb": coul,
    }
    inv["all_ok"] = (
        inv["traj_ok"]
        and inv["energy_ok"]
        and inv["rope_length_ok"]
        and inv["heat_ok"]
        and inv["taut_ok"]
        and inv["N_ok"]
        and inv["refusal_ok"]
        and coul["ok"]
    )
    return inv


# =============================================================================
# Scenario definitions
# =============================================================================

CS1A_COLS = [
    "time", "s", "v_s", "a_s", "T", "N", "f_friction", "frictionMode", "isLocked",
    "f_spring", "y_M", "v_M", "a_M",
    "kineticEnergy", "potentialEnergyGravity", "potentialEnergySpring",
    "dissipatedHeat", "energyBudget", "L_rope", "L_rope_drift",
]

CS1B_COLS = [
    "time", "x", "v_x", "a_x", "beta", "ell", "T", "N", "f_friction",
    "frictionMode", "isLocked", "y_M", "v_M", "a_M",
    "kineticEnergy", "potentialEnergyGravity", "dissipatedHeat",
    "energyBudget", "L_rope", "L_rope_drift",
]

CS2_COLS = [
    "time", "x_p", "v_p", "x_c", "v_c", "s", "phi_c", "omega", "u",
    "f_friction", "frictionMode", "isLocked", "T", "N", "N_floor",
    "y_h", "v_h", "kineticEnergy", "potentialEnergyGravity",
    "dissipatedHeat", "energyBudget", "totalHorizontalMomentum",
    "ropeHorizontalImpulse", "L_rope", "L_rope_drift",
    "t_roll", "t_reslip", "t_refusal",
]


def run_suite(
    runner: OMCRunner,
    export_dir: Path,
    *,
    tolerance: float = 1e-9,
) -> dict[str, Any]:
    export_dir.mkdir(parents=True, exist_ok=True)
    report: dict[str, Any] = {
        "omc_version": runner.version,
        "tolerance": tolerance,
        "checkModel": {},
        "scenarios": {},
        "controls": {},
    }
    all_passed = True

    # 1. checkModel on all 3 Phase 2B models
    models = {
        "CS1a": "Sollab.Examples.RopeFrictionInclineOscillator",
        "CS1b": "Sollab.Examples.ObliqueRopeLoadDependentFriction",
        "CS2": "Sollab.Examples.RopePulledCylinderOnPlank",
    }
    for key, cls in models.items():
        chk = runner.check_model(key.lower(), cls)
        report["checkModel"][key] = chk
        ok = chk["balanced"] and chk["zero_warnings"]
        all_passed = all_passed and ok
        print(f"[checkModel] {key:4s} ({cls}): balanced={chk['balanced']} zero_warnings={chk['zero_warnings']}")

    # 2. CS1a
    sim_cs1a = runner.simulate(
        "cs1a", models["CS1a"], stop_time=6.0, intervals=3000, tolerance=tolerance
    )
    rows_cs1a = load_mat(sim_cs1a["result_file"]) if sim_cs1a["success"] else []
    inv_cs1a = check_common_invariants(
        rows_cs1a, expect_refusal=False, expected_stop=6.0, vel_col="v_s", mu_s=0.12, mu_k=0.10, req_cols=CS1A_COLS
    )
    # Verify constant normal force matches m*g*cos(theta)
    n_const_ref = 2.0 * 9.81 * math.cos(math.pi / 6.0)
    n_const_err = finite_max(abs(r["N"] - n_const_ref) for r in rows_cs1a)
    inv_cs1a["N_const_err_N"] = n_const_err
    inv_cs1a["N_const_ok"] = check_bound(n_const_err, 1e-10)
    inv_cs1a["sim_zero_warnings"] = sim_cs1a["sim_err"] == ""
    inv_cs1a["all_ok"] = inv_cs1a["all_ok"] and inv_cs1a["N_const_ok"] and inv_cs1a["sim_zero_warnings"]
    ev_cs1a = extract_mode_events(rows_cs1a, ["s", "v_s", "a_s", "T", "N", "f_friction", "f_spring", "y_M"])
    export_csv(export_dir / "cs1a.csv", rows_cs1a, CS1A_COLS)
    report["scenarios"]["CS1a"] = {
        "model": models["CS1a"],
        "success": sim_cs1a["success"],
        "sim_msg": sim_cs1a["sim_msg"],
        "sim_err": sim_cs1a["sim_err"],
        "structure": summarize_info_json(sim_cs1a["info_json"]),
        "invariants": inv_cs1a,
        "events": ev_cs1a,
        "final_state": {c: rows_cs1a[-1][c] for c in CS1A_COLS},
        "oracle_comparison": compare_against_oracles("CS1a", rows_cs1a, ev_cs1a),
    }
    all_passed = all_passed and sim_cs1a["success"] and inv_cs1a["all_ok"]
    print(f"[scenario]   CS1a   : ok={inv_cs1a['all_ok']} t_end={inv_cs1a['t_end']:.6f} E_drift={inv_cs1a['energy_drift_J']:.2e} L_drift={inv_cs1a['rope_length_drift_m']:.2e} events={len(ev_cs1a)}")

    # 3. CS1b - Scenario B1
    sim_b1 = runner.simulate(
        "cs1b_b1", models["CS1b"], stop_time=2.0, intervals=2000, tolerance=tolerance
    )
    rows_b1 = load_mat(sim_b1["result_file"]) if sim_b1["success"] else []
    inv_b1 = check_common_invariants(
        rows_b1, expect_refusal=True, expected_stop=None, vel_col="v_x", mu_s=0.5, mu_k=0.4, req_cols=CS1B_COLS
    )
    inv_b1["refusedNormal"] = bool(round(rows_b1[-1]["refusedNormal"]))
    inv_b1["refusal_msg_ok"] = "lift-off" in sim_b1["sim_msg"].lower()
    inv_b1["sim_zero_warnings"] = sim_b1["sim_err"] == ""
    inv_b1["all_ok"] = inv_b1["all_ok"] and inv_b1["refusedNormal"] and inv_b1["refusal_msg_ok"] and inv_b1["sim_zero_warnings"]
    ev_b1 = extract_mode_events(rows_b1, ["x", "v_x", "a_x", "beta", "ell", "T", "N", "f_friction", "y_M", "v_M"])
    export_csv(export_dir / "cs1b_b1.csv", rows_b1, CS1B_COLS)
    report["scenarios"]["CS1b_B1"] = {
        "model": models["CS1b"],
        "success": sim_b1["success"],
        "sim_msg": sim_b1["sim_msg"],
        "sim_err": sim_b1["sim_err"],
        "structure": summarize_info_json(sim_b1["info_json"]),
        "changeable_params": get_changeable(sim_b1["init_xml"], ("x0", "v0", "m_block", "M_hang", "mu_s", "mu_k", "H", "h", "r_p")),
        "invariants": inv_b1,
        "events": ev_b1,
        "final_state": {c: rows_b1[-1][c] for c in CS1B_COLS},
        "oracle_comparison": compare_against_oracles("CS1b_B1", rows_b1, ev_b1),
    }
    all_passed = all_passed and sim_b1["success"] and inv_b1["all_ok"]
    print(f"[scenario]   CS1b_B1: ok={inv_b1['all_ok']} t_ref={inv_b1['t_refusal']:.6f} E_drift={inv_b1['energy_drift_J']:.2e} L_drift={inv_b1['rope_length_drift_m']:.2e} events={len(ev_b1)}")

    # 4. CS1b - Scenario B2
    sim_b2 = runner.simulate(
        "cs1b_b2", models["CS1b"], extra_mod="x0 = -0.6, v0 = -1.5", stop_time=2.0, intervals=2000, tolerance=tolerance
    )
    rows_b2 = load_mat(sim_b2["result_file"]) if sim_b2["success"] else []
    inv_b2 = check_common_invariants(
        rows_b2, expect_refusal=True, expected_stop=None, vel_col="v_x", mu_s=0.5, mu_k=0.4, req_cols=CS1B_COLS
    )
    inv_b2["refusedNormal"] = bool(round(rows_b2[-1]["refusedNormal"]))
    inv_b2["refusal_msg_ok"] = "lift-off" in sim_b2["sim_msg"].lower()
    inv_b2["sim_zero_warnings"] = sim_b2["sim_err"] == ""
    inv_b2["all_ok"] = inv_b2["all_ok"] and inv_b2["refusedNormal"] and inv_b2["refusal_msg_ok"] and inv_b2["sim_zero_warnings"]
    ev_b2 = extract_mode_events(rows_b2, ["x", "v_x", "a_x", "beta", "ell", "T", "N", "f_friction", "y_M", "v_M"])
    export_csv(export_dir / "cs1b_b2.csv", rows_b2, CS1B_COLS)
    report["scenarios"]["CS1b_B2"] = {
        "model": f"{models['CS1b']}(x0=-0.6, v0=-1.5)",
        "success": sim_b2["success"],
        "sim_msg": sim_b2["sim_msg"],
        "sim_err": sim_b2["sim_err"],
        "invariants": inv_b2,
        "events": ev_b2,
        "final_state": {c: rows_b2[-1][c] for c in CS1B_COLS},
        "oracle_comparison": compare_against_oracles("CS1b_B2", rows_b2, ev_b2),
    }
    all_passed = all_passed and sim_b2["success"] and inv_b2["all_ok"]
    print(f"[scenario]   CS1b_B2: ok={inv_b2['all_ok']} t_ref={inv_b2['t_refusal']:.6f} E_drift={inv_b2['energy_drift_J']:.2e} L_drift={inv_b2['rope_length_drift_m']:.2e} events={len(ev_b2)}")

    # 5. CS2 - Scenario C1 (0..0.8 s)
    sim_c1 = runner.simulate(
        "cs2_c1", models["CS2"], stop_time=0.8, intervals=800, tolerance=tolerance
    )
    rows_c1 = load_mat(sim_c1["result_file"]) if sim_c1["success"] else []
    inv_c1 = check_common_invariants(
        rows_c1, expect_refusal=False, expected_stop=0.8, vel_col="u", mu_s=0.30, mu_k=0.25, req_cols=CS2_COLS
    )
    p0_c1 = rows_c1[0]["totalHorizontalMomentum"]
    mom_err_c1 = finite_max(abs((r["totalHorizontalMomentum"] - p0_c1) - r["ropeHorizontalImpulse"]) for r in rows_c1)
    u_err_c1 = finite_max(abs(r["u"] - (r["v_c"] + 0.10 * r["omega"] - r["v_p"])) for r in rows_c1)
    s_max_c1 = finite_max(abs(r["s"]) for r in rows_c1)
    inv_c1["momentum_impulse_err"] = mom_err_c1
    inv_c1["u_identity_err"] = u_err_c1
    inv_c1["max_abs_s"] = s_max_c1
    inv_c1["t_roll"] = rows_c1[-1]["t_roll"]
    inv_c1["t_reslip"] = rows_c1[-1]["t_reslip"]
    inv_c1["sim_zero_warnings"] = sim_c1["sim_err"] == ""
    inv_c1["all_ok"] = (
        inv_c1["all_ok"]
        and check_bound(mom_err_c1, 1e-8)
        and check_bound(u_err_c1, 1e-12)
        and s_max_c1 < 1.0
        and inv_c1["t_roll"] > 0.0
        and inv_c1["sim_zero_warnings"]
    )
    ev_c1 = extract_mode_events(rows_c1, ["x_p", "v_p", "x_c", "v_c", "s", "omega", "u", "f_friction", "T", "N", "y_h"])
    export_csv(export_dir / "cs2_c1.csv", rows_c1, CS2_COLS)
    report["scenarios"]["CS2_C1"] = {
        "model": models["CS2"],
        "success": sim_c1["success"],
        "sim_msg": sim_c1["sim_msg"],
        "sim_err": sim_c1["sim_err"],
        "structure": summarize_info_json(sim_c1["info_json"]),
        "invariants": inv_c1,
        "events": ev_c1,
        "final_state": {c: rows_c1[-1][c] for c in CS2_COLS},
        "oracle_comparison": compare_against_oracles("CS2_C1", rows_c1, ev_c1),
    }
    all_passed = all_passed and sim_c1["success"] and inv_c1["all_ok"]
    print(f"[scenario]   CS2_C1 : ok={inv_c1['all_ok']} t_end={inv_c1['t_end']:.6f} t_roll={inv_c1['t_roll']:.6f} E_drift={inv_c1['energy_drift_J']:.2e} mom_err={mom_err_c1:.2e}")

    # 6. CS2 - Scenario C2 (0..2.0 s, edge refusal)
    sim_c2 = runner.simulate(
        "cs2_c2", models["CS2"], stop_time=2.0, intervals=2000, tolerance=tolerance
    )
    rows_c2 = load_mat(sim_c2["result_file"]) if sim_c2["success"] else []
    inv_c2 = check_common_invariants(
        rows_c2, expect_refusal=True, expected_stop=None, vel_col="u", mu_s=0.30, mu_k=0.25, req_cols=CS2_COLS
    )
    p0_c2 = rows_c2[0]["totalHorizontalMomentum"]
    mom_err_c2 = finite_max(abs((r["totalHorizontalMomentum"] - p0_c2) - r["ropeHorizontalImpulse"]) for r in rows_c2)
    u_err_c2 = finite_max(abs(r["u"] - (r["v_c"] + 0.10 * r["omega"] - r["v_p"])) for r in rows_c2)
    inv_c2["momentum_impulse_err"] = mom_err_c2
    inv_c2["u_identity_err"] = u_err_c2
    inv_c2["s_end"] = rows_c2[-1]["s"]
    inv_c2["t_roll"] = rows_c2[-1]["t_roll"]
    inv_c2["t_reslip"] = rows_c2[-1]["t_reslip"]
    inv_c2["refusedEdge"] = bool(round(rows_c2[-1]["refusedEdge"]))
    inv_c2["refusal_msg_ok"] = "finite plank edge" in sim_c2["sim_msg"].lower()
    inv_c2["sim_zero_warnings"] = sim_c2["sim_err"] == ""
    inv_c2["all_ok"] = (
        inv_c2["all_ok"]
        and check_bound(mom_err_c2, 1e-8)
        and check_bound(u_err_c2, 1e-12)
        and abs(abs(inv_c2["s_end"]) - 1.0) <= 1e-6
        and inv_c2["refusedEdge"]
        and inv_c2["refusal_msg_ok"]
        and inv_c2["sim_zero_warnings"]
    )
    ev_c2 = extract_mode_events(rows_c2, ["x_p", "v_p", "x_c", "v_c", "s", "omega", "u", "f_friction", "T", "N", "y_h"])
    export_csv(export_dir / "cs2_c2.csv", rows_c2, CS2_COLS)
    report["scenarios"]["CS2_C2"] = {
        "model": models["CS2"],
        "success": sim_c2["success"],
        "sim_msg": sim_c2["sim_msg"],
        "sim_err": sim_c2["sim_err"],
        "invariants": inv_c2,
        "events": ev_c2,
        "final_state": {c: rows_c2[-1][c] for c in CS2_COLS},
        "oracle_comparison": compare_against_oracles("CS2_C2", rows_c2, ev_c2),
    }
    all_passed = all_passed and sim_c2["success"] and inv_c2["all_ok"]
    print(f"[scenario]   CS2_C2 : ok={inv_c2['all_ok']} t_roll={inv_c2['t_roll']:.6f} t_ref={inv_c2['t_refusal']:.6f} s_end={inv_c2['s_end']:.6f} E_drift={inv_c2['energy_drift_J']:.2e}")

    # 7. Controls: animate=false invariance (all 3 models), warm -override parity (B2 from B1 exe), fail-closed stopOnRefusal=false
    for tag, cls, rows_on, cols, stop_t, n_int in [
        ("CS1a_anim", models["CS1a"], rows_cs1a, ["s", "v_s", "T", "N", "f_friction", "energyBudget"], 6.0, 3000),
        ("CS1b_anim", models["CS1b"], rows_b1, ["x", "v_x", "beta", "T", "N", "f_friction", "energyBudget"], 2.0, 2000),
        ("CS2_anim", models["CS2"], rows_c1, ["x_p", "v_p", "x_c", "v_c", "s", "omega", "T", "energyBudget"], 0.8, 800),
    ]:
        sim_off = runner.simulate(tag.lower(), cls, extra_mod="animate = false", stop_time=stop_t, intervals=n_int, tolerance=tolerance)
        rows_off = load_mat(sim_off["result_file"]) if sim_off["success"] else []
        ok_a, diff_a, msg_a = check_anim_invariance(rows_off, rows_on, cols, diff_tol=1e-7)
        report["controls"][tag] = {"ok": ok_a, "max_diff": diff_a, "msg": msg_a}
        all_passed = all_passed and ok_a
        print(f"[control]    {tag:10s}: ok={ok_a} max_diff={diff_a:.2e} ({msg_a})")

    # Warm -override parity: run B2 using B1 compiled binary
    if sim_b1["exe"] is not None:
        ov_b2 = runner.run_override(sim_b1["exe"], "cs1b_b2_warm", "x0=-0.6,v0=-1.5")
        rows_b2_warm = load_mat(ov_b2["result_file"]) if ov_b2["success"] else []
        ok_w, diff_w, msg_w = check_anim_invariance(rows_b2_warm, rows_b2, ["x", "v_x", "T", "N", "f_friction", "energyBudget"])
        report["controls"]["CS1b_B2_warm_override"] = {"ok": ok_w, "max_diff": diff_w, "msg": msg_w}
        all_passed = all_passed and ok_w
        print(f"[control]    CS1b_warm : ok={ok_w} max_diff={diff_w:.2e} ({msg_w})")

    # Fail-closed stopOnRefusal=false controls (expect assert abort, not silent continuation)
    for tag, cls, stop_t, phrase in [
        ("CS1b_B1_fail_closed", models["CS1b"], 2.0, "normal force became non-positive"),
        ("CS2_C2_fail_closed", models["CS2"], 2.0, "exited finite plank"),
    ]:
        sim_fc = runner.simulate(tag.lower(), cls, extra_mod="stopOnRefusal = false, animate = false", stop_time=stop_t, intervals=500, tolerance=tolerance)
        txt = (sim_fc["sim_msg"] + "\n" + sim_fc["sim_err"]).lower()
        aborted = (not sim_fc["success"]) or ("simulation process failed" in txt) or ("assert" in txt)
        has_phrase = phrase in txt
        ok_fc = aborted and has_phrase
        report["controls"][tag] = {"ok": ok_fc, "aborted": aborted, "has_phrase": has_phrase, "sim_msg": sim_fc["sim_msg"][:600]}
        all_passed = all_passed and ok_fc
        print(f"[control]    {tag:20s}: ok={ok_fc} aborted={aborted} has_phrase={has_phrase}")

    report["all_passed"] = all_passed
    (export_dir / "phase2b_results.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def main() -> int:
    ap = argparse.ArgumentParser(description="Sollab Phase 2B qualification & raw-result export")
    ap.add_argument("--omc", type=Path, default=DEFAULT_OMC_128)
    ap.add_argument("--appdata", type=Path, default=DEFAULT_APPDATA_128)
    ap.add_argument("--planar", type=Path, default=DEFAULT_PLANAR)
    ap.add_argument("--sollab", type=Path, default=DEFAULT_SOLLAB)
    ap.add_argument(
        "--workdir",
        type=Path,
        default=Path(r"C:\Users\samee\Documents\sollab-viewer\assessments\phase2b-2026-12-02\neon\qual_work"),
    )
    ap.add_argument(
        "--export-dir",
        type=Path,
        default=Path(r"C:\Users\samee\Documents\sollab-viewer\assessments\phase2b-2026-12-02\neon\exports"),
    )
    ap.add_argument("--tolerance", type=float, default=1e-10)
    args = ap.parse_args()

    appdata = args.appdata if args.appdata and args.appdata.exists() else None
    runner = OMCRunner(args.omc, args.planar, args.sollab, args.workdir, appdata=appdata)
    print(f"Running Sollab Phase 2B qualification on {runner.version}")
    report = run_suite(runner, args.export_dir, tolerance=args.tolerance)
    print(f"\nExported JSON + CSVs to: {args.export_dir}")
    print(f"OVERALL PASS: {report['all_passed']}")
    return 0 if report["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
