#!/usr/bin/env python3
"""Qualification, oracle-comparison, and raw-data export harness for Sollab Milestone 2 Phase 2B.

Covers all Phase 2B composition-seam tests (CS1a, CS1b-B1, CS1b-B2, CS1c-init, CS1c-singular,
CS2-C1, CS2-C2):
  - checkModel (globally balanced, 0 warnings)
  - simulation on OpenModelica 1.28-dev or 1.27.1 (configurable via --omc / --appdata)
  - generic physical invariants (rope length drift, energy+heat balance, heat monotonicity,
    Coulomb sign/cone consistency, well-posedness indicator D > 0, momentum-impulse,
    guard/refusal behaviour, animate=false invariance, warm -override parity, fail-closed
    stopOnRefusal=false refusal controls)
  - CS1c initialization-refusal verification (CS1c-init, CS1c-init positive-N start,
    CS1c-singular; compiled and warm -override)
  - full reconciled oracle comparison against tests/m2_phase2b/oracles/checkpoints.md
    (all 51 checkpoints + all event/refusal timestamps + one-sided event limits, using exact
    native -stopTime probes on compiled binaries for non-grid interior checkpoints)
  - JSON + dense CSV export of events, refusals, invariants, and oracle residuals
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import tempfile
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

ORACLES_MD = Path(__file__).resolve().parent / "oracles" / "checkpoints.md"

# =============================================================================
# Reconciled oracle definitions & checkpoint loader
# (Astra independent derivation + Opus reconciliation; Amendment 1 commit 66ceb90)
# =============================================================================

_SECTION_TO_SCENARIO = {
    "CS1a": "CS1a",
    "B1": "CS1b_B1",
    "B2": "CS1b_B2",
    "C1": "CS2_C1",
    "C2": "CS2_C2",
}

_EXPECTED_CHECKPOINT_COUNTS = {
    "CS1a": 20,
    "CS1b_B1": 6,
    "CS1b_B2": 9,
    "CS2_C1": 8,
    "CS2_C2": 8,
}

_ENERGY_COLS = {"K", "Ug", "Us", "Q", "EplusQ"}

_COL_MAPS: dict[str, dict[str, str]] = {
    "CS1a": {
        "s": "s", "v": "v_s", "a": "a_s", "T": "T", "N": "N", "f": "f_friction",
        "spring": "f_spring", "yM": "y_M", "vyM": "v_M",
        "K": "kineticEnergy", "Ug": "potentialEnergyGravity", "Us": "potentialEnergySpring",
        "Q": "dissipatedHeat", "EplusQ": "energyBudget", "L": "L_rope",
    },
    "CS1b_B1": {
        "x": "x", "v": "v_x", "a": "a_x", "beta": "beta", "ell": "ell",
        "T": "T", "N": "N", "f": "f_friction", "yM": "y_M", "vyM": "v_M", "ayM": "a_M",
        "K": "kineticEnergy", "Ug": "potentialEnergyGravity",
        "Q": "dissipatedHeat", "EplusQ": "energyBudget", "L": "L_rope", "D": "D",
    },
    "CS1b_B2": {
        "x": "x", "v": "v_x", "a": "a_x", "beta": "beta", "ell": "ell",
        "T": "T", "N": "N", "f": "f_friction", "yM": "y_M", "vyM": "v_M", "ayM": "a_M",
        "K": "kineticEnergy", "Ug": "potentialEnergyGravity",
        "Q": "dissipatedHeat", "EplusQ": "energyBudget", "L": "L_rope", "D": "D",
    },
    "CS2_C1": {
        "xp": "x_p", "vp": "v_p", "xc": "x_c", "vc": "v_c", "s": "s", "omega": "omega",
        "u": "u", "f": "f_friction", "T": "T", "N": "N", "yh": "y_h",
        "K": "kineticEnergy", "Ug": "potentialEnergyGravity",
        "Q": "dissipatedHeat", "EplusQ": "energyBudget",
        "Px": "totalHorizontalMomentum", "Irope": "ropeHorizontalImpulse",
    },
    "CS2_C2": {
        "xp": "x_p", "vp": "v_p", "xc": "x_c", "vc": "v_c", "s": "s", "omega": "omega",
        "u": "u", "f": "f_friction", "T": "T", "N": "N", "yh": "y_h",
        "K": "kineticEnergy", "Ug": "potentialEnergyGravity",
        "Q": "dissipatedHeat", "EplusQ": "energyBudget",
        "Px": "totalHorizontalMomentum", "Irope": "ropeHorizontalImpulse",
    },
}

_SCENARIO_EVENTS: dict[str, list[dict[str, Any]]] = {
    "CS1a": [
        {"name": "rev_1", "kind": "internal", "t": 0.993458826580, "tol": 1e-6, "to_mode": "backward"},
        {"name": "rev_2", "kind": "internal", "t": 1.986917653160, "tol": 1e-6, "to_mode": "forward"},
        {"name": "rev_3", "kind": "internal", "t": 2.980376479740, "tol": 1e-6, "to_mode": "backward"},
        {"name": "rev_4", "kind": "internal", "t": 3.973835306320, "tol": 1e-6, "to_mode": "forward"},
        {"name": "stick", "kind": "internal", "t": 4.967294132898, "tol": 1e-6, "to_mode": "stuck"},
    ],
    "CS1b_B1": [
        {"name": "liftoff", "kind": "refusal", "t": 0.553321586184, "tol": 1e-5, "to_mode": "forward"},
    ],
    "CS1b_B2": [
        {
            "name": "reversal",
            "kind": "internal",
            "t": 0.215796527049,
            "tol": 1e-5,
            "to_mode": "forward",
            "pre_limits": {"a": 6.86601939941, "T": 4.46774256573, "N": 5.04147533412, "f": 2.01659013365},
        },
        {"name": "liftoff", "kind": "refusal", "t": 0.596051753540, "tol": 1e-5, "to_mode": "forward"},
    ],
    "CS2_C1": [
        {"name": "roll", "kind": "internal", "t": 0.203873598369, "tol": 1e-6, "to_mode": "roll"},
    ],
    "CS2_C2": [
        {"name": "roll", "kind": "internal", "t": 0.203873598369, "tol": 1e-6, "to_mode": "roll"},
        {"name": "edge_refusal", "kind": "refusal", "t": 0.991473049536, "tol": 1e-6, "to_mode": "roll"},
    ],
}


def load_oracle_tables(md_path: Path = ORACLES_MD) -> dict[str, dict[str, Any]]:
    """Parse reconciled checkpoint markdown tables and attach event specs (fail-closed)."""
    if not md_path.exists():
        raise FileNotFoundError(f"Reconciled oracle file missing: {md_path}")
    raw_sections: dict[str, list[dict[str, Any]]] = {}
    cur_sec: str | None = None
    headers: list[str] = []
    for line in md_path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s.startswith("### "):
            sec_name = s[4:].strip()
            cur_sec = _SECTION_TO_SCENARIO.get(sec_name)
            headers = []
            if cur_sec is not None:
                raw_sections[cur_sec] = []
            continue
        if cur_sec is None or not s.startswith("|"):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        if not headers:
            headers = cells
            expected = {"t", "mode", *_COL_MAPS[cur_sec]}
            if len(headers) != len(expected) or set(headers) != expected:
                raise ValueError(f"Unexpected oracle columns for {cur_sec}: {headers}")
            continue
        if all(set(c) <= {"-", ":"} for c in cells):
            continue
        if len(cells) != len(headers):
            raise ValueError(f"Malformed oracle row in {cur_sec}: {line}")
        row: dict[str, Any] = {}
        for h, val in zip(headers, cells):
            row[h] = val if h == "mode" else float(val)
        raw_sections[cur_sec].append(row)

    tables: dict[str, dict[str, Any]] = {}
    for scen, expected_n in _EXPECTED_CHECKPOINT_COUNTS.items():
        chks = raw_sections.get(scen)
        if not chks or len(chks) != expected_n:
            raise ValueError(
                f"Oracle table '{scen}' incomplete in {md_path}: found {0 if not chks else len(chks)}, expected {expected_n}"
            )
        tables[scen] = {
            "events": _SCENARIO_EVENTS[scen],
            "col_map": _COL_MAPS[scen],
            "checkpoints": chks,
            "rtol": 1e-6,
            "atol": 1e-7,
        }
    return tables


ORACLE_TABLES: dict[str, dict[str, Any]] = load_oracle_tables()


def _semantic_mode(scenario_id: str, row: dict[str, float]) -> str:
    m = row.get("frictionMode")
    lk = row.get("isLocked")
    if lk not in (0, 1) or m not in (-1, 0, 1, 2):
        return "invalid"
    if scenario_id.startswith("CS2"):
        if m == 0 and lk:
            return "roll"
        return "slip" if m in (-1, 1) and not lk else "invalid"
    if m == 1:
        return "forward"
    if m == -1:
        return "backward"
    if m == 0:
        if lk:
            return "stuck"
        acc_col = "a_s" if scenario_id == "CS1a" else "a_x"
        acc = row.get(acc_col, math.nan)
        if not math.isfinite(acc):
            return "invalid"
        return "forward" if acc > 0.0 else ("backward" if acc < 0.0 else "stuck")
    return "free"


def _compare_scalar(actual: float, expected: float, *, rtol: float, atol: float) -> tuple[bool, float, float, float]:
    if not (math.isfinite(actual) and math.isfinite(expected)):
        return False, math.nan, math.nan, math.inf
    abs_err = abs(actual - expected)
    rel_err = abs_err / abs(expected) if abs(expected) > 0.0 else (0.0 if abs_err == 0.0 else math.inf)
    tol = max(atol, rtol * abs(expected))
    return abs_err <= tol, abs_err, rel_err, (abs_err / tol if tol > 0.0 else math.inf)


def compare_against_oracles(
    scenario_id: str,
    rows: list[dict[str, float]],
    events: list[dict[str, Any]],
    *,
    runner: OMCRunner | None = None,
    exe: Path | None = None,
    override: str = "",
    main_step: float = 0.001,
) -> dict[str, Any]:
    """Compare trajectory and events against all reconciled oracle checkpoints (fail-closed)."""
    oracle = ORACLE_TABLES.get(scenario_id)
    if not oracle or not rows:
        return {"status": "failed_missing_oracle_or_data", "ok": False, "checks": []}

    col_map: dict[str, str] = oracle["col_map"]
    rtol: float = oracle["rtol"]
    atol: float = oracle["atol"]
    chks: list[dict[str, Any]] = oracle["checkpoints"]
    ev_specs: list[dict[str, Any]] = oracle["events"]

    # 1. Match all reconciled events & refusals
    event_results: list[dict[str, Any]] = []
    matched_internal: dict[str, dict[str, Any]] = {}
    matched_refusal: dict[str, dict[str, float]] = {}
    all_ok = True

    for spec in ev_specs:
        ename = spec["name"]
        ekind = spec["kind"]
        t_exp = spec["t"]
        t_tol = spec["tol"]
        if ekind == "internal":
            cands = [
                ev for ev in events
                if ev["time"] > 1e-6 and _semantic_mode(scenario_id, ev["post"]) == spec["to_mode"]
            ]
            best = min(cands, key=lambda e: abs(e["time"] - t_exp)) if cands else None
            if best is None:
                all_ok = False
                event_results.append({"name": ename, "kind": ekind, "ok": False, "msg": "event not found"})
                continue
            dt = abs(best["time"] - t_exp)
            ev_ok = check_bound(dt, t_tol)
            entry: dict[str, Any] = {
                "name": ename,
                "kind": ekind,
                "t_expected": t_exp,
                "t_actual": best["time"],
                "dt": dt,
                "tol": t_tol,
                "ok": ev_ok,
            }
            if "pre_limits" in spec:
                pre_row = rows[best["index"] - 1] if best["index"] > 0 else {}
                ev_ok = ev_ok and abs(pre_row.get("time", math.inf) - best["time"]) < 1e-12
                pre_res = {}
                for ocol, val_exp in spec["pre_limits"].items():
                    mcol = col_map[ocol]
                    val_act = pre_row.get(mcol, math.nan)
                    ok_p, ae, re_, ratio = _compare_scalar(val_act, val_exp, rtol=rtol, atol=atol)
                    pre_res[ocol] = {"expected": val_exp, "actual": val_act, "abs_err": ae, "rel_err": re_, "ok": ok_p}
                    ev_ok = ev_ok and ok_p
                entry["pre_limits"] = pre_res
                entry["ok"] = ev_ok
            matched_internal[ename] = best
            all_ok = all_ok and ev_ok
            event_results.append(entry)
        elif ekind == "refusal":
            t_ref = rows[-1].get("t_refusal", -1.0)
            dt = abs(t_ref - t_exp) if t_ref > 0.0 else math.inf
            ev_ok = t_ref > 0.0 and check_bound(dt, t_tol)
            # Limiting pre-refusal contact row: take the earliest row at the terminal refusal
            # timestamp (pre-event contact limit before Brake switches to Free or terminate() duplicates).
            t_end = rows[-1]["time"]
            ref_idx = len(rows) - 1
            while ref_idx > 0 and abs(rows[ref_idx - 1]["time"] - t_end) < 1e-12:
                ref_idx -= 1
            ref_row = rows[ref_idx]
            matched_refusal[ename] = ref_row
            all_ok = all_ok and ev_ok
            event_results.append({
                "name": ename,
                "kind": ekind,
                "t_expected": t_exp,
                "t_actual": t_ref,
                "dt": dt,
                "tol": t_tol,
                "ok": ev_ok,
            })

    # A nearest event match alone can miss an extra stick/slip transition.
    observed_modes = []
    for event in events:
        mode = _semantic_mode(scenario_id, event["post"])
        if not observed_modes or mode != observed_modes[-1]:
            observed_modes.append(mode)
    expected_modes = [chks[0]["mode"]] + [e["to_mode"] for e in ev_specs if e["kind"] == "internal"]
    if scenario_id.startswith("CS1b"):
        expected_modes.append("free")  # Free at lift-off
    all_ok = all_ok and observed_modes == expected_modes

    # 2. Sample & compare EVERY checkpoint in checkpoints.md
    oracle_t0 = chks[0]
    row_t0 = rows[0]
    worst_by_var: dict[str, dict[str, Any]] = {}
    checkpoint_results: list[dict[str, Any]] = []
    probe_count = 0

    for idx, chk in enumerate(chks):
        t_chk = float(chk["t"])
        source = ""
        sample: dict[str, float] | None = None

        # (a) Initial t = 0
        if t_chk == 0.0:
            sample = rows[0]
            source = "main_t0"
        else:
            # (b) Internal event outgoing limit?
            for spec in ev_specs:
                if spec["kind"] == "internal" and abs(t_chk - spec["t"]) < 1e-9:
                    ev = matched_internal.get(spec["name"])
                    if ev is not None:
                        sample = rows[ev["index"]]
                        source = f"event_post:{spec['name']}"
                    break
            # (c) Refusal limiting contact row?
            if sample is None:
                for spec in ev_specs:
                    if spec["kind"] == "refusal" and abs(t_chk - spec["t"]) < 1e-9:
                        sample = matched_refusal.get(spec["name"])
                        source = f"refusal_limit:{spec['name']}"
                        break
            # (d) Exact timestamp already on main simulation grid?
            if sample is None:
                for r in rows:
                    if abs(r["time"] - t_chk) < 1e-11:
                        sample = r
                        source = "main_grid"
                        break
            # (e) Exact native -stopTime probe on already-compiled binary
            if sample is None:
                if runner is not None and exe is not None and exe.exists():
                    probe_count += 1
                    n_steps = max(2, int(round(t_chk / main_step)))
                    step = t_chk / n_steps
                    tag = f"chk_{scenario_id.lower()}_{idx:02d}"
                    ov = runner.run_override(exe, tag, override, stop_time=t_chk, step_size=step)
                    if ov["success"]:
                        prows = load_mat(ov["result_file"])
                        for pr in reversed(prows):
                            if abs(pr["time"] - t_chk) < 1e-11:
                                sample = pr
                                source = "native_stopTime_probe"
                                break

        if sample is None:
            all_ok = False
            checkpoint_results.append({
                "index": idx,
                "t": t_chk,
                "ok": False,
                "source": "MISSING",
                "msg": "failed to obtain native sample at checkpoint time",
            })
            continue

        # Check mode
        act_mode = _semantic_mode(scenario_id, sample)
        exp_mode = str(chk["mode"])
        mode_ok = act_mode == exp_mode

        chk_ok = mode_ok
        chk_max_ratio = 0.0
        var_failures: list[dict[str, Any]] = []

        for ocol, mcol in col_map.items():
            if ocol not in chk or mcol not in sample or (ocol in _ENERGY_COLS and mcol not in row_t0):
                chk_ok = False
                var_failures.append({"var": ocol, "msg": f"missing column {ocol}/{mcol}"})
                continue
            if ocol in _ENERGY_COLS:
                val_act = sample[mcol] - row_t0[mcol]
                val_exp = float(chk[ocol]) - float(oracle_t0[ocol])
            else:
                val_act = sample[mcol]
                val_exp = float(chk[ocol])
            ok_v, ae, re_, ratio = _compare_scalar(val_act, val_exp, rtol=rtol, atol=atol)
            chk_ok = chk_ok and ok_v
            if math.isfinite(ratio):
                chk_max_ratio = max(chk_max_ratio, ratio)
            else:
                chk_max_ratio = math.inf

            prev = worst_by_var.get(ocol)
            if prev is None or ratio > prev["max_tol_ratio"]:
                worst_by_var[ocol] = {
                    "max_tol_ratio": ratio,
                    "abs_err": ae,
                    "rel_err": re_,
                    "t": t_chk,
                    "expected": val_exp,
                    "actual": val_act,
                    "delta_from_t0": ocol in _ENERGY_COLS,
                    "ok": ok_v,
                }
            if not ok_v:
                var_failures.append({
                    "var": ocol,
                    "expected": val_exp,
                    "actual": val_act,
                    "abs_err": ae,
                    "rel_err": re_,
                    "tol_ratio": ratio,
                })

        all_ok = all_ok and chk_ok
        checkpoint_results.append({
            "index": idx,
            "t": t_chk,
            "source": source,
            "mode_expected": exp_mode,
            "mode_actual": act_mode,
            "mode_ok": mode_ok,
            "max_tol_ratio": chk_max_ratio,
            "ok": chk_ok,
            "failures": var_failures,
        })

    worst_overall_ratio = finite_max(v["max_tol_ratio"] for v in worst_by_var.values()) if worst_by_var else math.inf
    return {
        "status": "pass" if all_ok else "fail",
        "ok": all_ok,
        "n_checkpoints": len(chks),
        "n_passed": sum(1 for c in checkpoint_results if c["ok"]),
        "n_probes": probe_count,
        "worst_tol_ratio": worst_overall_ratio,
        "events": event_results,
        "observed_modes": observed_modes,
        "expected_modes": expected_modes,
        "worst_by_var": worst_by_var,
        "checkpoints": checkpoint_results,
    }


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
        lk = int(round(r[locked_col]))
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
        lk = bool(round(r[locked_col]))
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


# Native output spacing is 2 ms for CS1a and 1 ms for CS1b/CS2 (including B2 warm).
MAX_DT = 0.01


def compare_histories(rows, peer, cols, **kwargs):
    return check_anim_invariance(rows, peer, cols, max_dt=MAX_DT, **kwargs)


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
    traj_ok, traj_msg = validate_traj(rows, req_cols, min_distinct_t=20, expected_stop=expected_stop, max_dt=MAX_DT)
    eb0 = rows[0]["energyBudget"]
    eb_drift = finite_max(abs(r["energyBudget"] - eb0) for r in rows)
    rope_drift = finite_max(abs(r["L_rope_drift"]) for r in rows)
    heat_ok, heat_min, heat_drop = check_heat_monotonic(rows)
    t_min = finite_min(r["T"] for r in rows)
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
    "energyBudget", "L_rope", "L_rope_drift", "j_active", "D",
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
    tolerance: float = 1e-11,
) -> dict[str, Any]:
    export_dir.mkdir(parents=True, exist_ok=True)
    report: dict[str, Any] = {
        "omc_version": runner.version,
        "tolerance": tolerance,
        "checkModel": {},
        "scenarios": {},
        "cs1c": {},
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
    n_const_ref = 2.0 * 9.81 * math.cos(math.pi / 6.0)
    n_const_err = finite_max(abs(r["N"] - n_const_ref) for r in rows_cs1a)
    inv_cs1a["N_const_err_N"] = n_const_err
    inv_cs1a["N_const_ok"] = check_bound(n_const_err, 1e-10)
    inv_cs1a["sim_zero_warnings"] = sim_cs1a["sim_err"] == ""
    inv_cs1a["all_ok"] = inv_cs1a["all_ok"] and inv_cs1a["N_const_ok"] and inv_cs1a["sim_zero_warnings"]
    ev_cs1a = extract_mode_events(
        rows_cs1a, ["s", "v_s", "a_s", "T", "N", "f_friction", "f_spring", "y_M", "frictionMode", "isLocked"]
    )
    orc_cs1a = compare_against_oracles(
        "CS1a", rows_cs1a, ev_cs1a, runner=runner, exe=sim_cs1a["exe"], main_step=0.002
    )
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
        "oracle_comparison": orc_cs1a,
    }
    all_passed = all_passed and sim_cs1a["success"] and inv_cs1a["all_ok"] and orc_cs1a["ok"]
    print(
        f"[scenario]   CS1a   : inv={inv_cs1a['all_ok']} oracle={orc_cs1a['ok']} "
        f"({orc_cs1a['n_passed']}/{orc_cs1a['n_checkpoints']}, worst_ratio={orc_cs1a['worst_tol_ratio']:.3f}) "
        f"E_drift={inv_cs1a['energy_drift_J']:.2e}"
    )

    # 3. CS1b - Scenario B1
    sim_b1 = runner.simulate(
        "cs1b_b1", models["CS1b"], stop_time=2.0, intervals=2000, tolerance=tolerance
    )
    rows_b1 = load_mat(sim_b1["result_file"]) if sim_b1["success"] else []
    inv_b1 = check_common_invariants(
        rows_b1, expect_refusal=True, expected_stop=None, vel_col="v_x", mu_s=0.5, mu_k=0.4, req_cols=CS1B_COLS
    )
    inv_b1["D_min_kg"] = finite_min(r["D"] for r in rows_b1)
    inv_b1["D0_kg"] = rows_b1[0]["D"]
    inv_b1["D_end_kg"] = rows_b1[-1]["D"]
    inv_b1["refusedWellPosedness"] = bool(round(rows_b1[-1]["refusedWellPosedness"]))
    inv_b1["D_ok"] = math.isfinite(inv_b1["D_min_kg"]) and inv_b1["D_min_kg"] > 0.0 and not inv_b1["refusedWellPosedness"]
    inv_b1["refusedNormal"] = bool(round(rows_b1[-1]["refusedNormal"]))
    inv_b1["refusal_msg_ok"] = "lift-off" in sim_b1["sim_msg"].lower()
    inv_b1["sim_zero_warnings"] = sim_b1["sim_err"] == ""
    inv_b1["all_ok"] = (
        inv_b1["all_ok"] and inv_b1["D_ok"] and inv_b1["refusedNormal"]
        and inv_b1["refusal_msg_ok"] and inv_b1["sim_zero_warnings"]
    )
    ev_b1 = extract_mode_events(
        rows_b1, ["x", "v_x", "a_x", "beta", "ell", "T", "N", "f_friction", "y_M", "v_M", "D", "frictionMode", "isLocked"]
    )
    orc_b1 = compare_against_oracles(
        "CS1b_B1", rows_b1, ev_b1, runner=runner, exe=sim_b1["exe"], main_step=0.001
    )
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
        "oracle_comparison": orc_b1,
    }
    all_passed = all_passed and sim_b1["success"] and inv_b1["all_ok"] and orc_b1["ok"]
    print(
        f"[scenario]   CS1b_B1: inv={inv_b1['all_ok']} oracle={orc_b1['ok']} "
        f"({orc_b1['n_passed']}/{orc_b1['n_checkpoints']}, worst_ratio={orc_b1['worst_tol_ratio']:.3f}) "
        f"t_ref={inv_b1['t_refusal']:.6f} D_min={inv_b1['D_min_kg']:.6f}"
    )

    # 4. CS1b - Scenario B2
    sim_b2 = runner.simulate(
        "cs1b_b2", models["CS1b"], extra_mod="x0 = -0.6, v0 = -1.5", stop_time=2.0, intervals=2000, tolerance=tolerance
    )
    rows_b2 = load_mat(sim_b2["result_file"]) if sim_b2["success"] else []
    inv_b2 = check_common_invariants(
        rows_b2, expect_refusal=True, expected_stop=None, vel_col="v_x", mu_s=0.5, mu_k=0.4, req_cols=CS1B_COLS
    )
    inv_b2["D_min_kg"] = finite_min(r["D"] for r in rows_b2)
    inv_b2["D0_kg"] = rows_b2[0]["D"]
    inv_b2["D_end_kg"] = rows_b2[-1]["D"]
    inv_b2["refusedWellPosedness"] = bool(round(rows_b2[-1]["refusedWellPosedness"]))
    inv_b2["D_ok"] = math.isfinite(inv_b2["D_min_kg"]) and inv_b2["D_min_kg"] > 0.0 and not inv_b2["refusedWellPosedness"]
    inv_b2["refusedNormal"] = bool(round(rows_b2[-1]["refusedNormal"]))
    inv_b2["refusal_msg_ok"] = "lift-off" in sim_b2["sim_msg"].lower()
    inv_b2["sim_zero_warnings"] = sim_b2["sim_err"] == ""
    inv_b2["all_ok"] = (
        inv_b2["all_ok"] and inv_b2["D_ok"] and inv_b2["refusedNormal"]
        and inv_b2["refusal_msg_ok"] and inv_b2["sim_zero_warnings"]
    )
    ev_b2 = extract_mode_events(
        rows_b2, ["x", "v_x", "a_x", "beta", "ell", "T", "N", "f_friction", "y_M", "v_M", "D", "frictionMode", "isLocked"]
    )
    orc_b2 = compare_against_oracles(
        "CS1b_B2", rows_b2, ev_b2, runner=runner, exe=sim_b2["exe"], main_step=0.001
    )
    export_csv(export_dir / "cs1b_b2.csv", rows_b2, CS1B_COLS)
    report["scenarios"]["CS1b_B2"] = {
        "model": f"{models['CS1b']}(x0=-0.6, v0=-1.5)",
        "success": sim_b2["success"],
        "sim_msg": sim_b2["sim_msg"],
        "sim_err": sim_b2["sim_err"],
        "invariants": inv_b2,
        "events": ev_b2,
        "final_state": {c: rows_b2[-1][c] for c in CS1B_COLS},
        "oracle_comparison": orc_b2,
    }
    all_passed = all_passed and sim_b2["success"] and inv_b2["all_ok"] and orc_b2["ok"]
    print(
        f"[scenario]   CS1b_B2: inv={inv_b2['all_ok']} oracle={orc_b2['ok']} "
        f"({orc_b2['n_passed']}/{orc_b2['n_checkpoints']}, worst_ratio={orc_b2['worst_tol_ratio']:.3f}) "
        f"t_ref={inv_b2['t_refusal']:.6f} D_min={inv_b2['D_min_kg']:.6f}"
    )

    # 5. CS1c initialization-refusal scenarios (CS1c-init required, CS1c-singular optional probe)
    v_sing = -math.sqrt(0.2 * 9.81 * 0.725) / 0.8
    cs1c_cases = [
        (
            "CS1c_init",
            "m_block = 0.2, M_hang = 1.0, mu_s = 2.0, mu_k = 2.0, x0 = -0.6091218365521842, v0 = -0.1, animate = false",
            "m_block=0.2,M_hang=1.0,mu_s=2.0,mu_k=2.0,x0=-0.6091218365521842,v0=-0.1",
            True,
        ),
        (
            "CS1c_init_posN_branch",
            "m_block = 0.2, M_hang = 1.0, mu_s = 2.0, mu_k = 2.0, x0 = -0.6091218365521842, v0 = -0.1, friction(fn(start = 0.2)), animate = false",
            "",
            True,
        ),
        (
            "CS1c_singular",
            f"m_block = 0.6, M_hang = 1.0, mu_s = 2.0, mu_k = 2.0, x0 = -0.475, v0 = {v_sing:.16f}, animate = false",
            f"m_block=0.6,M_hang=1.0,mu_s=2.0,mu_k=2.0,x0=-0.475,v0={v_sing:.16f}",
            True,
        ),
    ]
    for label, mod, ov_str, required in cs1c_cases:
        sim_c = runner.simulate(label.lower(), models["CS1b"], extra_mod=mod, stop_time=2.0, intervals=200, tolerance=tolerance)
        txt = (sim_c["sim_msg"] + "\n" + sim_c["sim_err"]).lower()
        refused_init = (not sim_c["success"]) and ("during initialization at time 0.000000" in txt) and ("well-posedness" in txt) and ("d <= 0" in txt)
        entry_c: dict[str, Any] = {
            "required": required,
            "compiled_ok": refused_init,
            "compiled_msg": sim_c["sim_msg"][:700],
            "compiled_err": sim_c["sim_err"],
        }
        ok_c = refused_init
        if ov_str and sim_b1["exe"] is not None:
            ov_c = runner.run_override(sim_b1["exe"], f"{label.lower()}_ov", ov_str)
            ov_txt = (ov_c["stdout"] + "\n" + ov_c["stderr"]).lower()
            ov_refused = (not ov_c["success"]) and ("during initialization at time 0.000000" in ov_txt) and ("well-posedness" in ov_txt) and ("d <= 0" in ov_txt)
            entry_c["override_ok"] = ov_refused
            entry_c["override_stdout"] = ov_c["stdout"][:700]
            ok_c = ok_c and ov_refused
        entry_c["ok"] = ok_c
        report["cs1c"][label] = entry_c
        if required:
            all_passed = all_passed and ok_c
        print(f"[cs1c]       {label:22s}: ok={ok_c} compiled={refused_init} override={entry_c.get('override_ok', 'n/a')}")

    # 6. CS2 - Scenario C1 (0..0.8 s)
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
    ev_c1 = extract_mode_events(
        rows_c1, ["x_p", "v_p", "x_c", "v_c", "s", "omega", "u", "f_friction", "T", "N", "y_h", "frictionMode", "isLocked"]
    )
    orc_c1 = compare_against_oracles(
        "CS2_C1", rows_c1, ev_c1, runner=runner, exe=sim_c1["exe"], main_step=0.001
    )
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
        "oracle_comparison": orc_c1,
    }
    all_passed = all_passed and sim_c1["success"] and inv_c1["all_ok"] and orc_c1["ok"]
    print(
        f"[scenario]   CS2_C1 : inv={inv_c1['all_ok']} oracle={orc_c1['ok']} "
        f"({orc_c1['n_passed']}/{orc_c1['n_checkpoints']}, worst_ratio={orc_c1['worst_tol_ratio']:.3f}) "
        f"t_roll={inv_c1['t_roll']:.6f}"
    )

    # 7. CS2 - Scenario C2 (0..2.0 s, edge refusal)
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
    ev_c2 = extract_mode_events(
        rows_c2, ["x_p", "v_p", "x_c", "v_c", "s", "omega", "u", "f_friction", "T", "N", "y_h", "frictionMode", "isLocked"]
    )
    orc_c2 = compare_against_oracles(
        "CS2_C2", rows_c2, ev_c2, runner=runner, exe=sim_c2["exe"], main_step=0.001
    )
    export_csv(export_dir / "cs2_c2.csv", rows_c2, CS2_COLS)
    report["scenarios"]["CS2_C2"] = {
        "model": models["CS2"],
        "success": sim_c2["success"],
        "sim_msg": sim_c2["sim_msg"],
        "sim_err": sim_c2["sim_err"],
        "invariants": inv_c2,
        "events": ev_c2,
        "final_state": {c: rows_c2[-1][c] for c in CS2_COLS},
        "oracle_comparison": orc_c2,
    }
    all_passed = all_passed and sim_c2["success"] and inv_c2["all_ok"] and orc_c2["ok"]
    print(
        f"[scenario]   CS2_C2 : inv={inv_c2['all_ok']} oracle={orc_c2['ok']} "
        f"({orc_c2['n_passed']}/{orc_c2['n_checkpoints']}, worst_ratio={orc_c2['worst_tol_ratio']:.3f}) "
        f"t_ref={inv_c2['t_refusal']:.6f}"
    )

    # 8. Controls: animate=false invariance (all 3 models), warm -override parity (B2 from B1 exe), fail-closed stopOnRefusal=false
    for tag, cls, rows_on, cols, stop_t, n_int in [
        ("CS1a_anim", models["CS1a"], rows_cs1a, ["s", "v_s", "T", "N", "f_friction", "energyBudget"], 6.0, 3000),
        ("CS1b_anim", models["CS1b"], rows_b1, ["x", "v_x", "beta", "T", "N", "f_friction", "D", "energyBudget"], 2.0, 2000),
        ("CS2_anim", models["CS2"], rows_c1, ["x_p", "v_p", "x_c", "v_c", "s", "omega", "T", "energyBudget"], 0.8, 800),
    ]:
        sim_off = runner.simulate(tag.lower(), cls, extra_mod="animate = false", stop_time=stop_t, intervals=n_int, tolerance=tolerance)
        rows_off = load_mat(sim_off["result_file"]) if sim_off["success"] else []
        ok_a, diff_a, msg_a = compare_histories(rows_off, rows_on, cols, diff_tol=1e-7)
        report["controls"][tag] = {"ok": ok_a, "max_diff": diff_a, "msg": msg_a}
        all_passed = all_passed and ok_a
        print(f"[control]    {tag:10s}: ok={ok_a} max_diff={diff_a:.2e} ({msg_a})")

    if sim_b1["exe"] is None:
        report["controls"]["CS1b_B2_warm_override"] = {"ok": False, "msg": "missing executable"}
        all_passed = False
    else:
        ov_b2 = runner.run_override(sim_b1["exe"], "cs1b_b2_warm", "x0=-0.6,v0=-1.5")
        rows_b2_warm = load_mat(ov_b2["result_file"]) if ov_b2["success"] else []
        ok_w, diff_w, msg_w = compare_histories(rows_b2_warm, rows_b2, ["x", "v_x", "T", "N", "f_friction", "D", "energyBudget"])
        report["controls"]["CS1b_B2_warm_override"] = {"ok": ok_w, "max_diff": diff_w, "msg": msg_w}
        all_passed = all_passed and ok_w
        print(f"[control]    CS1b_warm : ok={ok_w} max_diff={diff_w:.2e} ({msg_w})")

    for tag, cls, stop_t, phrase in [
        ("CS1b_B1_fail_closed", models["CS1b"], 2.0, "normal force became non-positive"),
        ("CS2_C2_fail_closed", models["CS2"], 2.0, "exited finite plank"),
    ]:
        sim_fc = runner.simulate(tag.lower(), cls, extra_mod="stopOnRefusal = false, animate = false", stop_time=stop_t, intervals=500, tolerance=tolerance)
        txt = (sim_fc["sim_msg"] + "\n" + sim_fc["sim_err"]).lower()
        aborted = not sim_fc["success"]
        has_phrase = phrase in txt
        ok_fc = aborted and has_phrase
        report["controls"][tag] = {"ok": ok_fc, "aborted": aborted, "has_phrase": has_phrase, "sim_msg": sim_fc["sim_msg"][:600]}
        all_passed = all_passed and ok_fc
        print(f"[control]    {tag:20s}: ok={ok_fc} aborted={aborted} has_phrase={has_phrase}")

    report["all_passed"] = all_passed
    (export_dir / "phase2b_results.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def run_self_test(workdir: Path) -> int:
    """Replay Pro's five corruptions plus a single unmatched spike on native MATs."""
    def history(tag):
        return load_mat(workdir / f"{tag}_res.mat")

    checks = []

    def rejected(label, valid, msg, reason):
        passed = not valid and reason in msg
        checks.append(passed)
        print(f"[{'PASS' if passed else 'FAIL'}] {label}: {msg}")

    for tag, peer_tag, col, lo, hi, tol in [
        ("cs1a_anim", "cs1a", "s", 0.35, 0.55, 1e-7),
        ("cs1b_b2_warm", "cs1b_b2", "v_x", 0.15, 0.30, 1e-10),
    ]:
        rows, peer = history(tag), history(peer_tag)
        baseline, _, msg = compare_histories(rows, peer, [col], diff_tol=tol)
        if not baseline:
            print(f"Invalid {tag} baseline: {msg}")
            return 1
        removed = [r for r in rows if not lo < r["time"] < hi]
        shifted = [
            {**r, "time": r["time"] + 2e-6, col: r[col] + 100} if lo < r["time"] < hi else r
            for r in rows
        ]
        for name, malformed, reason in [
            ("removed interval", removed, "time-grid gap"),
            ("shifted corrupt interval", shifted, "matched timestamp interior gap"),
        ]:
            valid, _, msg = compare_histories(malformed, peer, [col], diff_tol=tol)
            rejected(f"{tag} {name}", valid, msg, reason)
        if tag == "cs1a_anim":
            # The interval shift trips the matched-grid guard before interpolation.
            idx = next(i for i, r in enumerate(rows) if r["time"] > lo)
            spike = rows.copy()
            spike[idx] = shifted[idx]
            valid, _, msg = compare_histories(spike, peer, [col], diff_tol=tol)
            rejected("isolated unmatched spike", valid, msg, "corrupts 's'")

    rows = history("cs2_c2")
    def c2_invariants(rows):
        return check_common_invariants(rows, expect_refusal=True, expected_stop=None,
                                       vel_col="u", mu_s=0.30, mu_k=0.25, req_cols=CS2_COLS)
    if not c2_invariants(rows)["all_ok"]:
        print("Invalid cs2_c2 baseline")
        return 1
    inv = c2_invariants([r for r in rows if not 0.35 < r["time"] < 0.55])
    rejected("cs2_c2 removed interval", inv["all_ok"], inv["traj_msg"], "time-grid gap")
    print(f"Self-tests passed: {sum(checks)}/{len(checks)}")
    return int(not all(checks))


def main() -> int:
    ap = argparse.ArgumentParser(description="Sollab Phase 2B qualification & oracle comparison")
    ap.add_argument("--omc", type=Path, default=DEFAULT_OMC_128)
    ap.add_argument("--appdata", type=Path, default=DEFAULT_APPDATA_128)
    ap.add_argument("--planar", type=Path, default=DEFAULT_PLANAR)
    ap.add_argument("--sollab", type=Path, default=DEFAULT_SOLLAB)
    ap.add_argument(
        "--workdir",
        type=Path,
        default=None,
    )
    ap.add_argument(
        "--export-dir",
        type=Path,
        default=None,
    )
    ap.add_argument("--tolerance", type=float, default=1e-11)
    ap.add_argument("--self-test", action="store_true", help="Test malformed histories from retained --workdir MATs (no OMC)")
    args = ap.parse_args()
    if args.self_test:
        if args.workdir is None:
            ap.error("--self-test requires --workdir with retained native results")
        try:
            return run_self_test(args.workdir)
        except FileNotFoundError as exc:
            ap.error(str(exc))
    args.sollab = args.sollab.resolve()
    if not args.sollab.is_file():
        ap.error(f"missing Sollab package file: {args.sollab}")

    if args.workdir is None or args.export_dir is None:
        scratch = Path(tempfile.mkdtemp(prefix="sollab-phase2b-"))
        args.workdir = args.workdir or scratch / "work"
        args.export_dir = args.export_dir or scratch / "exports"
    appdata = args.appdata if args.appdata and args.appdata.exists() else None
    runner = OMCRunner(args.omc, args.planar, args.sollab, args.workdir, appdata=appdata)
    print(f"Running Sollab Phase 2B qualification on {runner.version}")
    report = run_suite(runner, args.export_dir, tolerance=args.tolerance)
    print(f"\nExported JSON + CSVs to: {args.export_dir}")
    print(f"OVERALL PASS: {report['all_passed']}")
    return 0 if report["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
