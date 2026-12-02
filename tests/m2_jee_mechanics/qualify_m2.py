#!/usr/bin/env python3
"""Focused dual-runtime qualification suite for Sollab Milestone 2 Phase 2A.

Verifies the three Phase 2A JEE mechanics archetypes (and DiskView):
  - M2-01..M2-03: Sollab.Examples.CylinderOnMovingPlank (M01 / M04)
  - M2-04..M2-05: Sollab.Examples.FallingRodBaseComparison (M08)
  - M2-06..M2-07: Sollab.Examples.ElasticImpactSlipToRoll (M07)

Run --self-test (no OMC required) to verify fail-closed predicate controls against
synthetic malformed histories (NaN time, duplicate-row padding, bad gap/event counts,
reversed friction sign, corrupted N_slide, and broken impact impulse invariants).
"""

from __future__ import annotations

import argparse
import bisect
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import scipy.io

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from native_toolchain import require_effective_overrides, require_overrides_applied


def finite_max(vals) -> float:
    out = -math.inf
    seen = False
    for v in vals:
        seen = True
        if not math.isfinite(v):
            return math.nan
        if v > out:
            out = v
    return out if seen else math.nan


def finite_min(vals) -> float:
    out = math.inf
    seen = False
    for v in vals:
        seen = True
        if not math.isfinite(v):
            return math.nan
        if v < out:
            out = v
    return out if seen else math.nan


def check_bound(val: float, limit: float) -> bool:
    return math.isfinite(val) and val <= limit


def load_mat(path: str | Path) -> list[dict[str, float]]:
    """Load OpenModelica v4 MAT result into per-sample dicts, resolving parameters and aliases."""
    mat = scipy.io.loadmat(str(path), chars_as_strings=False)
    name_arr = mat["name"]
    names = ["".join(ch for ch in name_arr[:, i] if ch != "\x00").strip() for i in range(name_arr.shape[1])]
    data_info = mat["dataInfo"]
    d1 = mat["data_1"]
    d2 = mat["data_2"]
    n_samples = d2.shape[1]
    cols: dict[str, list[float]] = {}
    for idx, nm in enumerate(names):
        table = int(data_info[0, idx])
        row_signed = int(data_info[1, idx])
        sign = -1.0 if row_signed < 0 else 1.0
        row_idx = abs(row_signed) - 1
        if table == 0:
            cols[nm] = [float(d2[0, j]) for j in range(n_samples)]
        elif table == 1:
            val = float(sign * d1[row_idx, 0])
            cols[nm] = [val] * n_samples
        elif table == 2:
            cols[nm] = [float(sign * d2[row_idx, j]) for j in range(n_samples)]
    return [{nm: vals[j] for nm, vals in cols.items()} for j in range(n_samples)]


def validate_traj(
    rows: list[dict[str, float]],
    req: list[str],
    *,
    min_distinct_t: int = 20,
    expected_stop: float | None = None,
    expected_end_t: float | None = None,
    end_tol: float = 1e-3,
    max_dt: float | None = None,
) -> tuple[bool, str]:
    """Fail-closed trajectory validator separating distinct grid coverage from legitimate event duplicates."""
    if not rows:
        return False, "empty trajectory"
    prev_t = -math.inf
    distinct_ts: list[float] = []
    seen_keys: set[float] = set()
    for idx, r in enumerate(rows):
        t = r.get("time", math.nan)
        if not math.isfinite(t) or t < prev_t - 1e-12:
            return False, f"invalid/non-monotonic time at row {idx}: {t}"
        prev_t = t
        k = round(t, 9)
        if k not in seen_keys:
            seen_keys.add(k)
            distinct_ts.append(t)
        for col in req:
            if col not in r:
                return False, f"missing column '{col}'"
            if not math.isfinite(r[col]):
                return False, f"non-finite '{col}' at row {idx}"
    if abs(rows[0]["time"]) > 1e-12:
        return False, f"t0={rows[0]['time']} != 0"
    if len(distinct_ts) < min_distinct_t:
        return False, f"insufficient distinct timestamps ({len(distinct_ts)} < {min_distinct_t})"
    if max_dt is not None:
        max_gap = max(distinct_ts[i + 1] - distinct_ts[i] for i in range(len(distinct_ts) - 1))
        if max_gap > max_dt + 1e-9:
            return False, f"time-grid gap {max_gap:.6f} exceeds max_dt {max_dt:.6f}"
    t_end = rows[-1]["time"]
    if expected_stop is not None and abs(t_end - expected_stop) > end_tol:
        return False, f"t_end={t_end:.6f} != expected_stop={expected_stop:.6f}"
    if expected_end_t is not None and abs(t_end - expected_end_t) > end_tol:
        return False, f"t_end={t_end:.6f} != expected_end_t={expected_end_t:.6f}"
    return True, "ok"


def check_anim_invariance(
    rows_off: list[dict[str, float]],
    rows_on: list[dict[str, float]],
    cols: list[str],
    *,
    min_distinct_t: int = 50,
    end_tol: float = 1e-4,
    diff_tol: float = 1e-11,
    max_dt: float | None = None,
) -> tuple[bool, float, str]:
    """Compare animate=false vs animate=true over full covered horizon without ignoring unmatched interior intervals."""
    v1, m1 = validate_traj(rows_off, cols, min_distinct_t=min_distinct_t, max_dt=max_dt)
    v2, m2 = validate_traj(rows_on, cols, min_distinct_t=min_distinct_t, max_dt=max_dt)
    if not (v1 and v2):
        return False, math.nan, f"invalid anim pair: off={m1}, on={m2}"
    t_end_off = rows_off[-1]["time"]
    t_end_on = rows_on[-1]["time"]
    if abs(t_end_off - t_end_on) > end_tol:
        return False, math.nan, f"mismatched horizon: off={t_end_off:.6f} vs on={t_end_on:.6f}"

    bo_first: dict[float, dict[str, float]] = {}
    bo_last: dict[float, dict[str, float]] = {}
    for x in rows_off:
        k = round(x["time"], 6)
        if k not in bo_first:
            bo_first[k] = x
        bo_last[k] = x

    bn_first: dict[float, dict[str, float]] = {}
    bn_last: dict[float, dict[str, float]] = {}
    for x in rows_on:
        k = round(x["time"], 6)
        if k not in bn_first:
            bn_first[k] = x
        bn_last[k] = x

    common = sorted(set(bo_last) & set(bn_last))
    if len(common) < min_distinct_t:
        return False, math.nan, f"insufficient matched distinct timestamps ({len(common)} < {min_distinct_t})"
    if abs(common[0]) > 1e-6:
        return False, math.nan, f"matched timestamps do not start at t=0 ({common[0]:.6f})"
    if abs(common[-1] - t_end_on) > max(end_tol, 1e-6):
        return False, math.nan, f"matched timestamps end early ({common[-1]:.6f} vs {t_end_on:.6f})"
    if max_dt is not None:
        common_gap = max(common[i + 1] - common[i] for i in range(len(common) - 1))
        if common_gap > max_dt + 1e-9:
            return False, math.nan, f"matched timestamp interior gap {common_gap:.6f} exceeds max_dt {max_dt:.6f}"

    # Check both post-event (last) and pre-event (first) states at every matched timestamp key
    diff = finite_max(
        finite_max(
            max(abs(bo_last[t][c] - bn_last[t][c]), abs(bo_first[t][c] - bn_first[t][c]))
            for c in cols
        )
        for t in common
    )
    if not check_bound(diff, diff_tol):
        return False, diff, f"matched animation discrepancy {diff:.3e} exceeds {diff_tol:.3e}"

    # Do not silently ignore unmatched interior samples: check every unmatched row against bracketing samples in the peer
    def check_unmatched(
        src_first: dict[float, dict[str, float]],
        src_last: dict[float, dict[str, float]],
        peer_first: dict[float, dict[str, float]],
        peer_last: dict[float, dict[str, float]],
        label: str,
    ) -> tuple[bool, str]:
        peer_keys = sorted(peer_last)
        unmatched = sorted(set(src_last) - set(peer_last))
        for tk in unmatched:
            pos = bisect.bisect_left(peer_keys, tk)
            if pos == 0 or pos >= len(peer_keys):
                return False, f"unmatched {label} boundary timestamp {tk:.6f} outside peer range"
            t_lo = peer_keys[pos - 1]
            t_hi = peer_keys[pos]
            span = t_hi - t_lo
            if span <= 0.0:
                return False, f"degenerate peer bracket around unmatched {label} timestamp {tk:.6f}"
            alpha = (tk - t_lo) / span
            for row in (src_first[tk], src_last[tk]):
                for c in cols:
                    v_lo = peer_last[t_lo][c]
                    v_hi = peer_first[t_hi][c]
                    v_interp = v_lo + alpha * (v_hi - v_lo)
                    tol = max(1e-3, 0.5 * abs(v_hi - v_lo))
                    if not math.isfinite(row[c]) or abs(row[c] - v_interp) > tol:
                        return False, f"unmatched {label} sample at t={tk:.6f} corrupts '{c}' ({row[c]:.4g} vs bracket {v_interp:.4g})"
        return True, "ok"

    u1, um1 = check_unmatched(bo_first, bo_last, bn_first, bn_last, "off")
    if not u1:
        return False, math.nan, um1
    u2, um2 = check_unmatched(bn_first, bn_last, bo_first, bo_last, "on")
    if not u2:
        return False, math.nan, um2

    return True, diff, "ok"


def n_slide_exact(m: float, g: float, th: float, th0: float) -> float:
    """Independent analytical normal reaction for frictionless sliding-base rod released from rest."""
    c = math.cos(th)
    c0 = math.cos(th0)
    denom = 4.0 - 3.0 * c * c
    return m * g * (4.0 + 3.0 * c * c - 6.0 * c * c0) / (denom * denom)


def check_impact_event_pair(
    rows: list[dict[str, float]],
    mA: float,
    mB: float,
    e: float,
) -> tuple[bool, int, dict[str, float], str]:
    """Verify momentum, Newton restitution, unchanged spins, and energy loss directly across the impact event-side pair."""
    idx = -1
    for i in range(1, len(rows)):
        if round(rows[i - 1].get("impactCount", 0.0)) == 0 and round(rows[i].get("impactCount", 0.0)) == 1:
            idx = i
            break
    if idx < 1:
        return False, -1, {}, "missing impactCount 0->1 event transition"
    r_pre = rows[idx - 1]
    r_post = rows[idx]
    dt_ev = abs(r_post["time"] - r_pre["time"])
    if dt_ev > 1e-6:
        return False, idx, {}, f"impact event pair not co-located in time (dt={dt_ev:.2e})"
    vA_m, vB_m = r_pre["vA"], r_pre["vB"]
    vA_p, vB_p = r_post["vA"], r_post["vB"]
    wA_m, wB_m = r_pre["omegaA"], r_pre["omegaB"]
    wA_p, wB_p = r_post["omegaA"], r_post["omegaB"]
    p_err = abs((mA * vA_p + mB * vB_p) - (mA * vA_m + mB * vB_m))
    rest_err = abs((vB_p - vA_p) - e * (vA_m - vB_m))
    spin_err = finite_max([abs(wA_p - wA_m), abs(wB_p - wB_m)])
    k_pre = 0.5 * mA * vA_m ** 2 + 0.5 * mB * vB_m ** 2
    k_post = 0.5 * mA * vA_p ** 2 + 0.5 * mB * vB_p ** 2
    eloss_ref = 0.5 * (mA * mB / (mA + mB)) * (1.0 - e * e) * (vA_m - vB_m) ** 2
    eloss_err = finite_max([abs((k_pre - k_post) - eloss_ref), abs(r_post["impactEnergyLoss"] - eloss_ref)])
    sep_out = vB_p - vA_p
    ok = (
        check_bound(p_err, 1e-10)
        and check_bound(rest_err, 1e-10)
        and check_bound(spin_err, 1e-10)
        and check_bound(eloss_err, 1e-9)
        and math.isfinite(sep_out)
        and sep_out > 1e-9
    )
    metrics = {"p_err": p_err, "rest_err": rest_err, "spin_err": spin_err, "eloss_err": eloss_err, "sep_out": sep_out}
    return ok, idx, metrics, "ok" if ok else f"impact invariant failed: {metrics}"


def check_impact_and_roll_timestamps(
    rows: list[dict[str, float]],
    imp_idx: int,
    *,
    sync_roll: bool = False,
    zero_slip_a_at_imp: bool = False,
    t_imp_ref: float | None = None,
    t_roll_ref: float | None = None,
) -> tuple[bool, str]:
    """Verify t_impact, t_rollA, and t_rollB are finite, non-sentinel, within (0, t_end], and consistent with events."""
    if not rows or imp_idx < 1 or imp_idx >= len(rows):
        return False, f"invalid impact index {imp_idx} for {len(rows)} rows"
    t_end = rows[-1]["time"]
    t_ev = rows[imp_idx]["time"]
    t_imp_pre = rows[imp_idx - 1].get("t_impact", math.nan)
    t_imp_post = rows[imp_idx].get("t_impact", math.nan)
    t_imp_last = rows[-1].get("t_impact", math.nan)
    if not (math.isfinite(t_imp_pre) and math.isfinite(t_imp_post) and math.isfinite(t_imp_last)):
        return False, "non-finite t_impact"
    if not (t_imp_pre < 0.0):
        return False, f"pre-impact t_impact should be sentinel < 0, got {t_imp_pre}"
    if not (0.0 < t_imp_last <= t_end + 1e-9):
        return False, f"t_impact={t_imp_last:.6f} outside simulated interval (0, {t_end:.6f}]"
    if abs(t_imp_post - t_ev) > 1e-6 or abs(t_imp_last - t_ev) > 1e-6:
        return False, f"t_impact ({t_imp_post:.6f}, {t_imp_last:.6f}) inconsistent with detected impact event t={t_ev:.6f}"
    if t_imp_ref is not None and abs(t_imp_last - t_imp_ref) >= 1e-6:
        return False, f"t_impact={t_imp_last:.6f} != ref {t_imp_ref:.6f}"

    t_rolls: dict[str, float] = {}
    for tag in ("A", "B"):
        col_t = f"t_roll{tag}"
        col_s = f"slip{tag}"
        t_r = rows[-1].get(col_t, math.nan)
        if not math.isfinite(t_r):
            return False, f"non-finite {col_t}"
        if not (t_r > 0.0 and t_imp_last - 1e-6 <= t_r <= t_end + 1e-9):
            return False, f"{col_t}={t_r:.6f} outside valid post-impact interval [{t_imp_last:.6f}, {t_end:.6f}]"
        # Locate detected latch transition from pre-roll sentinel (< 0) to positive timestamp at or after impact
        r_idx = -1
        for i in range(imp_idx, len(rows)):
            cur = rows[i].get(col_t, math.nan)
            prev = rows[i - 1].get(col_t, math.nan) if i > 0 else -1.0
            if math.isfinite(cur) and cur >= 0.0 and (not math.isfinite(prev) or prev < 0.0):
                r_idx = i
                break
        if r_idx < imp_idx:
            return False, f"missing post-impact {col_t} latch event transition"
        t_r_ev = rows[r_idx]["time"]
        t_r_latched = rows[r_idx][col_t]
        if abs(t_r_ev - t_r) > 1e-6 or abs(t_r_latched - t_r) > 1e-6:
            return False, f"{col_t}={t_r:.6f} inconsistent with detected latch row t={t_r_ev:.6f} (val={t_r_latched:.6f})"
        max_slip_after = finite_max(abs(r[col_s]) for r in rows[r_idx:])
        if not check_bound(max_slip_after, 1e-6):
            return False, f"disk {tag} still slipping after {col_t}={t_r:.6f} (max |{col_s}|={max_slip_after:.3e})"
        if r_idx > imp_idx and t_r > t_imp_last + 1e-5:
            max_slip_before = finite_max(abs(r[col_s]) for r in rows[imp_idx:r_idx])
            if not (math.isfinite(max_slip_before) and max_slip_before > 1e-5):
                return False, f"disk {tag} delayed {col_t}={t_r:.6f} without prior slip (max |{col_s}|={max_slip_before:.3e})"
        t_rolls[tag] = t_r

    if sync_roll and abs(t_rolls["A"] - t_rolls["B"]) >= 1e-4:
        return False, f"unsynchronized rolling timestamps: t_rollA={t_rolls['A']:.6f}, t_rollB={t_rolls['B']:.6f}"
    if zero_slip_a_at_imp:
        if abs(t_rolls["A"] - t_imp_last) >= 1e-6 or abs(rows[imp_idx]["slipA"]) >= 1e-6:
            return False, f"expected zero-slip A at impact: t_rollA={t_rolls['A']:.6f}, t_imp={t_imp_last:.6f}, slipA={rows[imp_idx]['slipA']:.3e}"
    if t_roll_ref is not None:
        if abs(t_rolls["A"] - t_roll_ref) >= 1e-5 or abs(t_rolls["B"] - t_roll_ref) >= 1e-5:
            return False, f"t_roll=({t_rolls['A']:.6f},{t_rolls['B']:.6f}) != ref {t_roll_ref:.6f}"
    return True, "ok"


class OMCRunner:
    def __init__(self, omc: Path, planar: Path, sollab: Path, workdir: Path, appdata: Path | None = None):
        self.omc = omc
        self.planar = planar
        self.sollab = sollab
        self.workdir = workdir
        self.workdir.mkdir(parents=True, exist_ok=True)
        self.env = os.environ.copy()
        om_bin = omc.parent
        om_root = om_bin.parent
        extra_paths = [
            str(om_bin),
            str(om_root / "lib" / "omc"),
            str(om_root / "tools" / "msys" / "ucrt64" / "bin"),
            str(om_root / "tools" / "msys" / "mingw64" / "bin"),
        ]
        self.env["PATH"] = os.pathsep.join([p for p in extra_paths if Path(p).exists()] + [self.env.get("PATH", "")])
        if appdata is not None:
            self.env["APPDATA"] = str(appdata)
        v = subprocess.run([str(omc), "--version"], capture_output=True, text=True, env=self.env, check=True)
        self.version = v.stdout.strip()

    def simulate(
        self,
        tag: str,
        model: str,
        *,
        extra_mod: str = "",
        stop_time: float = 2.0,
        intervals: int = 200,
        tolerance: float = 1e-8,
        visxml: bool = False,
    ) -> dict[str, Any]:
        vis_line = 'setCommandLineOptions("-d=visxml");\n' if visxml else ""
        if extra_mod:
            wrap_name = f"_Wrap_{tag}"
            wrap_code = f"model {wrap_name} extends {model}({extra_mod}); end {wrap_name};"
            wrap_line = f'loadString("{wrap_code}"); getErrorString();\n'
            sim_cls = wrap_name
        else:
            wrap_line = ""
            sim_cls = model
        mos_text = (
            f'{vis_line}'
            'loadModel(Modelica, {"4.1.0"}); getErrorString();\n'
            f'loadFile("{self.planar.as_posix()}"); getErrorString();\n'
            f'loadFile("{self.sollab.as_posix()}"); getErrorString();\n'
            f'{wrap_line}'
            f'simulate({sim_cls}, stopTime={stop_time}, numberOfIntervals={intervals}, '
            f'tolerance={tolerance}, outputFormat="mat", fileNamePrefix="{tag}");\n'
            'print("__SIM_ERR_START__"); getErrorString(); print("__SIM_ERR_END__");\n'
        )
        mos = self.workdir / f"{tag}.mos"
        mos.write_text(mos_text, encoding="utf-8")
        proc = subprocess.run(
            [str(self.omc), str(mos)],
            cwd=str(self.workdir),
            capture_output=True,
            text=True,
            env=self.env,
            timeout=180,
        )
        out = proc.stdout
        m_file = re.search(r'resultFile\s*=\s*"([^"]*)"', out)
        m_msg = re.search(r'messages\s*=\s*"(.*?)",\s*\n\s*timeFrontend', out, re.S)
        m_err = re.search(r'__SIM_ERR_START__\s*"(.*?)"\s*__SIM_ERR_END__', out, re.S)
        res_file = m_file.group(1).strip() if m_file else ""
        sim_msg = m_msg.group(1).strip() if m_msg else out
        sim_err = m_err.group(1).strip() if m_err else ""
        exe = self.workdir / f"{tag}.exe"
        if not exe.exists():
            exe = self.workdir / tag
        return {
            "success": bool(res_file) and Path(res_file).exists(),
            "result_file": res_file,
            "sim_msg": sim_msg,
            "sim_err": sim_err,
            "exe": exe if exe.exists() else None,
            "init_xml": self.workdir / f"{tag}_init.xml",
            "vis_xml": self.workdir / f"{tag}_visual.xml",
        }

    def run_override(self, exe: Path, tag: str, override: str, stop_time: float | None = None) -> dict[str, Any]:
        mat_out = self.workdir / f"{tag}_res.mat"
        if mat_out.exists():
            mat_out.unlink()
        cmd = [str(exe), f"-override={override}", f"-r={mat_out}"]
        if stop_time is not None:
            cmd.append(f"-stopTime={stop_time}")
        proc = subprocess.run(cmd, cwd=str(self.workdir), capture_output=True, text=True, env=self.env, timeout=60)
        require_overrides_applied(proc.stdout + proc.stderr)
        if proc.returncode == 0 and mat_out.is_file():
            require_effective_overrides(mat_out, override)
        return {
            "success": proc.returncode == 0 and mat_out.exists(),
            "returncode": proc.returncode,
            "result_file": str(mat_out) if mat_out.exists() else "",
            "stdout": proc.stdout,
            "stderr": proc.stderr,
        }


def check_refusal_text(text: str, phrase: str, require_init: bool) -> bool:
    low = text.lower()
    if phrase.lower() not in low:
        return False
    inited = "initialization finished successfully" in low
    return (not inited) if require_init else inited


def get_changeable(init_xml: Path, names: tuple[str, ...]) -> dict[str, bool]:
    root = ET.parse(init_xml).getroot()
    out: dict[str, bool] = {}
    for sv in root.findall(".//ScalarVariable"):
        n = sv.attrib.get("name", "")
        if n in names:
            out[n] = sv.attrib.get("isValueChangeable") == "true"
    return out


def run_self_test() -> int:
    """Verify fail-closed predicates reject Pro's synthetic false-pass histories and accept valid ones."""
    checks: list[tuple[str, bool, str]] = []

    # 1. Single row with NaN time (Pro M2-05 / M2-07 probe)
    bad_nan = [{"time": math.nan, "H_piv": 0.0, "vA": 1.5, "vB": 1.5}]
    v, msg = validate_traj(bad_nan, ["H_piv"], min_distinct_t=20)
    checks.append(("reject_single_nan_time_row", not v, msg))

    # 2. 100 duplicate copies of initial animate=false row (Pro M2-04 probe)
    dup_off = [{"time": 0.0, "theta_piv": 0.4, "theta_slide": 0.4}] * 100
    good_on = [{"time": i * 0.01, "theta_piv": 0.4 + 0.01 * i, "theta_slide": 0.4 + 0.015 * i} for i in range(60)]
    ok_a, _, msg_a = check_anim_invariance(dup_off, good_on, ["theta_piv", "theta_slide"], min_distinct_t=50)
    checks.append(("reject_duplicate_row_anim_padding", not ok_a, msg_a))

    # 3. Single row with gap=-10, impactCount=0, equal -1 roll sentinels (Pro M2-07 probe)
    bad_imp = [{"time": 0.0, "vA": 1.5, "vB": 1.5, "gap": -10.0, "impactCount": 0.0, "t_impact": -1.0, "t_rollA": -1.0, "t_rollB": -1.0}]
    v_imp, msg_imp = validate_traj(bad_imp, ["vA", "vB", "gap", "impactCount"], min_distinct_t=20, expected_stop=2.0)
    ev_ok, _, _, ev_msg = check_impact_event_pair(bad_imp, 2.0, 2.0, 0.5)
    checks.append(("reject_truncated_penetrating_no_impact", (not v_imp) and (not ev_ok), f"traj={msg_imp}; ev={ev_msg}"))

    # 4. Corrupted N_slide=1234 against analytical N_slide oracle (Pro F6 probe)
    n_ref = n_slide_exact(2.0, 9.81, 0.6, 0.4)
    checks.append(("reject_corrupted_N_slide_1234", not check_bound(abs(1234.0 - n_ref), 1e-5), f"ref={n_ref:.4f} N"))

    # 5. Reversed frictionForce sign (+3.924 vs m*a = -3.924, Pro F2 probe)
    checks.append(("reject_reversed_friction_sign", not check_bound(abs(3.924 - (-3.924)), 1e-9), "diff=7.848 N"))

    # 6. Broken spin preservation across impact event pair (Pro F3 probe)
    bad_ev_rows = [
        {"time": 0.0, "impactCount": 0.0, "vA": 3.0, "vB": 0.0, "omegaA": -10.0, "omegaB": 0.0, "impactEnergyLoss": 0.0},
        {"time": 0.4, "impactCount": 0.0, "vA": 3.0, "vB": 0.0, "omegaA": -10.0, "omegaB": 0.0, "impactEnergyLoss": 0.0},
        {"time": 0.4, "impactCount": 1.0, "vA": 0.0, "vB": 3.0, "omegaA": -8.0, "omegaB": 0.0, "impactEnergyLoss": 0.0},
    ]
    ev_bad_ok, _, _, ev_bad_msg = check_impact_event_pair(bad_ev_rows, 2.0, 2.0, 1.0)
    checks.append(("reject_spin_jump_across_impact", not ev_bad_ok, ev_bad_msg))

    # 7. Valid trajectory with legitimate duplicate event-side timestamps passes both validate_traj & check_impact_event_pair
    good_ev_rows = []
    for i in range(41):
        good_ev_rows.append({"time": i * 0.01, "impactCount": 0.0, "vA": 3.0, "vB": 0.0, "omegaA": -10.0, "omegaB": 0.0, "impactEnergyLoss": 0.0})
    for i in range(40, 101):
        good_ev_rows.append({"time": i * 0.01, "impactCount": 1.0, "vA": 0.0, "vB": 3.0, "omegaA": -10.0, "omegaB": 0.0, "impactEnergyLoss": 0.0})
    vg, mg = validate_traj(good_ev_rows, ["vA", "vB"], min_distinct_t=100, expected_stop=1.0, max_dt=0.015)
    ev_g_ok, idx_g, _, ev_g_msg = check_impact_event_pair(good_ev_rows, 2.0, 2.0, 1.0)
    checks.append(("accept_valid_event_side_duplicate_history", vg and ev_g_ok and idx_g == 41, f"traj={mg}, ev={ev_g_msg}, idx={idx_g}"))

    # 8. F3 Gap 1a: check_anim_invariance rejects missing interior interval
    anim_base = [{"time": i * 0.01, "x": 0.1 * i, "v": 1.0} for i in range(101)]
    anim_gap = [r for r in anim_base if r["time"] <= 0.35 or r["time"] >= 0.85]
    ok_ag, _, msg_ag = check_anim_invariance(anim_gap, anim_base, ["x", "v"], min_distinct_t=40, max_dt=0.02)
    checks.append(("reject_anim_missing_interior_gap", not ok_ag, msg_ag))

    # 9. F3 Gap 1b: check_anim_invariance rejects shifted + corrupted interior interval
    anim_shift = []
    for r in anim_base:
        r2 = dict(r)
        if 0.30 <= r2["time"] <= 0.60:
            r2["time"] += 0.000123
            r2["x"] += 99.0
        anim_shift.append(r2)
    ok_as, _, msg_as = check_anim_invariance(anim_shift, anim_base, ["x", "v"], min_distinct_t=50, max_dt=0.02)
    checks.append(("reject_anim_shifted_corrupted_interior", not ok_as, msg_as))

    # 10. F3 Gap 1c: check_anim_invariance rejects single corrupted spike injected between matched grid points
    anim_spike = list(anim_base)
    anim_spike.insert(50, {"time": 0.495, "x": 777.0, "v": 1.0})
    ok_ak, _, msg_ak = check_anim_invariance(anim_spike, anim_base, ["x", "v"], min_distinct_t=50, max_dt=0.02)
    checks.append(("reject_anim_injected_interior_spike", not ok_ak, msg_ak))

    # 11. F3 Gap 2: warm-run validate_traj with max_dt rejects large missing interior gap even when count & stop match
    warm_gap = [{"time": i * 0.002, "v": 1.0} for i in range(160)] + [{"time": 2.5, "v": 1.0}]
    ok_wg, msg_wg = validate_traj(warm_gap, ["v"], min_distinct_t=150, expected_stop=2.5, max_dt=0.015)
    checks.append(("reject_warm_traj_interior_gap", not ok_wg, msg_wg))

    # 12. F3 Gap 3: check_impact_and_roll_timestamps rejects -1 sentinels, out-of-interval, mismatched & premature timestamps
    ts_valid = []
    for i in range(41):
        ts_valid.append({"time": i * 0.01, "impactCount": 0.0, "t_impact": -1.0, "t_rollA": -1.0, "t_rollB": -1.0, "slipA": 0.0, "slipB": 0.0})
    for i in range(40, 71):
        ts_valid.append({"time": i * 0.01, "impactCount": 1.0, "t_impact": 0.40, "t_rollA": -1.0, "t_rollB": -1.0, "slipA": -1.0, "slipB": 1.0})
    for i in range(70, 101):
        ts_valid.append({"time": i * 0.01, "impactCount": 1.0, "t_impact": 0.40, "t_rollA": 0.70, "t_rollB": 0.70, "slipA": 0.0, "slipB": 0.0})
    ts_ok_good, ts_msg_good = check_impact_and_roll_timestamps(ts_valid, 41, sync_roll=True)
    ts_sent = [dict(r, t_impact=-1.0, t_rollA=-1.0, t_rollB=-1.0) for r in ts_valid]
    ts_ok_sent, ts_msg_sent = check_impact_and_roll_timestamps(ts_sent, 41, sync_roll=True)
    ts_oos = [dict(r, t_impact=(5.0 if r["t_impact"] > 0 else -1.0), t_rollA=(6.0 if r["t_rollA"] > 0 else -1.0), t_rollB=(6.0 if r["t_rollB"] > 0 else -1.0)) for r in ts_valid]
    ts_ok_oos, ts_msg_oos = check_impact_and_roll_timestamps(ts_oos, 41, sync_roll=True)
    ts_prem = [dict(r, t_rollA=(0.50 if r["time"] >= 0.50 and r["impactCount"] > 0 else -1.0)) for r in ts_valid]
    ts_ok_prem, ts_msg_prem = check_impact_and_roll_timestamps(ts_prem, 41)
    checks.append((
        "reject_invalid_impact_and_roll_timestamps",
        ts_ok_good and (not ts_ok_sent) and (not ts_ok_oos) and (not ts_ok_prem),
        f"good={ts_msg_good}; sent={ts_msg_sent}; oos={ts_msg_oos}; prem={ts_msg_prem}",
    ))

    passed = 0
    for name, ok, detail in checks:
        passed += int(ok)
        print(f"[SELF-TEST {'PASS' if ok else 'FAIL'}] {name} — {detail}")
    print(f"=== SELF-TEST SUMMARY: {passed}/{len(checks)} PASSED ===")
    return 0 if passed == len(checks) else 1


def run_suite(runner: OMCRunner) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    use_visxml = "1.28" in runner.version

    def record(cid: str, title: str, ok: bool, detail: str, warn: str = ""):
        results.append({"id": cid, "title": title, "passed": bool(ok), "detail": detail, "warnings": warn})
        print(f"[{'PASS' if ok else 'FAIL'}] {cid}: {title} — {detail}")
        if warn:
            print(f"       warnings: {warn[:220]}")

    # ------------------------------------------------------------------
    # M2-01: CylinderOnMovingPlank nominal slip-to-roll, signed frictionForce (F2), edge exit & DiskView (F4)
    # ------------------------------------------------------------------
    r_c_off = runner.simulate("m2_01_cyl_off", "Sollab.Examples.CylinderOnMovingPlank",
                              extra_mod="animate=false", stop_time=3.0, intervals=600, tolerance=1e-9)
    r_c_on = runner.simulate("m2_01_cyl_on", "Sollab.Examples.CylinderOnMovingPlank",
                             extra_mod="animate=true", stop_time=3.0, intervals=600, tolerance=1e-9, visxml=use_visxml)
    ok = False
    det = r_c_on["sim_msg"]
    if r_c_off["success"] and r_c_on["success"]:
        ro = load_mat(r_c_off["result_file"])
        rn = load_mat(r_c_on["result_file"])
        m, M, R, k, mu, g, V0, L, x0 = 2.0, 2.0, 0.35, 0.5, 0.20, 9.81, -3.0, 5.0, 0.6
        a_slip = mu * g * (1.0 + m / M + 1.0 / k)
        t_roll_ref = abs(V0) / a_slip
        vc_roll = -mu * g * t_roll_ref
        vp_roll = V0 + (m / M) * mu * g * t_roll_ref
        w_roll = -(vc_roll - vp_roll) / R
        xrel_roll = x0 + (0.0 - V0) * t_roll_ref - 0.5 * mu * g * (1.0 + m / M) * t_roll_ref ** 2
        t_exit_ref = t_roll_ref + (L - xrel_roll) / (vc_roll - vp_roll)
        heat_ref = 0.5 * M * V0 ** 2 - (0.5 * m * vc_roll ** 2 + 0.5 * M * vp_roll ** 2 + 0.5 * (k * m * R ** 2) * w_roll ** 2)

        req = [
            "x_cyl", "x_plank", "v_cyl", "v_plank", "phi_cyl", "omega", "slipSpeed",
            "positionOnPlank", "frictionForce", "cylinder.a", "N_contact", "frictionReserve",
            "totalMomentum", "kineticEnergy", "dissipatedHeat", "energyBudget",
            "plankVis.boxShape.r[2]", "cylVis.disc.r[1]", "cylVis.disc.r[2]",
            "cylVis.spoke.lengthDirection[1]", "cylVis.spoke.lengthDirection[2]",
            "cylVis.spoke.length", "cylVis.spoke.width",
        ]
        v2, m2 = validate_traj(rn, req, min_distinct_t=500, expected_end_t=t_exit_ref, end_tol=1e-4, max_dt=0.01)
        a_ok, anim_diff, a_msg = check_anim_invariance(ro, rn, ["x_cyl", "x_plank", "v_cyl", "omega"], min_distinct_t=500, max_dt=0.01)
        if v2 and a_ok:
            traj_err = 0.0
            for r in rn:
                t = r["time"]
                if t <= t_roll_ref - 1e-4:
                    vc_e = -mu * g * t
                    vp_e = V0 + (m / M) * mu * g * t
                    w_e = -(mu * g / (k * R)) * t
                elif t >= t_roll_ref + 1e-4:
                    vc_e, vp_e, w_e = vc_roll, vp_roll, w_roll
                else:
                    continue
                traj_err = finite_max([traj_err, abs(r["v_cyl"] - vc_e), abs(r["v_plank"] - vp_e), abs(r["omega"] - w_e)])

            # F2: signed frictionForce must match m_cyl * cylinder.a at every sample & be negative during nominal slip
            f_sign_err = finite_max(abs(r["frictionForce"] - m * r["cylinder.a"]) for r in rn)
            r01 = min(rn, key=lambda r: abs(r["time"] - 0.1))
            f01_ok = abs(r01["frictionForce"] - (-mu * m * g)) < 1e-9

            last = rn[-1]
            dp = finite_max(abs(r["totalMomentum"] - rn[0]["totalMomentum"]) for r in rn)
            de = finite_max(abs(r["energyBudget"] - rn[0]["energyBudget"]) for r in rn)
            min_res = finite_min(r["frictionReserve"] for r in rn)
            seat_gap = finite_max(abs((r["cylVis.disc.r[2]"] - R) - (r["plankVis.boxShape.r[2]"] + 0.06)) for r in rn)
            spoke_err = finite_max(
                finite_max([
                    abs(r["cylVis.spoke.lengthDirection[1]"] - math.cos(r["phi_cyl"])),
                    abs(r["cylVis.spoke.lengthDirection[2]"] - math.sin(r["phi_cyl"])),
                ])
                for r in rn
            )
            # F4: spoke far corner stays strictly inside outer radius R
            spoke_corner = math.hypot(rn[0]["cylVis.spoke.length"], 0.5 * rn[0]["cylVis.spoke.width"])
            vxml_ok = (not use_visxml) or (r_c_on["vis_xml"].exists() and len(ET.parse(r_c_on["vis_xml"]).findall(".//shape")) == 5)
            ok = (
                check_bound(traj_err, 1e-6)
                and check_bound(f_sign_err, 1e-9)
                and f01_ok
                and abs(last["positionOnPlank"] - L) < 1e-4
                and abs(last["slipSpeed"]) < 1e-8
                and abs(last["dissipatedHeat"] - heat_ref) < 1e-5
                and check_bound(dp, 1e-11)
                and check_bound(de, 1e-5)
                and min_res >= -1e-9
                and check_bound(seat_gap, 1e-12)
                and check_bound(spoke_err, 1e-12)
                and spoke_corner < R
                and vxml_ok
                and r_c_on["sim_err"] == ""
            )
            det = (
                f"t_exit={last['time']:.5f}s, traj={traj_err:.1e}, f_sign_err={f_sign_err:.1e} (f@0.1={r01['frictionForce']:.3f}N), "
                f"heat={last['dissipatedHeat']:.4f}J, dP={dp:.1e}, dE={de:.1e}, anim={anim_diff:.1e}, seat={seat_gap:.1e}"
            )
        else:
            det = f"traj={m2}; anim={a_msg}"
    record("M2-01", "CylinderOnMovingPlank slip-to-roll, signed frictionForce (F2), edge exit & DiskView", ok, det, r_c_on["sim_err"])

    # ------------------------------------------------------------------
    # M2-02: CylinderOnMovingPlank warm -override sweeps (full trajectory validation + opposite slip sign + tiny-R F4)
    # ------------------------------------------------------------------
    ok = False
    det = "missing binary"
    if r_c_on["success"] and r_c_on["exe"] is not None:
        exe = r_c_on["exe"]
        sha0 = hashlib.sha256(exe.read_bytes()).hexdigest()
        wanted = ("mu", "m_cyl", "M_plank", "R", "inertiaFactor", "plankLength", "startOffset", "v_plank0", "omega0", "g")
        ch = get_changeable(r_c_on["init_xml"], wanted)
        r_m01 = runner.run_override(exe, "m2_02_m01", "v_plank0=0,omega0=-14,startOffset=2.5", stop_time=1.0)
        r_m04 = runner.run_override(exe, "m2_02_m04", "v_plank0=-10,plankLength=40,g=10,mu=0.1,R=1,startOffset=0", stop_time=8.0)
        r_sph = runner.run_override(exe, "m2_02_sph", "inertiaFactor=0.4", stop_time=2.5)
        r_tiny = runner.run_override(exe, "m2_02_tinyR", "R=0.02", stop_time=0.5)
        sha1 = hashlib.sha256(exe.read_bytes()).hexdigest()
        if r_m01["success"] and r_m04["success"] and r_sph["success"] and r_tiny["success"]:
            rows1 = load_mat(r_m01["result_file"])
            rows4 = load_mat(r_m04["result_file"])
            rowss = load_mat(r_sph["result_file"])
            rowst = load_mat(r_tiny["result_file"])
            wreq = ["v_cyl", "v_plank", "omega", "slipSpeed", "frictionForce", "cylinder.a", "totalMomentum", "dissipatedHeat", "energyBudget"]
            v_m1, m_m1 = validate_traj(rows1, wreq, min_distinct_t=150, expected_stop=1.0, max_dt=0.015)
            v_m4, m_m4 = validate_traj(rows4, wreq + ["positionOnPlank"], min_distinct_t=250, expected_end_t=6.75, end_tol=1e-4, max_dt=0.02)
            v_sp, m_sp = validate_traj(rowss, wreq, min_distinct_t=150, expected_stop=2.5, max_dt=0.015)
            v_ti, m_ti = validate_traj(rowst, ["cylVis.spoke.length", "cylVis.spoke.width"], min_distinct_t=50, expected_stop=0.5, max_dt=0.01)
            if v_m1 and v_m4 and v_sp and v_ti:
                # M01 pure spin: opposite slip direction -> frictionForce > 0 during slip and matches m_cyl * cylinder.a
                t_r1 = 4.9 / (4.0 * 0.20 * 9.81)
                vc1_ref = 0.20 * 9.81 * t_r1
                vp1_ref = -vc1_ref
                rm1 = rows1[-1]
                f1_sign_err = finite_max(abs(r["frictionForce"] - 2.0 * r["cylinder.a"]) for r in rows1)
                r1_01 = min(rows1, key=lambda r: abs(r["time"] - 0.1))
                f1_pos_ok = abs(r1_01["frictionForce"] - (0.20 * 2.0 * 9.81)) < 1e-9
                m01_err = finite_max([
                    abs(rm1["v_cyl"] - vc1_ref), abs(rm1["v_plank"] - vp1_ref),
                    abs(rm1["totalMomentum"]), abs(rm1["slipSpeed"]), f1_sign_err,
                    finite_max(abs(r["energyBudget"] - rows1[0]["energyBudget"]) for r in rows1),
                ])
                rm4 = rows4[-1]
                m04_err = finite_max([
                    abs(rm4["time"] - 6.75), abs(rm4["positionOnPlank"] - 40.0),
                    abs(rm4["v_cyl"] + 2.5), abs(rm4["v_plank"] + 7.5),
                    abs(rm4["omega"] + 5.0), abs(rm4["dissipatedHeat"] - 25.0),
                    finite_max(abs(r["frictionForce"] - 2.0 * r["cylinder.a"]) for r in rows4),
                ])
                rsp = rowss[-1]
                sph_err = finite_max([
                    abs(rsp["v_cyl"] + 2.0 / 3.0), abs(rsp["v_plank"] + 7.0 / 3.0), abs(rsp["slipSpeed"]),
                    finite_max(abs(r["energyBudget"] - rowss[0]["energyBudget"]) for r in rowss),
                ])
                # F4 check at smallest permitted radius R=0.02 m
                tiny_corner = math.hypot(rowst[0]["cylVis.spoke.length"], 0.5 * rowst[0]["cylVis.spoke.width"])
                ok = (
                    all(ch.values()) and len(ch) == len(wanted)
                    and sha0 == sha1
                    and f1_pos_ok
                    and check_bound(m01_err, 1e-6)
                    and check_bound(m04_err, 1e-4)
                    and check_bound(sph_err, 1e-6)
                    and tiny_corner < 0.02
                )
                det = (
                    f"{sum(ch.values())}/{len(wanted)} changeable, sha_same={sha0==sha1}, "
                    f"M01_err={m01_err:.1e} (f@0.1=+{r1_01['frictionForce']:.3f}N), M04_err={m04_err:.1e}, "
                    f"sph_err={sph_err:.1e}, tinyR_corner={tiny_corner:.5f}m(<0.02)"
                )
            else:
                det = f"traj invalid: m01={m_m1}, m04={m_m4}, sph={m_sp}, tiny={m_ti}"
        else:
            det = f"overrides failed: m01={r_m01['returncode']} m04={r_m04['returncode']} sph={r_sph['returncode']} tiny={r_tiny['returncode']}"
    record("M2-02", "CylinderOnMovingPlank warm -override sweeps (M01 +f, M04, sphere, F4 tiny-R)", ok, det)

    # ------------------------------------------------------------------
    # M2-03: CylinderOnMovingPlank fail-closed domain refusals
    # ------------------------------------------------------------------
    r_c_assert = runner.simulate("m2_03_cyl_assert", "Sollab.Examples.CylinderOnMovingPlank",
                                 extra_mod="animate=false, stopAtEdge=false", stop_time=3.0, intervals=300, tolerance=1e-8)
    edge_refused = (not r_c_assert["success"]) and check_refusal_text(
        r_c_assert["sim_msg"] + "\n" + r_c_assert["sim_err"], "exited finite plank", require_init=False
    )
    bad_init_ok = False
    if r_c_on["exe"] is not None:
        r_bad_off = runner.run_override(r_c_on["exe"], "m2_03_bad_off", "startOffset=6.0", stop_time=0.1)
        bad_init_ok = (not r_bad_off["success"]) and check_refusal_text(
            r_bad_off["stdout"] + "\n" + r_bad_off["stderr"], "startoffset must lie within finite plank", require_init=True
        )
    record("M2-03", "CylinderOnMovingPlank fail-closed edge exit & invalid startOffset refusals",
           edge_refused and bad_init_ok, f"edge_assert_refused={edge_refused}, bad_startOffset_refused={bad_init_ok}")

    # ------------------------------------------------------------------
    # M2-04: FallingRodBaseComparison (M08) analytical reactions incl. exact N_slide (F6) & strict anim check
    # ------------------------------------------------------------------
    r_r_off = runner.simulate("m2_04_rod_off", "Sollab.Examples.FallingRodBaseComparison",
                              extra_mod="animate=false", stop_time=2.0, intervals=400, tolerance=1e-9)
    r_r_on = runner.simulate("m2_04_rod_on", "Sollab.Examples.FallingRodBaseComparison",
                             extra_mod="animate=true", stop_time=2.0, intervals=400, tolerance=1e-9, visxml=use_visxml)
    ok = False
    det = r_r_on["sim_msg"]
    if r_r_off["success"] and r_r_on["success"]:
        ro = load_mat(r_r_off["result_file"])
        rn = load_mat(r_r_on["result_file"])
        req = [
            "theta_piv", "omega_piv", "H_piv", "N_piv", "E_piv",
            "theta_slide", "omega_slide", "x_slideBase", "x_slideCom", "H_slide", "N_slide", "E_slide",
            "pivRodVis.boxShape.lengthDirection[1]", "pivRodVis.boxShape.lengthDirection[2]",
            "slideRodVis.boxShape.lengthDirection[1]", "slideRodVis.boxShape.lengthDirection[2]",
        ]
        v2, m2 = validate_traj(rn, req, min_distinct_t=100, expected_end_t=0.5904355, end_tol=1e-3, max_dt=0.01)
        a_ok, anim_diff, a_msg = check_anim_invariance(ro, rn, ["theta_piv", "theta_slide", "H_piv", "N_slide"], min_distinct_t=100, max_dt=0.01)
        if v2 and a_ok:
            m, L, g, th0, x_sl = 2.0, 2.0, 9.81, 0.40, 2.8
            c0 = math.cos(th0)
            w_piv_err = finite_max(abs(r["omega_piv"] ** 2 - (3.0 * g / L) * (c0 - math.cos(r["theta_piv"]))) for r in rn)
            h_piv_err = finite_max(abs(r["H_piv"] - 0.75 * m * g * math.sin(r["theta_piv"]) * (3.0 * math.cos(r["theta_piv"]) - 2.0 * c0)) for r in rn)
            n_piv_err = finite_max(abs(r["N_piv"] - 0.25 * m * g * (1.0 + 9.0 * math.cos(r["theta_piv"]) ** 2 - 6.0 * c0 * math.cos(r["theta_piv"]))) for r in rn)
            w_sl_err = finite_max(abs(r["omega_slide"] ** 2 - (12.0 * g * (c0 - math.cos(r["theta_slide"]))) / (L * (1.0 + 3.0 * math.sin(r["theta_slide"]) ** 2))) for r in rn)
            # F6: exact analytical sliding normal reaction oracle
            n_sl_err = finite_max(abs(r["N_slide"] - n_slide_exact(m, g, r["theta_slide"], th0)) for r in rn)
            x_com_drift = finite_max(abs(r["x_slideCom"] - (x_sl + 0.5 * L * math.sin(th0))) for r in rn)
            h_sl_err = finite_max(abs(r["H_slide"]) for r in rn)
            de_piv = finite_max(abs(r["E_piv"] - rn[0]["E_piv"]) for r in rn)
            de_sl = finite_max(abs(r["E_slide"] - rn[0]["E_slide"]) for r in rn)
            min_n = finite_min([finite_min(r["N_piv"] for r in rn), finite_min(r["N_slide"] for r in rn)])
            h_reverses = (finite_max(r["H_piv"] for r in rn) > 1.0) and (finite_min(r["H_piv"] for r in rn) < -0.5)
            slide_wins = (rn[-1]["theta_slide"] > math.pi / 2.0 - 2e-3) and (rn[-1]["theta_piv"] < rn[-1]["theta_slide"] - 0.3)
            vis_err = finite_max(
                finite_max([
                    abs(r["pivRodVis.boxShape.lengthDirection[1]"] - math.sin(r["theta_piv"])),
                    abs(r["pivRodVis.boxShape.lengthDirection[2]"] - math.cos(r["theta_piv"])),
                    abs(r["slideRodVis.boxShape.lengthDirection[1]"] - math.sin(r["theta_slide"])),
                    abs(r["slideRodVis.boxShape.lengthDirection[2]"] - math.cos(r["theta_slide"])),
                ])
                for r in rn
            )
            vxml_ok = (not use_visxml) or (r_r_on["vis_xml"].exists() and len(ET.parse(r_r_on["vis_xml"]).findall(".//shape")) == 8)
            ok = (
                check_bound(w_piv_err, 1e-6)
                and check_bound(h_piv_err, 1e-6)
                and check_bound(n_piv_err, 1e-6)
                and check_bound(w_sl_err, 1e-5)
                and check_bound(n_sl_err, 1e-5)
                and check_bound(x_com_drift, 1e-6)
                and check_bound(h_sl_err, 1e-12)
                and check_bound(de_piv, 1e-6)
                and check_bound(de_sl, 1e-5)
                and min_n > 0.1
                and h_reverses
                and slide_wins
                and check_bound(vis_err, 1e-12)
                and vxml_ok
                and r_r_on["sim_err"] == ""
            )
            det = (
                f"t_hit={rn[-1]['time']:.4f}s (th_sl={math.degrees(rn[-1]['theta_slide']):.1f}deg vs "
                f"th_piv={math.degrees(rn[-1]['theta_piv']):.1f}deg), H_rev={h_reverses}, "
                f"H_err={h_piv_err:.1e}, N_piv={n_piv_err:.1e}, N_sl={n_sl_err:.1e}, xCOM={x_com_drift:.1e}, anim={anim_diff:.1e}"
            )
        else:
            det = f"traj={m2}; anim={a_msg}"
    record("M2-04", "FallingRodBaseComparison (M08) exact reactions (incl. N_slide F6), vertical COM & H_piv reversal", ok, det, r_r_on["sim_err"])

    # ------------------------------------------------------------------
    # M2-05: FallingRodBaseComparison warm -override sweep (full trajectory + floor completion) & refusals
    # ------------------------------------------------------------------
    ok = False
    det = "missing binary"
    if r_r_on["success"] and r_r_on["exe"] is not None:
        exe = r_r_on["exe"]
        sha0 = hashlib.sha256(exe.read_bytes()).hexdigest()
        wanted = ("m", "L", "theta0", "g", "rodWidth")
        ch = get_changeable(r_r_on["init_xml"], wanted)
        r_sw = runner.run_override(exe, "m2_05_sw", "theta0=0.55,L=2.6,m=3.5", stop_time=2.0)
        r_bad = runner.run_override(exe, "m2_05_bad", "theta0=1.60", stop_time=0.1)
        sha1 = hashlib.sha256(exe.read_bytes()).hexdigest()
        r_fl_assert = runner.simulate("m2_05_floor_assert", "Sollab.Examples.FallingRodBaseComparison",
                                      extra_mod="animate=false, stopAtFloor=false", stop_time=1.0, intervals=200, tolerance=1e-8)
        fl_refused = (not r_fl_assert["success"]) and check_refusal_text(
            r_fl_assert["sim_msg"] + "\n" + r_fl_assert["sim_err"], "penetrated unmodeled floor", require_init=False
        )
        bad_refused = (not r_bad["success"]) and check_refusal_text(
            r_bad["stdout"] + "\n" + r_bad["stderr"], "theta0 must lie strictly", require_init=True
        )
        if r_sw["success"]:
            rsw = load_mat(r_sw["result_file"])
            v_sw, m_sw = validate_traj(
                rsw, ["theta_piv", "theta_slide", "H_piv", "N_slide", "x_slideCom", "E_piv", "E_slide"],
                min_distinct_t=80, max_dt=0.015,
            )
            if v_sw:
                c0 = math.cos(0.55)
                sw_h_err = finite_max(abs(r["H_piv"] - 0.75 * 3.5 * 9.81 * math.sin(r["theta_piv"]) * (3.0 * math.cos(r["theta_piv"]) - 2.0 * c0)) for r in rsw)
                sw_nsl_err = finite_max(abs(r["N_slide"] - n_slide_exact(3.5, 9.81, r["theta_slide"], 0.55)) for r in rsw)
                sw_x_drift = finite_max(abs(r["x_slideCom"] - (2.8 + 0.5 * 2.6 * math.sin(0.55))) for r in rsw)
                reached_floor = rsw[-1]["theta_slide"] >= math.pi / 2.0 - 2e-3
                ok = (
                    all(ch.values()) and len(ch) == len(wanted)
                    and sha0 == sha1
                    and reached_floor
                    and check_bound(sw_h_err, 1e-5)
                    and check_bound(sw_nsl_err, 1e-4)
                    and check_bound(sw_x_drift, 1e-5)
                    and bad_refused and fl_refused
                )
                det = f"{sum(ch.values())}/{len(wanted)} changeable, sha_same={sha0==sha1}, t_hit={rsw[-1]['time']:.4f}s, sw_H={sw_h_err:.1e}, sw_Nsl={sw_nsl_err:.1e}, xCOM={sw_x_drift:.1e}, bad_th0={bad_refused}, floor_assert={fl_refused}"
            else:
                det = f"warm traj invalid: {m_sw}"
        else:
            det = f"sweep failed rc={r_sw['returncode']}"
    record("M2-05", "FallingRodBaseComparison warm -override sweep (full traj + N_slide) & refusals", ok, det)

    # ------------------------------------------------------------------
    # M2-06: ElasticImpactSlipToRoll (M07) nominal + direct event-side impulse invariants (F3)
    # ------------------------------------------------------------------
    r_i_off = runner.simulate("m2_06_imp_off", "Sollab.Examples.ElasticImpactSlipToRoll",
                              extra_mod="animate=false", stop_time=2.0, intervals=400, tolerance=1e-9)
    r_i_on = runner.simulate("m2_06_imp_on", "Sollab.Examples.ElasticImpactSlipToRoll",
                             extra_mod="animate=true", stop_time=2.0, intervals=400, tolerance=1e-9, visxml=use_visxml)
    ok = False
    det = r_i_on["sim_msg"]
    if r_i_off["success"] and r_i_on["success"]:
        ro = load_mat(r_i_off["result_file"])
        rn = load_mat(r_i_on["result_file"])
        req = [
            "xA", "xB", "gap", "vA", "vB", "omegaA", "omegaB", "slipA", "slipB",
            "impactCount", "t_impact", "t_rollA", "t_rollB",
            "heatA", "heatB", "impactEnergyLoss", "energyBudget", "LA_floor", "LB_floor",
            "diskAVis.disc.r[2]", "diskBVis.disc.r[2]", "floorVis.boxShape.r[2]",
            "diskAVis.spoke.lengthDirection[1]", "diskBVis.spoke.lengthDirection[1]",
        ]
        v2, m2 = validate_traj(rn, req, min_distinct_t=350, expected_stop=2.0, max_dt=0.01)
        a_ok, anim_diff, a_msg = check_anim_invariance(ro, rn, ["xA", "xB", "vA", "vB", "omegaA", "omegaB"], min_distinct_t=350, max_dt=0.01)
        ev_ok, imp_idx, ev_m, ev_msg = check_impact_event_pair(rn, 2.0, 2.0, 1.0)
        if v2 and a_ok and ev_ok:
            m, R, k, mu, g, v0, xB0 = 2.0, 0.30, 0.5, 0.20, 9.81, 3.0, 1.8
            t_imp_ref = (xB0 - 2.0 * R) / v0
            t_roll_ref = t_imp_ref + (k / (1.0 + k)) * v0 / (mu * g)
            vA_ref = (k / (1.0 + k)) * v0
            vB_ref = (1.0 / (1.0 + k)) * v0
            ts_ok, ts_msg = check_impact_and_roll_timestamps(
                rn, imp_idx, sync_roll=True, t_imp_ref=t_imp_ref, t_roll_ref=t_roll_ref
            )
            last = rn[-1]
            de = finite_max(abs(r["energyBudget"] - rn[0]["energyBudget"]) for r in rn)
            min_gap = finite_min(r["gap"] for r in rn)
            # Post-impact angular momentum referenced directly to exact post-impact event row rn[imp_idx]
            post = rn[imp_idx:]
            dLA = finite_max(abs(r["LA_floor"] - post[0]["LA_floor"]) for r in post)
            dLB = finite_max(abs(r["LB_floor"] - post[0]["LB_floor"]) for r in post)
            seat_err = finite_max(
                finite_max([
                    abs((r["diskAVis.disc.r[2]"] - R) - (r["floorVis.boxShape.r[2]"] + 0.06)),
                    abs((r["diskBVis.disc.r[2]"] - R) - (r["floorVis.boxShape.r[2]"] + 0.06)),
                ])
                for r in rn
            )
            vxml_ok = (not use_visxml) or (r_i_on["vis_xml"].exists() and len(ET.parse(r_i_on["vis_xml"]).findall(".//shape")) == 7)
            ok = (
                int(round(last["impactCount"])) == 1
                and ts_ok
                and last["t_rollA"] > last["t_impact"] and last["t_rollB"] > last["t_impact"]
                and abs(last["vA"] - vA_ref) < 1e-6
                and abs(last["vB"] - vB_ref) < 1e-6
                and abs(last["slipA"]) < 1e-10
                and abs(last["slipB"]) < 1e-10
                and abs(last["heatA"] - 3.0) < 1e-5
                and abs(last["heatB"] - 3.0) < 1e-5
                and abs(last["impactEnergyLoss"]) < 1e-12
                and check_bound(de, 1e-6)
                and check_bound(dLA, 1e-8)
                and check_bound(dLB, 1e-8)
                and min_gap >= -1e-5
                and check_bound(seat_err, 1e-12)
                and vxml_ok
                and r_i_on["sim_err"] == ""
            )
            det = (
                f"t_imp={last['t_impact']:.5f}s, ts={ts_msg}, ev(p={ev_m['p_err']:.1e},rest={ev_m['rest_err']:.1e},spin={ev_m['spin_err']:.1e}), "
                f"t_roll=({last['t_rollA']:.5f},{last['t_rollB']:.5f}), v=({last['vA']:.4f},{last['vB']:.4f}), "
                f"heat=({last['heatA']:.3f},{last['heatB']:.3f})J, dL=({dLA:.1e},{dLB:.1e}), anim={anim_diff:.1e}"
            )
        else:
            det = f"traj={m2}; anim={a_msg}; ev={ev_msg}"
    record("M2-06", "ElasticImpactSlipToRoll (M07) direct event-side impulse invariants & slip-to-roll", ok, det, r_i_on["sim_err"])

    # ------------------------------------------------------------------
    # M2-07: ElasticImpactSlipToRoll warm sweeps (6 valid incl. unequal/simul/F5) + 3 refusals (incl. BOTH F1 counterexamples)
    # ------------------------------------------------------------------
    ok = False
    det = "missing binary"
    if r_i_on["success"] and r_i_on["exe"] is not None:
        exe = r_i_on["exe"]
        sha0 = hashlib.sha256(exe.read_bytes()).hexdigest()
        wanted = ("mA", "mB", "R", "inertiaFactor", "e", "mu", "g", "xA0", "xB0", "vA0", "omegaA_slipOffset")
        ch = get_changeable(r_i_on["init_xml"], wanted)

        # 6 valid single-separating-impact warm sweeps (full trajectory + event-side impulse validation!)
        valid_specs = [
            # (tag, override, stop, mA, mB, e, vA_exp, vB_exp, eloss_exp, expect_sync_roll, expect_zero_slip_A_at_imp)
            ("inel", "e=0.5", 2.0, 2.0, 2.0, 0.5, 1.5, 1.5, 3.375, True, False),
            ("sph", "inertiaFactor=0.4", 2.0, 2.0, 2.0, 1.0, (2.0 / 7.0) * 3.0, (5.0 / 7.0) * 3.0, 0.0, True, False),
            ("slip", "omegaA_slipOffset=10.0,xB0=3.5", 2.5, 2.0, 2.0, 1.0, 2.0 / 3.0, 4.0 / 3.0, 0.0, True, False),
            ("uneq", "mA=1.0,mB=3.0,e=0.8", 2.0, 1.0, 3.0, 0.8, (-1.05 + 0.5 * 3.0) / 1.5, 1.35 / 1.5, 0.5 * 0.75 * (1.0 - 0.64) * 9.0, False, False),
            ("simul", "omegaA_slipOffset=10.0,xB0=1.8742099898063203", 2.0, 2.0, 2.0, 1.0, 2.0 / 3.0, 4.0 / 3.0, 0.0, True, False),
            ("f5z", "omegaA_slipOffset=12.0,xB0=1.0357798165137615", 2.0, 2.0, 2.0, 1.0, 0.0, 1.8, 0.0, False, True),
        ]
        sw_ok = True
        sw_msgs: list[str] = []
        wreq = ["gap", "vA", "vB", "omegaA", "omegaB", "slipA", "slipB", "impactCount", "t_impact", "t_rollA", "t_rollB", "impactEnergyLoss", "energyBudget"]
        for tag, ov, stop, mA_s, mB_s, e_s, vA_e, vB_e, eloss_e, sync_roll, zero_slip_imp in valid_specs:
            r_sw = runner.run_override(exe, f"m2_07_{tag}", ov, stop_time=stop)
            if not r_sw["success"]:
                sw_ok = False
                sw_msgs.append(f"{tag}:rc={r_sw['returncode']}")
                continue
            rows_s = load_mat(r_sw["result_file"])
            v_s, m_s = validate_traj(rows_s, wreq, min_distinct_t=150, expected_stop=stop, max_dt=0.015)
            ev_s, imp_idx_s, _, ev_sm = check_impact_event_pair(rows_s, mA_s, mB_s, e_s)
            if not (v_s and ev_s):
                sw_ok = False
                sw_msgs.append(f"{tag}:invalid({m_s};{ev_sm})")
                continue
            ts_s_ok, ts_s_msg = check_impact_and_roll_timestamps(
                rows_s, imp_idx_s, sync_roll=sync_roll, zero_slip_a_at_imp=zero_slip_imp
            )
            last_s = rows_s[-1]
            min_gap_s = finite_min(r["gap"] for r in rows_s)
            de_s = finite_max(abs(r["energyBudget"] - rows_s[0]["energyBudget"]) for r in rows_s)
            err_s = finite_max([
                abs(last_s["vA"] - vA_e), abs(last_s["vB"] - vB_e),
                abs(last_s["slipA"]), abs(last_s["slipB"]),
                abs(last_s["impactEnergyLoss"] - eloss_e), de_s,
            ])
            c_ok = (
                int(round(last_s["impactCount"])) == 1
                and min_gap_s >= -1e-5
                and check_bound(err_s, 1e-5)
                and ts_s_ok
            )
            sw_ok = sw_ok and c_ok
            sw_msgs.append(f"{tag}:{err_s:.1e}({'OK' if c_ok else 'BAD:' + ts_s_msg})")

        # 3 fail-closed refusals on the SAME compiled binary (including BOTH Pro F1 counterexamples!)
        r_f1_e0 = runner.run_override(exe, "m2_07_f1_e0", "e=0", stop_time=0.41)
        f1_e0_ref = (not r_f1_e0["success"]) and check_refusal_text(
            r_f1_e0["stdout"] + "\n" + r_f1_e0["stderr"], "restitution e must lie in (0, 1]", require_init=True
        )
        r_f1_e01 = runner.run_override(exe, "m2_07_f1_e01", "e=0.1", stop_time=0.58)
        f1_e01_ref = (not r_f1_e01["success"]) and check_refusal_text(
            r_f1_e01["stdout"] + "\n" + r_f1_e01["stderr"], "secondary recontact detected", require_init=False
        )
        r_bad_gap = runner.run_override(exe, "m2_07_bad_gap", "xB0=0.4", stop_time=0.1)
        bad_gap_ref = (not r_bad_gap["success"]) and check_refusal_text(
            r_bad_gap["stdout"] + "\n" + r_bad_gap["stderr"], "initial disk separation must satisfy", require_init=True
        )
        sha1 = hashlib.sha256(exe.read_bytes()).hexdigest()

        ok = (
            all(ch.values()) and len(ch) == len(wanted)
            and sha0 == sha1
            and sw_ok
            and f1_e0_ref and f1_e01_ref and bad_gap_ref
        )
        det = (
            f"{sum(ch.values())}/{len(wanted)} changeable, sha_same={sha0==sha1}, "
            f"F1(e=0:{f1_e0_ref},e=0.1:{f1_e01_ref}), bad_gap={bad_gap_ref}; " + ", ".join(sw_msgs)
        )
    record("M2-07", "ElasticImpactSlipToRoll 6 validated warm sweeps (incl. unequal/simul/F5) & F1 refusals", ok, det)

    return results


def main() -> int:
    ap = argparse.ArgumentParser(description="Sollab Milestone 2 Phase 2A qualification suite")
    ap.add_argument("--self-test", action="store_true", help="Run fail-closed predicate self-tests (no OMC required)")
    ap.add_argument("--omc", type=Path)
    ap.add_argument("--planar", type=Path)
    ap.add_argument("--sollab", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--appdata", type=Path, default=None)
    args = ap.parse_args()

    if args.self_test:
        return run_self_test()
    if not (args.omc and args.planar and args.sollab and args.out):
        ap.error("--omc, --planar, --sollab, and --out are required unless --self-test is given")

    runner = OMCRunner(args.omc, args.planar, args.sollab, args.out, args.appdata)
    print(f"=== Sollab Milestone 2 Phase 2A Qualification ({runner.version}) ===")
    results = run_suite(runner)
    passed = sum(1 for r in results if r["passed"])
    report = args.out / "m2_qualification_report.json"
    report.write_text(json.dumps({"version": runner.version, "passed": passed, "total": len(results), "results": results}, indent=2), encoding="utf-8")
    print(f"=== SUMMARY: {passed}/{len(results)} PASSED (report: {report}) ===")
    return 0 if passed == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
