"""Lightweight shared OpenModelica qualification utilities for Sollab (Phase 2B+).

Kept intentionally lean and reusable for new test suites without modifying
frozen Milestone 1 / Phase 2A qualification scripts.
"""

from __future__ import annotations

import bisect
import csv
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

REPO_ROOT = Path(__file__).resolve().parent.parent

sys.path.insert(0, str(REPO_ROOT / "tools"))
from native_toolchain import require_overrides_applied

DEFAULT_OMC_128 = Path(r"C:\Users\samee\Documents\sollab-tools\openmodelica-1.28.0-dev-2213\bin\omc.exe")
DEFAULT_APPDATA_128 = Path(r"C:\Users\samee\Documents\sollab-tools\profiles\om-1.28-dev\AppData\Roaming")
DEFAULT_PLANAR = Path(
    r"C:\Users\samee\Documents\sollab-viewer\m1-native\libraries"
    r"\PlanarMechanics-8cfd91913caf663ee4b7918790165a266f477f95\PlanarMechanics\package.mo"
)
DEFAULT_SOLLAB = REPO_ROOT / "Sollab" / "package.mo"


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
    end_tol: float = 1e-4,
    max_dt: float | None = None,
) -> tuple[bool, str]:
    """Fail-closed trajectory sanity validator."""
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
    return True, "ok"


def check_anim_invariance(
    rows_off: list[dict[str, float]],
    rows_on: list[dict[str, float]],
    cols: list[str],
    *,
    min_distinct_t: int = 50,
    end_tol: float = 1e-5,
    diff_tol: float = 1e-10,
    max_dt: float | None = None,
) -> tuple[bool, float, str]:
    """Verify animate=false and animate=true match across matched timestamps."""
    v1, m1 = validate_traj(rows_off, cols, min_distinct_t=min_distinct_t, max_dt=max_dt)
    v2, m2 = validate_traj(rows_on, cols, min_distinct_t=min_distinct_t, max_dt=max_dt)
    if not (v1 and v2):
        return False, math.nan, f"invalid anim pair: off={m1}, on={m2}"
    t_end_off = rows_off[-1]["time"]
    t_end_on = rows_on[-1]["time"]
    if abs(t_end_off - t_end_on) > end_tol:
        return False, math.nan, f"mismatched horizon: off={t_end_off:.6f} vs on={t_end_on:.6f}"

    def bucket(rows):
        first, last = {}, {}
        for r in rows:
            k = round(r["time"], 6)
            if k not in first:
                first[k] = r
            last[k] = r
        return first, last

    bo_f, bo_l = bucket(rows_off)
    bn_f, bn_l = bucket(rows_on)
    common = sorted(set(bo_l) & set(bn_l))
    if len(common) < min_distinct_t:
        return False, math.nan, f"too few matched timestamps ({len(common)} < {min_distinct_t})"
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
            max(abs(bo_l[t][c] - bn_l[t][c]), abs(bo_f[t][c] - bn_f[t][c]))
            for c in cols
        )
        for t in common
    )
    if not check_bound(diff, diff_tol):
        return False, diff, f"max animation discrepancy {diff:.3e} > {diff_tol:.3e}"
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

    u1, um1 = check_unmatched(bo_f, bo_l, bn_f, bn_l, "off")
    if not u1:
        return False, math.nan, um1
    u2, um2 = check_unmatched(bn_f, bn_l, bo_f, bo_l, "on")
    if not u2:
        return False, math.nan, um2

    return True, diff, "ok"


def get_changeable(init_xml: Path, names: tuple[str, ...]) -> dict[str, bool]:
    root = ET.parse(init_xml).getroot()
    out: dict[str, bool] = {}
    for sv in root.findall(".//ScalarVariable"):
        n = sv.attrib.get("name", "")
        if n in names:
            out[n] = sv.attrib.get("isValueChangeable") == "true"
    return out


def summarize_info_json(info_json: Path) -> dict[str, Any]:
    """Extract state list and non-trivial algebraic loop / torn system blocks from OMC _info.json."""
    if not info_json.exists():
        return {}
    info = json.loads(info_json.read_text(encoding="utf-8"))
    states = sorted(k for k, v in info.get("variables", {}).items() if v.get("kind") == "state")
    systems: list[dict[str, Any]] = []
    for e in info.get("equations", []):
        t = e.get("tag", "")
        if t in ("linear", "nonlinear", "mixed", "tornsystem"):
            eq_val = e.get("equation")
            n_sub = len(eq_val[0]) if isinstance(eq_val, list) and eq_val and isinstance(eq_val[0], list) else None
            systems.append({
                "eqIndex": e.get("eqIndex"),
                "tag": t,
                "section": e.get("section"),
                "defines": e.get("defines"),
                "n_torn_eqs": n_sub,
            })
    return {"states": states, "algebraic_systems": systems}


def export_csv(path: Path, rows: list[dict[str, float]], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in rows:
            w.writerow([f"{r[c]:.12g}" for c in cols])


class OMCRunner:
    """Thin subprocess wrapper around omc.exe for checkModel, simulate, and -override runs."""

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

    def _preamble(self) -> str:
        return (
            'loadModel(Modelica, {"4.1.0"}); getErrorString();\n'
            f'loadFile("{self.planar.as_posix()}"); getErrorString();\n'
            f'loadFile("{self.sollab.as_posix()}"); getErrorString();\n'
        )

    def check_model(self, tag: str, model: str) -> dict[str, Any]:
        mos = self.workdir / f"check_{tag}.mos"
        mos.write_text(
            self._preamble()
            + f'print("__CHK_OUT__"); checkModel({model}); print("__CHK_OUT_END__\\n");\n'
            + 'print("__CHK_ERR__"); getErrorString(); print("__CHK_ERR_END__\\n");\n',
            encoding="utf-8",
        )
        proc = subprocess.run(
            [str(self.omc), str(mos)],
            cwd=str(self.workdir),
            capture_output=True,
            text=True,
            env=self.env,
            timeout=120,
        )
        out = proc.stdout
        m_out = re.search(r'__CHK_OUT__\s*"(.*?)"\s*__CHK_OUT_END__', out, re.S)
        m_err = re.search(r'__CHK_ERR__\s*"(.*?)"\s*__CHK_ERR_END__', out, re.S)
        chk_out = m_out.group(1).strip() if m_out else out
        chk_err = m_err.group(1).strip() if m_err else ""
        m_eq = re.search(r"(\d+)\s+equation\(s\)\s+and\s+(\d+)\s+variable\(s\)", chk_out)
        eq_balanced = ("globally balanced" in chk_out) or (
            bool(m_eq) and int(m_eq.group(1)) == int(m_eq.group(2)) and int(m_eq.group(1)) > 0
        )
        balanced = ("completed successfully" in chk_out) and eq_balanced and ("Error:" not in chk_out)
        zero_warnings = bool(m_out and m_err) and proc.returncode == 0 and not chk_err and "Warning:" not in (out + proc.stderr)
        return {
            "balanced": balanced,
            "zero_warnings": zero_warnings,
            "output": chk_out,
            "errors": chk_err,
        }

    def simulate(
        self,
        tag: str,
        model: str,
        *,
        extra_mod: str = "",
        stop_time: float = 2.0,
        intervals: int = 2000,
        tolerance: float = 1e-9,
    ) -> dict[str, Any]:
        if extra_mod:
            wrap_name = f"_Wrap_{tag}"
            wrap_code = f"model {wrap_name} extends {model}({extra_mod}); end {wrap_name};"
            wrap_line = f'loadString("{wrap_code}"); getErrorString();\n'
            sim_cls = wrap_name
        else:
            wrap_line = ""
            sim_cls = model
        mos = self.workdir / f"sim_{tag}.mos"
        mos.write_text(
            self._preamble()
            + wrap_line
            + f'simulate({sim_cls}, stopTime={stop_time}, numberOfIntervals={intervals}, '
            + f'tolerance={tolerance}, outputFormat="mat", fileNamePrefix="{tag}");\n'
            + 'print("__SIM_ERR__"); getErrorString(); print("__SIM_ERR_END__\\n");\n',
            encoding="utf-8",
        )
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
        m_err = re.search(r'__SIM_ERR__\s*"(.*?)"\s*__SIM_ERR_END__', out, re.S)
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
            "info_json": self.workdir / f"{tag}_info.json",
        }

    def run_override(
        self,
        exe: Path,
        tag: str,
        override: str = "",
        *,
        stop_time: float | None = None,
        step_size: float | None = None,
    ) -> dict[str, Any]:
        mat_out = self.workdir / f"{tag}_res.mat"
        if mat_out.exists():
            mat_out.unlink()
        cmd = [str(exe)]
        if override:
            cmd.append(f"-override={override}")
        cmd.append(f"-r={mat_out}")
        if stop_time is not None:
            cmd.append(f"-stopTime={stop_time:.15g}")
        if step_size is not None:
            cmd.append(f"-stepSize={step_size:.15g}")
        proc = subprocess.run(cmd, cwd=str(self.workdir), capture_output=True, text=True, env=self.env, timeout=60)
        require_overrides_applied(proc.stdout + proc.stderr)
        return {
            "success": proc.returncode == 0 and mat_out.exists(),
            "returncode": proc.returncode,
            "result_file": str(mat_out) if mat_out.exists() else "",
            "stdout": proc.stdout,
            "stderr": proc.stderr,
        }
