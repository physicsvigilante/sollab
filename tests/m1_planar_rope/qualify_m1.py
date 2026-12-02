#!/usr/bin/env python3
"""Milestone 1 qualification suite for Sollab (Sollab.Ropes.PlanarRope, Geometry, Visualizers, Examples).

Runs headless against any OpenModelica CLI (1.27.1 or 1.28-dev), verifies all analytical,
mech_sb, independent polar-RK4 transient oracle, admissibility/boundary, invariance,
initialization, warm-override, matched-cost, and F1-F5 acceptance checks, and writes a JSON report.

Use `--self-test` to verify harness fail-closed guards against synthetic NaN, Inf,
truncated trajectories, non-monotonic timestamps, and build/translation failures.

Mathematical benchmark specs and polar-RK4 transient oracle formulations are reused with
owner approval from physicsvigilante/mech_sb (see docs/REUSE-AND-ATTRIBUTION.md).
"""
from __future__ import annotations

import argparse
import csv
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

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from native_toolchain import load_mat, require_effective_overrides, require_overrides_applied


# ---------------------------------------------------------------------------
# Independent polar-circle Newton-Euler RK4 oracle (pure Python, zero Modelica)
# Adapted from mech_sb/tests/planar_routed_string_oracle.py (owner-approved).
# ---------------------------------------------------------------------------
def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def _cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def _oracle_eval(cfg: dict[str, Any], z: tuple[float, ...]) -> dict[str, Any]:
    q, v = z[:5], z[5:]
    cx, cy, theta, px, py = q
    m, I, M, k, L0, g = cfg["m"], cfg["I"], cfg["M"], cfg["k"], cfg["L0"], cfg["g"]
    mass = (m, m, I, M, M)
    Q = [0.0, -m * g, 0.0, 0.0, -M * g]

    def rigid_port(lx, ly):
        arm = (math.cos(theta) * lx - math.sin(theta) * ly,
               math.sin(theta) * lx + math.cos(theta) * ly)
        pt = (cx + arm[0], cy + arm[1])
        vel = (v[0] - v[2] * arm[1], v[1] + v[2] * arm[0])
        jac = ((1.0, 0.0), (0.0, 1.0), (-arm[1], arm[0]), (0.0, 0.0), (0.0, 0.0))
        bias = (-v[2] ** 2 * arm[0], -v[2] ** 2 * arm[1])
        return pt, vel, jac, bias, arm

    pts = {}
    vels = {}
    jacs = {}
    biases = {}
    arms = {}
    for pid, owner, lx, ly in cfg["ports"]:
        if owner == "R":
            pts[pid], vels[pid], jacs[pid], biases[pid], arms[pid] = rigid_port(lx, ly)
        elif owner == "P":
            pts[pid] = (px, py)
            vels[pid] = (v[3], v[4])
            jacs[pid] = ((0.0, 0.0),) * 3 + ((1.0, 0.0), (0.0, 1.0))
            biases[pid] = (0.0, 0.0)
        else:
            pts[pid] = (lx, ly)
            vels[pid] = (0.0, 0.0)
            jacs[pid] = ((0.0, 0.0),) * 5
            biases[pid] = (0.0, 0.0)

    # Radial spring between port b (on R) and p (on P)
    dvec = _sub(pts["p"], pts["b"])
    L_sp = math.hypot(*dvec)
    f_sp = tuple(k * (L_sp - L0) * x / L_sp for x in dvec)
    Q[0] += f_sp[0]
    Q[1] += f_sp[1]
    Q[2] += _cross(arms["b"], f_sp)
    Q[3] -= f_sp[0]
    Q[4] -= f_sp[1]

    # Constant world point force on R at port b
    fx, fy = cfg["push_force"]
    Q[0] += fx
    Q[1] += fy
    Q[2] += _cross(arms["b"], (fx, fy))

    # Pulley kinematics
    if cfg["pulley_owner"] == "R":
        center, center_v, center_j, center_bias, _ = rigid_port(*cfg["pulley_center"])
    else:
        center = tuple(cfg["pulley_center"])
        center_v = center_bias = (0.0, 0.0)
        center_j = ((0.0, 0.0),) * 5
    R = cfg["pulley_R"]

    # Independent polar-circle tangency (acos + atan2, NOT algebraic signed-radius kernel)
    directions = []
    t_rates = []
    for port, side in (("a", -1), ("p", 1)):
        dv = _sub(pts[port], center)
        sp = _sub(vels[port], center_v)
        D = math.hypot(*dv)
        leg = math.sqrt(D * D - R * R)
        gamma = math.atan2(dv[1], dv[0]) - side * math.acos(R / D)
        radial = (R * math.cos(gamma), R * math.sin(gamma))
        contact = (center[0] + radial[0], center[1] + radial[1])
        tangent = ((contact[0] - pts[port][0]) / leg, (contact[1] - pts[port][1]) / leg)
        gamma_rate = _cross(dv, sp) / (D * D) - side * R * _dot(dv, sp) / (D * D * leg)
        contact_rate = (-gamma_rate * radial[1], gamma_rate * radial[0])
        leg_rate = _dot(dv, sp) / leg
        tangent_rate = ((contact_rate[0] - sp[0] - tangent[0] * leg_rate) / leg,
                        (contact_rate[1] - sp[1] - tangent[1] * leg_rate) / leg)
        directions.append(tangent)
        t_rates.append(tangent_rate)

    J = tuple(sum(_dot(t, _sub(center_j[i], jacs[p][i])) for p, t in zip(("a", "p"), directions))
              for i in range(5))
    bias = sum(_dot(dt, _sub(center_v, vels[p])) + _dot(t, _sub(center_bias, biases[p]))
               for p, t, dt in zip(("a", "p"), directions, t_rates))
    denom = sum(j * j / mi for j, mi in zip(J, mass))
    T = (sum(j * f / mi for j, f, mi in zip(J, Q, mass)) + bias) / denom
    acc = tuple((f - j * T) / mi for f, j, mi in zip(Q, J, mass))
    return {"T": T, "acc": acc}


def run_polar_rk4_oracle(name: str) -> list[tuple[float, tuple[float, ...], float]]:
    if name == "primary":
        cfg = dict(
            m=2.0, I=3.0, M=4.0, k=2.0, L0=1.0, g=9.8,
            ports=[("a", "R", 1.0, 0.0), ("b", "R", 0.0, 1.0), ("p", "P", 0.0, 0.0)],
            pulley_owner="world", pulley_center=(0.0, 0.0), pulley_R=0.5,
            push_force=(1.0, 0.0),
            z0=(-0.5, -2.0, 0.0, -3.0, 0.5, 0.0, 0.0, 1.0, -1.0, 0.25),
        )
    elif name == "mounted":
        cfg = dict(
            m=2.0, I=3.0, M=4.0, k=2.0, L0=1.0, g=9.8,
            ports=[("a", "world", 1.0, -2.0), ("b", "R", 0.0, 1.0), ("p", "P", 0.0, 0.0)],
            pulley_owner="R", pulley_center=(1.0, 0.0), pulley_R=1.0,
            push_force=(0.0, 50.0),
            z0=(-1.0, 0.0, 0.0, -3.0, 1.0, 0.0, 0.0, 0.25, 0.25, 0.0),
        )
    else:
        raise ValueError(name)

    dt = 1.0 / 1024.0
    steps = 128  # duration = 0.125 s
    z = cfg["z0"]
    out = []
    for step in range(steps + 1):
        t = step * dt
        ev = _oracle_eval(cfg, z)
        out.append((t, z, ev["T"]))
        if step == steps:
            break
        def rhs(st):
            return (*st[5:], *_oracle_eval(cfg, st)["acc"])
        k1 = rhs(z)
        k2 = rhs(tuple(x + 0.5 * dt * d for x, d in zip(z, k1)))
        k3 = rhs(tuple(x + 0.5 * dt * d for x, d in zip(z, k2)))
        k4 = rhs(tuple(x + dt * d for x, d in zip(z, k3)))
        z = tuple(x + (dt / 6.0) * (a + 2 * b + 2 * c + d) for x, a, b, c, d in zip(z, k1, k2, k3, k4))
    return out


def two_pulley_oblique_polar_length(
    y1: float,
    y2: float,
    *,
    C1: tuple[float, float] = (0.0, 2.8),
    A_end: tuple[float, float] = (2.4, 2.6),
    x1: float = -1.0,
    x2: float = 1.1,
    R1: float = 0.35,
    R2: float = 0.25,
) -> float:
    """Independent polar-circle geometric rope length for TwoPulleyOblique (s = {-1, +1}).

    Computed purely from exported coordinates (y1, y2) and fixed geometry using atan2/acos,
    without reading any PlanarRope internal variables.
    """
    P1 = (x1, y1)
    C2 = (x2, y2)

    # Span 1: point P1 -> pulley 1 (s1 = -1, CW)
    dv1 = _sub(P1, C1)
    D1 = math.hypot(*dv1)
    L1 = math.sqrt(D1 * D1 - R1 * R1)
    th1_in = math.atan2(dv1[1], dv1[0]) + (-1.0) * math.acos(R1 / D1)

    # Span 2: internal common tangent pulley 1 (s1 = -1) -> pulley 2 (s2 = +1)
    dv12 = _sub(C2, C1)
    D12 = math.hypot(*dv12)
    L12 = math.sqrt(D12 * D12 - (R1 + R2) ** 2)
    phi12 = math.atan2(dv12[1], dv12[0])
    alpha12 = math.acos((R1 + R2) / D12)
    th1_out = phi12 - (-1.0) * alpha12
    th2_in = th1_out + math.pi

    # Span 3: pulley 2 (s2 = +1, CCW) -> fixed point A_end
    dv3 = _sub(A_end, C2)
    D3 = math.hypot(*dv3)
    L3 = math.sqrt(D3 * D3 - R2 * R2)
    th2_out = math.atan2(dv3[1], dv3[0]) - (+1.0) * math.acos(R2 / D3)

    w1 = ((-1.0) * (th1_out - th1_in)) % (2.0 * math.pi)
    w2 = ((+1.0) * (th2_out - th2_in)) % (2.0 * math.pi)
    return L1 + R1 * w1 + L12 + R2 * w2 + L3


# ---------------------------------------------------------------------------
# Fail-closed trajectory & refusal validation helpers (F2)
# ---------------------------------------------------------------------------
def finite_max(values) -> float:
    """Return max of values, or NaN immediately if empty or any element is non-finite."""
    mx = -math.inf
    found = False
    for v in values:
        if not math.isfinite(v):
            return math.nan
        if v > mx:
            mx = v
        found = True
    return mx if found else math.nan


def finite_min(values) -> float:
    """Return min of values, or NaN immediately if empty or any element is non-finite."""
    mn = math.inf
    found = False
    for v in values:
        if not math.isfinite(v):
            return math.nan
        if v < mn:
            mn = v
        found = True
    return mn if found else math.nan


def check_finite_bound(val: float, limit: float) -> bool:
    return math.isfinite(val) and val < limit


def validate_trajectory(
    rows: list[dict[str, float]],
    required_cols: list[str],
    *,
    expected_stop: float | None = None,
    expected_dt: float | None = None,
    min_samples: int = 1,
    tol: float = 1e-6,
) -> tuple[bool, str]:
    if not rows:
        return False, "empty trajectory"
    cols = ["time"] + [c for c in required_cols if c != "time"]
    prev_t = -math.inf
    distinct_t: list[float] = []
    for idx, row in enumerate(rows):
        for c in cols:
            if c not in row:
                return False, f"missing column '{c}' at row {idx}"
            if not math.isfinite(row[c]):
                return False, f"non-finite value in '{c}' at row {idx} (t={row.get('time')})"
        t = row["time"]
        if idx == 0 and abs(t) > tol:
            return False, f"initial time {t} != 0"
        if idx > 0 and t < prev_t - 1e-12:
            return False, f"non-monotonic time at row {idx}: {t} < {prev_t}"
        if not distinct_t or t - distinct_t[-1] > 1e-12:
            distinct_t.append(t)
        prev_t = t
    if len(distinct_t) < min_samples:
        return False, f"insufficient distinct timestamps ({len(distinct_t)} < {min_samples})"
    if expected_stop is not None and distinct_t[-1] < expected_stop - tol:
        return False, f"truncated trajectory: t_end={distinct_t[-1]:.6f} < expected {expected_stop:.6f}"
    if expected_dt is not None and expected_stop is not None:
        if len(distinct_t) < 2:
            return False, "insufficient distinct timestamps for grid check"
        max_gap = max(distinct_t[i] - distinct_t[i - 1] for i in range(1, len(distinct_t)))
        if max_gap > expected_dt + tol:
            return False, f"time-grid gap {max_gap:.6f} exceeds expected_dt {expected_dt:.6f}"
        n_steps = int(round(expected_stop / expected_dt))
        j = 0
        n_dt = len(distinct_t)
        for k in range(n_steps + 1):
            target = k * expected_dt
            while j < n_dt and distinct_t[j] < target - tol:
                j += 1
            if j >= n_dt or abs(distinct_t[j] - target) > tol:
                return False, f"missing requested grid sample at t={target:.6f}"
    return True, "ok"


def _strip_generic_preambles(sim_msg: str, sim_err: str) -> str:
    """Remove OMC wrapper/model-name preambles and source-file paths before cause matching."""
    raw = (sim_msg or "") + "\n" + (sim_err or "")
    cleaned_lines = []
    for line in raw.splitlines():
        low = line.lower()
        if re.match(r"^\s*(?:error:\s*)?simulation execution failed for model\b", low):
            continue
        if re.match(r"^\s*simulation process failed\b", low):
            continue
        if re.match(r"^\s*failed to build model\b", low):
            continue
        # Strip bracketed source-file location tags like [C:/.../SollabQualification.mo:217:5-217:68:writable]
        line_clean = re.sub(r"\[[^\]]*\.mo:[^\]]*\]", "", line)
        cleaned_lines.append(line_clean)
    return "\n".join(cleaned_lines).lower()


def check_refusal(
    r: dict[str, Any],
    expected_phrases: list[str],
    *,
    require_dynamic: bool = False,
    require_init_failure: bool = False,
) -> tuple[bool, str]:
    if r.get("success", False):
        return False, "unexpectedly succeeded"
    if r.get("build_failed", False):
        return False, "build/translation failed instead of expected refusal"
    raw_lower = ((r.get("sim_msg") or "") + "\n" + (r.get("sim_err") or "")).lower()
    diag = _strip_generic_preambles(r.get("sim_msg") or "", r.get("sim_err") or "")
    if require_init_failure:
        if "the initialization finished successfully" in raw_lower:
            return False, "model finished initialization instead of failing at t=0"
        res_file = r.get("result_file") or ""
        if res_file and Path(res_file).exists():
            rows = load_csv(res_file)
            if rows and rows[-1]["time"] > 0.0:
                return False, f"expected initialization refusal, but simulated to t={rows[-1]['time']}"
    if expected_phrases and not any(ph.lower() in diag for ph in expected_phrases):
        return False, f"refusal diagnostic missing expected phrase {expected_phrases}: {diag[:200]!r}"
    if require_dynamic:
        res_file = r.get("result_file") or ""
        if not res_file or not Path(res_file).exists():
            return False, "dynamic refusal produced no partial trajectory CSV"
        rows = load_csv(res_file)
        ok_tr, reason = validate_trajectory(rows, ["time"], min_samples=1)
        if not ok_tr:
            return False, f"dynamic refusal invalid partial CSV ({reason})"
        if rows[-1]["time"] <= 0.0:
            return False, f"dynamic refusal failed at t={rows[-1]['time']} (expected t > 0)"
    return True, "ok"


# ---------------------------------------------------------------------------
# OpenModelica runner utilities
# ---------------------------------------------------------------------------
class OmcRunner:
    def __init__(self, omc: Path, planar_pkg: Path, sollab_pkg: Path, qual_mo: Path,
                 legacy_rope_mo: Path, workdir: Path, appdata: Path | None = None):
        self.omc = omc
        self.planar_pkg = planar_pkg
        self.sollab_pkg = sollab_pkg
        self.qual_mo = qual_mo
        self.legacy_rope_mo = legacy_rope_mo
        self.workdir = workdir
        self.workdir.mkdir(parents=True, exist_ok=True)
        self.env = os.environ.copy()
        if appdata is not None:
            self.env["APPDATA"] = str(appdata)
        # Ensure OMC DLLs are on PATH for direct exe execution (warm -override tests)
        omc_bin = omc.parent
        omc_root = omc_bin.parent
        extra_paths = [
            str(omc_bin),
            str(omc_root / "lib" / "omc"),
            str(omc_root / "tools" / "msys" / "ucrt64" / "bin"),
            str(omc_root / "tools" / "msys" / "mingw64" / "bin"),
        ]
        self.env["PATH"] = os.pathsep.join(extra_paths + [self.env.get("PATH", "")])

    def omc_version(self) -> str:
        res = subprocess.run([str(self.omc), "--version"], capture_output=True, text=True, env=self.env)
        return (res.stdout + res.stderr).strip()

    def _preamble(self, load_legacy: bool = False) -> str:
        lines = [
            'loadModel(Modelica, {"4.1.0"});',
            f'loadFile("{self.planar_pkg.as_posix()}");',
            f'loadFile("{self.sollab_pkg.as_posix()}");',
            f'loadFile("{self.qual_mo.as_posix()}");',
        ]
        if load_legacy:
            lines.append(f'loadFile("{self.legacy_rope_mo.as_posix()}");')
        lines.append("getErrorString();")
        return "\n".join(lines) + "\n"

    def _clean_tag_artifacts(self, tag: str) -> None:
        for name in (f"{tag}_res.csv", f"{tag}_init.xml", f"{tag}.exe", tag):
            p = self.workdir / name
            if p.exists() and p.is_file():
                p.unlink()

    def run_mos(self, name: str, body: str, load_legacy: bool = False, timeout: int = 180) -> tuple[int, str]:
        script = self.workdir / f"{name}.mos"
        script.write_text(self._preamble(load_legacy=load_legacy) + body, encoding="utf-8")
        res = subprocess.run(
            [str(self.omc), str(script)],
            cwd=str(self.workdir),
            capture_output=True,
            text=True,
            env=self.env,
            timeout=timeout,
        )
        return res.returncode, res.stdout + "\n" + res.stderr

    def simulate_case(
        self,
        tag: str,
        model: str,
        *,
        stop_time: float | None = None,
        intervals: int | None = None,
        tolerance: float | None = None,
        simflags: str = "",
        extra_mod: str | None = None,
        load_legacy: bool = False,
    ) -> dict[str, Any]:
        self._clean_tag_artifacts(tag)
        cls = model
        setup = ""
        if extra_mod:
            cls = f"Wrap_{tag}"
            setup = f'loadString("model {cls} extends {model}({extra_mod}); end {cls};");\ngetErrorString();\n'
        opts = [f'fileNamePrefix="{tag}"', 'outputFormat="csv"']
        if stop_time is not None:
            opts.append(f"stopTime={stop_time}")
        if intervals is not None:
            opts.append(f"numberOfIntervals={intervals}")
        if tolerance is not None:
            opts.append(f"tolerance={tolerance}")
        if simflags:
            opts.append(f'simflags="{simflags}"')
        body = (
            setup
            + f"checkModel({cls});\n"
            + 'print("CHK_ERR_START\\n" + getErrorString() + "\\nCHK_ERR_END\\n");\n'
            + 'print("SIM_REC_START\\n");\n'
            + f"simulate({cls}, {', '.join(opts)});\n"
            + 'print("\\nSIM_REC_END\\n");\n'
            + 'print("SIM_ERR_START\\n" + getErrorString() + "\\nSIM_ERR_END\\n");\n'
        )
        rc, out = self.run_mos(tag, body, load_legacy=load_legacy)

        def grab(a, b):
            m = re.search(re.escape(a) + r"\n?(.*?)\n?" + re.escape(b), out, re.S)
            return m.group(1).strip() if m else ""

        sim_rec = grab("SIM_REC_START", "SIM_REC_END")

        def grab_rec_float(k):
            m = re.search(rf"\b{k}\s*=\s*([0-9eE.+\-]+)", sim_rec)
            return float(m.group(1)) if m else 0.0

        m_file = re.search(r'resultFile\s*=\s*"([^"]*)"', sim_rec)
        res_file = m_file.group(1).strip() if m_file else ""
        m_msg = re.search(r'messages\s*=\s*"((?:[^"\\]|\\.)*)"', sim_rec, re.S)
        sim_msg = m_msg.group(1).replace('\\"', '"').replace("\\n", "\n") if m_msg else ""
        sim_err = grab("SIM_ERR_START", "SIM_ERR_END")
        chk_err = grab("CHK_ERR_START", "CHK_ERR_END")
        csv_path = Path(res_file) if res_file and Path(res_file).exists() else (self.workdir / f"{tag}_res.csv")
        exe_exists = (self.workdir / f"{tag}.exe").exists() or (self.workdir / tag).exists()
        build_failed = (
            "failed to build model" in sim_msg.lower()
            or "translation failed" in sim_err.lower()
            or (not exe_exists)
        )
        return {
            "rc": rc,
            "result_file": str(csv_path) if csv_path.exists() else "",
            "success": (not build_failed) and ("The simulation finished successfully." in sim_msg) and bool(res_file) and csv_path.exists(),
            "build_failed": build_failed,
            "terminated": "Simulation terminated" in sim_msg or "terminate" in sim_msg.lower(),
            "sim_msg": sim_msg,
            "sim_err": sim_err,
            "chk_err": chk_err,
            "time_backend": grab_rec_float("timeBackend"),
            "time_compile": grab_rec_float("timeCompile"),
            "time_sim": grab_rec_float("timeSimulation"),
            "time_total": grab_rec_float("timeTotal"),
            "raw_out": out,
        }


def load_csv(path: str) -> list[dict[str, float]]:
    with open(path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows = []
        for r in reader:
            rows.append({k: float(v) for k, v in r.items() if k is not None and v != ""})
        return rows


def rope_length(row: dict[str, float], radii: tuple[float, ...], prefix: str = "rope") -> float:
    if f"{prefix}.L_total" in row:
        return row[f"{prefix}.L_total"]
    n = len(radii)
    seg_sum = sum(row[f"{prefix}.L_seg[{i}]"] for i in range(1, n + 2))
    arc_sum = sum(radii[k - 1] * row[f"{prefix}.wrap[{k}]"] for k in range(1, n + 1))
    return seg_sum + arc_sum


def count_model_lines(file_path: Path, model_name: str) -> int:
    lines = file_path.read_text(encoding="utf-8").splitlines()
    start = None
    for i, line in enumerate(lines):
        if re.match(rf"^\s*model\s+{re.escape(model_name)}\b", line):
            start = i
        elif start is not None and re.match(rf"^\s*end\s+{re.escape(model_name)}\s*;", line):
            return i - start + 1
    return 0


# ---------------------------------------------------------------------------
# Harness fail-closed self-test (--self-test)
# ---------------------------------------------------------------------------
def run_self_test() -> dict[str, Any]:
    cases: list[dict[str, Any]] = []

    def add(name: str, passed: bool, detail: str):
        status = "PASS" if passed else "FAIL"
        print(f"[SELF-TEST {status}] {name} — {detail}")
        cases.append({"name": name, "passed": passed, "detail": detail})

    # 1. NaN rejection in trajectory & finite_max
    nan_rows = [
        {"time": 0.0, "y": 1.0},
        {"time": 0.5, "y": float("nan")},
        {"time": 1.0, "y": 1.0},
    ]
    ok_nan, msg_nan = validate_trajectory(nan_rows, ["y"], expected_stop=1.0, min_samples=3)
    mx_nan = finite_max([0.0, abs(float("nan") - 1.0)])
    add("reject_nan_dataset", (not ok_nan) and (not check_finite_bound(mx_nan, 1e-6)),
        f"validate=({ok_nan}, {msg_nan}), finite_max={mx_nan}")

    # 2. Inf rejection
    inf_rows = [{"time": 0.0, "y": 0.0}, {"time": 1.0, "y": float("inf")}]
    ok_inf, msg_inf = validate_trajectory(inf_rows, ["y"], expected_stop=1.0, min_samples=2)
    add("reject_inf_dataset", not ok_inf, f"validate=({ok_inf}, {msg_inf})")

    # 3. Truncated 100 s run (stops at 0.01 s)
    trunc_rows = [{"time": 0.0, "y": 1.0}, {"time": 0.01, "y": 1.0}]
    ok_tr, msg_tr = validate_trajectory(trunc_rows, ["y"], expected_stop=100.0, min_samples=2001)
    add("reject_truncated_100s_dataset", not ok_tr, f"validate=({ok_tr}, {msg_tr})")

    # 4. Non-monotonic timestamps
    nonmono_rows = [{"time": 0.0, "y": 1.0}, {"time": 0.5, "y": 1.0}, {"time": 0.4, "y": 1.0}]
    ok_nm, msg_nm = validate_trajectory(nonmono_rows, ["y"], expected_stop=0.4, min_samples=3)
    add("reject_nonmonotonic_time", not ok_nm, f"validate=({ok_nm}, {msg_nm})")

    # 5. Build/translation error must NOT pass a negative refusal check
    fake_build_fail = {
        "success": False,
        "build_failed": True,
        "sim_msg": "Failed to build model: SollabQualification.T19_OverlappingDisks",
        "sim_err": "Error: Translation failed",
        "result_file": "",
    }
    ok_bf, msg_bf = check_refusal(fake_build_fail, ["overlap", "pulleyplane"])
    add("reject_build_failure_as_refusal", not ok_bf, f"check_refusal=({ok_bf}, {msg_bf})")

    # 6. Unrelated runtime error must NOT pass a specific refusal check
    fake_wrong_cat = {
        "success": False,
        "build_failed": False,
        "sim_msg": "Simulation execution failed: division by zero",
        "sim_err": "",
        "result_file": "",
    }
    ok_wc, msg_wc = check_refusal(fake_wrong_cat, ["overlap", "pulleyplane"])
    add("reject_wrong_refusal_category", not ok_wc, f"check_refusal=({ok_wc}, {msg_wc})")

    # 7. Valid trajectory (including extra event rows) + valid refusal + independent polar length check
    good_rows = [
        {"time": 0.0, "y": 1.0},
        {"time": 0.25, "y": 1.0},
        {"time": 0.5, "y": 1.0},
        {"time": 0.5, "y": 1.0},  # duplicate event row permitted
        {"time": 1.0, "y": 1.0},
    ]
    ok_good, msg_good = validate_trajectory(good_rows, ["y"], expected_stop=1.0, expected_dt=0.5, min_samples=3)
    fake_valid_ref = {
        "success": False,
        "build_failed": False,
        "sim_msg": 'Assertion failed: ((...)) --> "PlanarRope: initial pulley disk overlap between pulleys 1 and 2 on plane 1"',
        "sim_err": "",
        "result_file": "",
    }
    ok_vr, msg_vr = check_refusal(fake_valid_ref, ["initial pulley disk overlap between pulleys"], require_init_failure=True)
    L_polar = two_pulley_oblique_polar_length(1.3, 1.4)
    add("accept_valid_inputs_and_polar_length", ok_good and ok_vr and math.isfinite(L_polar) and L_polar > 5.0,
        f"traj=({ok_good}, {msg_good}), refusal=({ok_vr}, {msg_vr}), L_polar(1.3,1.4)={L_polar:.6f}")

    # 8. R1 regression: real OMC wrapper-name preamble with unrelated division-by-zero must FAIL Q17
    fake_q17_wrong = {
        "success": False,
        "build_failed": False,
        "sim_msg": (
            "LOG_SUCCESS | info | The initialization finished successfully without homotopy method.\n"
            "LOG_ASSERT | error | division by zero at time 0.500000\n"
            "Simulation execution failed for model: Wrap_q17_upper_assert\n"
        ),
        "sim_err": "",
        "result_file": "",
    }
    ok_q17w, msg_q17w = check_refusal(fake_q17_wrong, ["exited smooth (0, 2*pi) wrap domain"])
    add("reject_wrapper_name_collision_q17", not ok_q17w, f"check_refusal=({ok_q17w}, {msg_q17w})")

    # 9. R1 regression: real OMC wrapper-name preamble with unrelated division-by-zero must FAIL Q19
    fake_q19_wrong = {
        "success": False,
        "build_failed": False,
        "sim_msg": (
            "LOG_SUCCESS | info | The initialization finished successfully without homotopy method.\n"
            "LOG_ASSERT | error | division by zero at time 0.250000\n"
            "Simulation execution failed for model: Wrap_q19_slack_assert\n"
        ),
        "sim_err": "",
        "result_file": "",
    }
    ok_q19w, msg_q19w = check_refusal(fake_q19_wrong, ["rope tension became non-positive (slack"])
    add("reject_wrapper_name_collision_q19", not ok_q19w, f"check_refusal=({ok_q19w}, {msg_q19w})")

    # 10. R1 regression: Q21 initializing cleanly then failing at t=0.02 must FAIL require_init_failure
    fake_q21_post_init = {
        "success": False,
        "build_failed": False,
        "sim_msg": (
            "LOG_SUCCESS | info | The initialization finished successfully without homotopy method.\n"
            "LOG_ASSERT | error | division by zero at time 0.020000\n"
            "Simulation execution failed for model: Wrap_q21_fixed_bad\n"
        ),
        "sim_err": "",
        "result_file": "",
    }
    ok_q21w, msg_q21w = check_refusal(
        fake_q21_post_init,
        ["assertion failed during initialization", "terminated by an assertion at initialization", "error in initialization"],
        require_init_failure=True,
    )
    add("reject_q21_post_init_runtime_error", not ok_q21w, f"check_refusal=({ok_q21w}, {msg_q21w})")

    # 11. R2 regression: 2,000 duplicate copies of t=0 plus one row at t=100 must FAIL 100 s grid coverage
    padded_rows = [{"time": 0.0, "y": 1.0} for _ in range(2000)] + [{"time": 100.0, "y": 1.0}]
    ok_pad, msg_pad = validate_trajectory(padded_rows, ["y"], expected_stop=100.0, expected_dt=0.05, min_samples=2001)
    add("reject_duplicate_timestamp_padding", not ok_pad, f"validate=({ok_pad}, {msg_pad})")

    # 12. R2 regression: missing interior grid sample (t=50.0) even with extra event rows must FAIL
    missing_mid_rows = [{"time": round(k * 0.05, 6), "y": 1.0} for k in range(2001) if k != 1000]
    # Add 5 extra non-grid event rows near t=1.0 so total distinct count >= 2001, yet t=50.0 is missing
    for eps in (0.001, 0.002, 0.003, 0.004, 0.005):
        missing_mid_rows.append({"time": 1.0 + eps, "y": 1.0})
    missing_mid_rows.sort(key=lambda r: r["time"])
    ok_mid, msg_mid = validate_trajectory(missing_mid_rows, ["y"], expected_stop=100.0, expected_dt=0.05, min_samples=2001)
    add("reject_missing_interior_grid_point", not ok_mid, f"validate=({ok_mid}, {msg_mid})")

    passed = sum(1 for c in cases if c["passed"])
    return {
        "self_test": True,
        "passed": passed,
        "total": len(cases),
        "all_passed": passed == len(cases),
        "cases": cases,
    }


# ---------------------------------------------------------------------------
# Qualification checks (Q01 - Q26)
# ---------------------------------------------------------------------------
def run_all_checks(runner: OmcRunner, repo_root: Path) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []

    def record(cid: str, title: str, passed: bool, detail: str, warnings: str = "", metrics: dict | None = None):
        status = "PASS" if passed else "FAIL"
        print(f"[{status}] {cid}: {title} — {detail}")
        if warnings:
            print(f"       warnings: {warnings[:240]}")
        results.append({
            "id": cid, "title": title, "passed": passed,
            "detail": detail, "warnings": warnings, "metrics": metrics or {},
        })

    # Q01: Geometry functions probe
    r = runner.simulate_case("q01_geom", "SollabQualification.T16_GeometryProbe")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        rows = load_csv(r["result_file"])
        req = ["L_ext", "u_ext[1]", "u_ext[2]", "L_int", "u_int[1]", "u_int[2]",
               "L_pp", "u_pp[1]", "u_pp[2]", "w_90", "w_180", "w_270"]
        v_ok, v_msg = validate_trajectory(rows, req, expected_stop=0.01, min_samples=2)
        if v_ok:
            row = rows[0]
            mx = finite_max([
                abs(row["L_ext"] - 12.0), abs(row["u_ext[1]"] - 12 / 13), abs(row["u_ext[2]"] + 5 / 13),
                abs(row["L_int"] - 4.0), abs(row["u_int[1]"] - 4 / 5), abs(row["u_int[2]"] - 3 / 5),
                abs(row["L_pp"] - 5.0), abs(row["u_pp[1]"] - 3 / 5), abs(row["u_pp[2]"] - 4 / 5),
                abs(row["w_90"] - math.pi / 2), abs(row["w_180"] - math.pi), abs(row["w_270"] - 1.5 * math.pi),
            ])
            ok = check_finite_bound(mx, 1e-12) and r["sim_err"] == "" and r["chk_err"] == ""
            det = f"max_err={mx:.2e}, warnings={len(r['sim_err'])}"
        else:
            det = v_msg
    record("Q01", "Sollab.Geometry signedTangent & wrapSweep", ok, det, r["sim_err"])

    # Q02: Direct taut tether (nPulleys = 0)
    r = runner.simulate_case("q02_tether", "SollabQualification.T01_DirectTether")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        rows = load_csv(r["result_file"])
        v_ok, v_msg = validate_trajectory(rows, ["totalEnergy", "rope.T", "T_analytic", "rope.totalPower"],
                                          expected_stop=2.0, expected_dt=0.01, min_samples=201)
        if v_ok:
            e0 = rows[0]["totalEnergy"]
            de = finite_max(abs(x["totalEnergy"] - e0) for x in rows)
            dtens = finite_max(abs(x["rope.T"] - x["T_analytic"]) for x in rows)
            dpow = finite_max(abs(x["rope.totalPower"]) for x in rows)
            ok = (check_finite_bound(de, 1e-6) and check_finite_bound(dtens, 1e-8)
                  and check_finite_bound(dpow, 1e-10) and r["sim_err"] == "")
            det = f"2s ({len(rows)} rows): max|dE|={de:.2e} J, max|T-T_exact|={dtens:.2e} N, max|P|={dpow:.2e} W"
        else:
            det = v_msg
    record("Q02", "Direct taut tether (nPulleys=0, 2s transient)", ok, det, r["sim_err"])

    # Q03: Atwood + transverse velocity bias + route reversal (4 initial-snapshot variants)
    errs_q03 = []
    warns_q03 = []
    for moving in (False, True):
        for rev in (False, True):
            tag = f"q03_atwood_m{int(moving)}_r{int(rev)}"
            mod = f"vx_light={1.0 if moving else 0.0}, reverseRoute={'true' if rev else 'false'}"
            r = runner.simulate_case(tag, "SollabQualification.T02_AtwoodTransverseBias", extra_mod=mod)
            if not r["success"]:
                errs_q03.append(math.nan)
                continue
            rows = load_csv(r["result_file"])
            v_ok, _ = validate_trajectory(rows, ["rope.T", "a_light[2]", "a_heavy[2]",
                                                 "mountForceWorld[1]", "mountForceWorld[2]", "rope.totalPower"],
                                          expected_stop=0.05, min_samples=2)
            if not v_ok:
                errs_q03.append(math.nan)
                continue
            warns_q03.append(r["sim_err"])
            row = rows[0]
            T_exp = 303.0 / 20.0 if moving else 15.0
            e = finite_max([
                abs(row["rope.T"] - T_exp),
                abs(rope_length(row, (0.5,)) - (9.0 + math.pi / 2.0)),
                abs(row["a_light[2]"] - (T_exp - 10.0)),
                abs(row["a_heavy[2]"] - (T_exp / 3.0 - 10.0)),
                abs(row["mountForceWorld[1]"]),
                abs(row["mountForceWorld[2]"] + 2.0 * T_exp),
                abs(row["rope.totalPower"]),
            ])
            errs_q03.append(e)
    mx = finite_max(errs_q03)
    w_all = " ".join(w for w in warns_q03 if w)
    record("Q03", "mech_sb Atwood transverse bias (15 vs 303/20) & reversal (t=0 snapshot)",
           check_finite_bound(mx, 1e-10) and w_all == "", f"4/4 variants max_err={mx:.2e}", w_all)

    # Q04: External unequal-radius common tangent (R=(6,1), T=53/11, t=0 snapshot)
    r = runner.simulate_case("q04_ext", "SollabQualification.T03_TwoPulleyExternal")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        rows = load_csv(r["result_file"])
        v_ok, v_msg = validate_trajectory(rows, ["rope.T", "a_zbase[1]", "a_zbase[2]", "a_B[1]", "a_B[2]",
                                                 "rope.u[2,1]", "rope.u[2,2]", "rope.totalPower"],
                                          expected_stop=0.05, min_samples=2)
        if v_ok:
            row = rows[0]
            mx = finite_max([
                abs(row["rope.T"] - 53 / 11),
                abs(row["a_zbase[1]"] - 159 / 143),
                abs(row["a_zbase[2]"] + 3337 / 286),
                abs(row["a_B[1]"]),
                abs(row["a_B[2]"] + 57 / 11),
                abs(row["rope.u[2,1]"] - 12 / 13),
                abs(row["rope.u[2,2]"] + 5 / 13),
                abs(row["rope.totalPower"]),
            ])
            ok = check_finite_bound(mx, 1e-10) and r["sim_err"] == ""
            det = f"t=0: T={row['rope.T']:.10f} (53/11), max_err={mx:.2e}"
        else:
            det = v_msg
    record("Q04", "mech_sb external unequal-radius common tangent (53/11, t=0 snapshot)", ok, det, r["sim_err"])

    # Q05: Internal unequal-radius crossed common tangent (R=(2,1), T=50/3, t=0 snapshot)
    r = runner.simulate_case("q05_int", "SollabQualification.T04_TwoPulleyInternal")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        rows = load_csv(r["result_file"])
        v_ok, v_msg = validate_trajectory(rows, ["rope.T", "a_zbase[1]", "a_zbase[2]", "a_B[1]", "a_B[2]",
                                                 "rope.u[2,1]", "rope.u[2,2]", "rope.L_seg[2]", "rope.totalPower"],
                                          expected_stop=0.05, min_samples=2)
        if v_ok:
            row = rows[0]
            mx = finite_max([
                abs(row["rope.T"] - 50 / 3),
                abs(row["a_zbase[1]"] - 10 / 3),
                abs(row["a_zbase[2]"] + 10 / 3),
                abs(row["a_B[1]"]),
                abs(row["a_B[2]"] - 20 / 3),
                abs(row["rope.u[2,1]"] - 4 / 5),
                abs(row["rope.u[2,2]"] - 3 / 5),
                abs(row["rope.L_seg[2]"] - 4.0),
                abs(row["rope.totalPower"]),
            ])
            ok = check_finite_bound(mx, 1e-10) and r["sim_err"] == ""
            det = f"t=0: T={row['rope.T']:.10f} (50/3), max_err={mx:.2e}"
        else:
            det = v_msg
    record("Q05", "mech_sb internal crossed common tangent (50/3, t=0 snapshot)", ok, det, r["sim_err"])

    # Q06: Eccentric rotating carrier (phi0=0 and relabeled phi0=pi/2, t=0 snapshot)
    errs_q06 = []
    warns_q06 = []
    for tag, mod in [("q06_ecc0", "animate=false"),
                     ("q06_ecc90", f"animate=false, phi0={math.pi/2:.17g}, r_mount_local={{0.0, -1.0}}")]:
        r = runner.simulate_case(tag, "Sollab.Examples.EccentricCarrierRope", extra_mod=mod)
        if not r["success"]:
            errs_q06.append(math.nan)
            continue
        rows = load_csv(r["result_file"])
        v_ok, _ = validate_trajectory(rows, ["rope.T", "alpha_carrier", "a_B[1]", "a_B[2]",
                                             "hingeForceOnCarrier[1]", "hingeForceOnCarrier[2]",
                                             "mountPower", "rope.totalPower"],
                                      expected_stop=0.1, min_samples=2)
        if not v_ok:
            errs_q06.append(math.nan)
            continue
        warns_q06.append(r["sim_err"])
        row = rows[0]
        errs_q06.append(finite_max([
            abs(row["rope.T"] - 10 / 3),
            abs(row["alpha_carrier"] - 5 / 3),
            abs(row["a_B[1]"] + 10 / 3),
            abs(row["a_B[2]"] + 10.0),
            abs(row["hingeForceOnCarrier[1]"] + 10 / 3),
            abs(row["hingeForceOnCarrier[2]"] - 50 / 3),
            abs(row["mountPower"] - 20 / 3),
            abs(row["rope.totalPower"]),
        ]))
    mx = finite_max(errs_q06)
    w_all = " ".join(w for w in warns_q06 if w)
    record("Q06", "mech_sb eccentric rotating carrier (10/3, 5/3) & relabeling (t=0 snapshot)",
           check_finite_bound(mx, 1e-10) and w_all == "", f"both labelings max_err={mx:.2e}", w_all)

    # Q07: Translating wedge + pulley (nominal T=15 t=0 snapshot + contact separation refusal a=1,b=2)
    r_nom = runner.simulate_case("q07_wedge_nom", "SollabQualification.T06_TranslatingWedgePulley")
    r_slk = runner.simulate_case("q07_wedge_slack", "SollabQualification.T06_TranslatingWedgePulley",
                                 extra_mod="a_mass=1.0, b_mass=2.0")
    ok = False
    det = r_nom["sim_msg"]
    if r_nom["success"]:
        rows = load_csv(r_nom["result_file"])
        v_ok, v_msg = validate_trajectory(rows, ["rope.T", "a_wedge_x", "a_A[1]", "a_A[2]",
                                                 "a_B[1]", "a_B[2]", "N_upper", "N_side", "N_bottom"],
                                          expected_stop=0.05, min_samples=2)
        if v_ok:
            row = rows[0]
            mx = finite_max([
                abs(row["rope.T"] - 15.0),
                abs(row["a_wedge_x"] - 2.5),
                abs(row["a_A[1]"] + 1.5),
                abs(row["a_A[2]"] + 3.0),
                abs(row["a_B[1]"] - 2.5),
                abs(row["a_B[2]"] - 5.0),
                abs(row["N_upper"] - 32.5),
                abs(row["N_side"] - 2.5),
                abs(row["N_bottom"] - 70.0),
            ])
            sep_ok, sep_msg = check_refusal(r_slk, ["side wall contact separated (n_side <= 0)"], require_init_failure=True)
            ok = check_finite_bound(mx, 1e-10) and sep_ok and r_nom["sim_err"] == ""
            det = f"t=0 nominal max_err={mx:.2e}, separation(a=1,b=2,N_side=-560/359) refused={sep_ok} ({sep_msg})"
        else:
            det = v_msg
    record("Q07", "mech_sb translating wedge + pulley (t=0 T=15 & contact separation refusal)", ok, det, r_nom["sim_err"])

    # Q08: Two independent ropes sharing one fixed pulley hub (t=0 snapshot; see Q24 for dynamically coupled two-rope)
    r = runner.simulate_case("q08_two_ropes", "SollabQualification.T07_TwoRopesOneGroove")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        rows = load_csv(r["result_file"])
        v_ok, v_msg = validate_trajectory(rows, ["rope1.T", "rope2.T", "totalHubForceOnWorld[1]", "totalHubForceOnWorld[2]"],
                                          expected_stop=0.05, min_samples=2)
        if v_ok:
            row = rows[0]
            mx = finite_max([abs(row["rope1.T"] - 15.0), abs(row["rope2.T"] - 30.0),
                             abs(row["totalHubForceOnWorld[1]"]), abs(row["totalHubForceOnWorld[2]"] + 90.0)])
            ok = check_finite_bound(mx, 1e-10) and r["sim_err"] == ""
            det = f"t=0: T1={row['rope1.T']:.6f}, T2={row['rope2.T']:.6f}, hubFy={row['totalHubForceOnWorld[2]']:.6f}"
        else:
            det = v_msg
    record("Q08", "mech_sb two independent ropes on one fixed pulley hub (t=0 snapshot)", ok, det, r["sim_err"])

    # Q09: Two grooves sharing one translating carrier + Galilean boost + reversal (t=0 snapshot)
    errs_q09 = []
    warns_q09 = []
    for tag, mod in [("q09_fwd_v2", "vx_boost=2.0, reverseRoute=false"),
                     ("q09_fwd_v0", "vx_boost=0.0, reverseRoute=false"),
                     ("q09_rev_v2", "vx_boost=2.0, reverseRoute=true")]:
        r = runner.simulate_case(tag, "SollabQualification.T08_TwoGroovesOneCarrier", extra_mod=mod)
        if not r["success"]:
            errs_q09.append(math.nan)
            continue
        rows = load_csv(r["result_file"])
        v_ok, _ = validate_trajectory(rows, ["rope.T", "rightPulleyForce[1]", "rightPulleyForce[2]",
                                             "leftPulleyForce[1]", "leftPulleyForce[2]"],
                                      expected_stop=0.05, min_samples=2)
        if not v_ok:
            errs_q09.append(math.nan)
            continue
        warns_q09.append(r["sim_err"])
        row = rows[0]
        t_exp = 36.0 / 11.0
        errs_q09.append(finite_max([
            abs(row["rope.T"] - t_exp),
            abs(row["rightPulleyForce[1]"] - t_exp),
            abs(row["rightPulleyForce[2]"] + t_exp),
            abs(row["leftPulleyForce[1]"] + t_exp),
            abs(row["leftPulleyForce[2]"] + t_exp),
        ]))
    mx = finite_max(errs_q09)
    w_all = " ".join(w for w in warns_q09 if w)
    record("Q09", "mech_sb two grooves one carrier (36/11), boost & reversal (t=0 snapshot)",
           check_finite_bound(mx, 1e-10) and w_all == "", f"3/3 variants max_err={mx:.2e}", w_all)

    # Q10: 4-pulley Y_center_end self-anchor (ThreeMovablePulley with explicit endMountPulley=2, t=0 snapshot)
    r = runner.simulate_case("q10_threemov", "Sollab.Examples.ThreeMovablePulley", extra_mod="animate=false")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        rows = load_csv(r["result_file"])
        v_ok, v_msg = validate_trajectory(rows, ["a_X", "a_Y", "a_Z", "rope.T"],
                                          expected_stop=0.1, min_samples=2)
        if v_ok:
            row = rows[0]
            L_ref = (
                -3 * math.atan(16 / 7 - 3 * math.sqrt(23) / 7)
                - math.atan(8 / 15 - math.sqrt(19) / 15)
                - math.atan(16 / 63 - math.sqrt(67) / 63)
                - 3 * math.atan(8 / 7 - 3 * math.sqrt(11) / 7)
                + math.sqrt(11) + math.sqrt(19) + math.sqrt(23) + math.sqrt(67)
                + 2 * math.sqrt(17) + 5 * math.pi
            )
            L_actual = rope_length(row, (1.0, 2.0, 1.0, 1.0))
            mx = finite_max([
                abs(L_actual - L_ref),
                abs(row["a_X"] - 1.576188657673507),
                abs(row["a_Y"] - 12.08046329277209),
                abs(row["a_Z"] - 4.415993714890841),
                abs(row["rope.T"] - 8.614539830697494),
            ])
            ok = check_finite_bound(mx, 1e-10) and r["sim_err"] == ""
            det = f"t=0 (endMountPulley=2): L0_err={abs(L_actual-L_ref):.2e}, max_acc_T_err={mx:.2e}"
        else:
            det = v_msg
    record("Q10", "mech_sb 4-pulley Y_center_end self-anchor (ThreeMovablePulley, t=0 snapshot)", ok, det, r["sim_err"])

    # Q11: Redirected movable pulley + spring (equilibrium & exact 5s harmonic trajectory)
    r_eq = runner.simulate_case("q11_redir_eq", "Sollab.Examples.RedirectedPulleySpring",
                                extra_mod="animate=false, qA0=1.0, qB0=0.5", stop_time=0.5, intervals=50)
    r_osc = runner.simulate_case("q11_redir_osc", "Sollab.Examples.RedirectedPulleySpring",
                                 extra_mod="animate=false", stop_time=5.0, intervals=500, tolerance=1e-10)
    ok = False
    det = r_osc["sim_msg"]
    if r_eq["success"] and r_osc["success"]:
        eq_rows = load_csv(r_eq["result_file"])
        osc_rows = load_csv(r_osc["result_file"])
        v1, m1 = validate_trajectory(eq_rows, ["q_A", "q_B", "rope.T"], expected_stop=0.5, expected_dt=0.01, min_samples=51)
        v2, m2 = validate_trajectory(osc_rows, ["q_A", "q_B", "rope.T"], expected_stop=5.0, expected_dt=0.01, min_samples=501)
        if v1 and v2:
            eq_err = finite_max(
                finite_max([abs(x["q_A"] - 1.0), abs(x["q_B"] - 0.5), abs(x["rope.T"] - 20.0)])
                for x in eq_rows
            )
            w = math.sqrt(20.0 / 11.0)
            osc_err = finite_max(
                finite_max([
                    abs(x["q_A"] - (1.0 + 0.5 * math.cos(w * x["time"]))),
                    abs(x["q_B"] - (0.5 + 0.25 * math.cos(w * x["time"]))),
                    abs(x["rope.T"] - (20.0 + (20.0 / 11.0) * math.cos(w * x["time"]))),
                ])
                for x in osc_rows
            )
            ok = check_finite_bound(eq_err, 1e-10) and check_finite_bound(osc_err, 5e-7) and r_osc["sim_err"] == ""
            det = f"eq_err={eq_err:.2e}, 5s_harmonic_max_err={osc_err:.2e}"
        else:
            det = f"traj invalid: eq={m1}, osc={m2}"
    record("Q11", "mech_sb redirected movable pulley + spring (w^2=20/11, 5s transient)", ok, det, r_osc["sim_err"])

    # Q12 & Q13: Independent polar RK4 transient oracle (primary & mounted_primary)
    for cid, oname, tag, model in [
        ("Q12", "primary", "q12_oracle_primary", "SollabQualification.T09_OraclePrimary"),
        ("Q13", "mounted", "q13_oracle_mounted", "SollabQualification.T10_OracleMounted"),
    ]:
        r = runner.simulate_case(tag, model, stop_time=0.125, intervals=128, tolerance=1e-12)
        ok = False
        det = r["sim_msg"]
        if r["success"]:
            ref = run_polar_rk4_oracle(oname)
            rows = load_csv(r["result_file"])
            req = ["rigidR.r[1]", "rigidR.r[2]", "rigidR.phi", "particleP.r[1]", "particleP.r[2]",
                   "rigidR.v[1]", "rigidR.v[2]", "rigidR.w", "particleP.v[1]", "particleP.v[2]", "rope.T"]
            v_ok, v_msg = validate_trajectory(rows, req, expected_stop=0.125, expected_dt=1.0 / 1024.0, min_samples=129)
            if v_ok:
                by_t = {round(x["time"], 10): x for x in rows}
                q_errs, v_errs, t_errs = [], [], []
                missing_t = 0
                for t_ref, z_ref, T_ref in ref:
                    row = by_t.get(round(t_ref, 10))
                    if row is None:
                        missing_t += 1
                        continue
                    q_sim = (row["rigidR.r[1]"], row["rigidR.r[2]"], row["rigidR.phi"],
                             row["particleP.r[1]"], row["particleP.r[2]"])
                    v_sim = (row["rigidR.v[1]"], row["rigidR.v[2]"], row["rigidR.w"],
                             row["particleP.v[1]"], row["particleP.v[2]"])
                    q_errs.extend(abs(a - b) for a, b in zip(q_sim, z_ref[:5]))
                    v_errs.extend(abs(a - b) for a, b in zip(v_sim, z_ref[5:]))
                    t_errs.append(abs(row["rope.T"] - T_ref))
                max_q = finite_max(q_errs)
                max_v = finite_max(v_errs)
                max_T = finite_max(t_errs)
                ok = (missing_t == 0 and check_finite_bound(max_q, 1e-8)
                      and check_finite_bound(max_v, 1e-7) and check_finite_bound(max_T, 1e-7)
                      and r["sim_err"] == "")
                det = f"129 samples (missing={missing_t}) max|dq|={max_q:.2e}, max|dv|={max_v:.2e}, max|dT|={max_T:.2e}"
            else:
                det = v_msg
        record(cid, f"Independent polar-RK4 transient oracle ({oname})", ok, det, r["sim_err"])

    # Q14: TwoPulleyOblique nominal + 100 s long-run + independent polar length + visual/spin/reversal/legacy parity
    r_vis_on = runner.simulate_case("q14_2p_vison", "Sollab.Examples.TwoPulleyOblique",
                                    extra_mod="animate=true, animateKinematicSpin=false", stop_time=2.0, intervals=200, tolerance=1e-8)
    r_vis_spin = runner.simulate_case("q14_2p_visspin", "Sollab.Examples.TwoPulleyOblique",
                                      extra_mod="animate=true, animateKinematicSpin=true", stop_time=2.0, intervals=200, tolerance=1e-8)
    r_vis_off = runner.simulate_case("q14_2p_visoff", "Sollab.Examples.TwoPulleyOblique",
                                     extra_mod="animate=false", stop_time=2.0, intervals=200, tolerance=1e-8)
    r_rev = runner.simulate_case("q14_2p_rev", "SollabQualification.T17_TwoPulleyReversed",
                                 stop_time=2.0, intervals=200, tolerance=1e-8)
    r_leg = runner.simulate_case("q14_2p_legacy", "SollabRope.TwoPulleyOblique",
                                 stop_time=2.0, intervals=200, tolerance=1e-8, load_legacy=True)
    r_100s = runner.simulate_case("q14_2p_100s", "Sollab.Examples.TwoPulleyOblique",
                                  extra_mod="animate=false", stop_time=100.0, intervals=2000, tolerance=1e-10)
    ok = False
    det = "run failed"
    q14_metrics: dict[str, Any] = {"new_backend_s": r_vis_on["time_backend"], "legacy_backend_s": r_leg["time_backend"]}
    if all(x["success"] for x in (r_vis_on, r_vis_spin, r_vis_off, r_rev, r_100s)):
        rows_on = load_csv(r_vis_on["result_file"])
        rows_sp = load_csv(r_vis_spin["result_file"])
        rows_off = load_csv(r_vis_off["result_file"])
        rows_rev = load_csv(r_rev["result_file"])
        rows100 = load_csv(r_100s["result_file"])
        v_checks = [
            validate_trajectory(rows_on, ["y1", "y2", "rope.T"], expected_stop=2.0, expected_dt=0.01, min_samples=201),
            validate_trajectory(rows_sp, ["y1", "y2", "rope.T"], expected_stop=2.0, expected_dt=0.01, min_samples=201),
            validate_trajectory(rows_off, ["y1", "y2", "rope.T"], expected_stop=2.0, expected_dt=0.01, min_samples=201),
            validate_trajectory(rows_rev, ["y1", "y2", "rope.T"], expected_stop=2.0, expected_dt=0.01, min_samples=201),
            validate_trajectory(rows100, ["y1", "y2", "totalEnergy", "rope.phaseResidual[1]",
                                          "rope.phaseResidual[2]", "rope.unitNormResidual[1]", "rope.unitNormResidual[2]"],
                                expected_stop=100.0, expected_dt=0.05, min_samples=2001),
        ]
        if all(v[0] for v in v_checks):
            a = {round(x["time"], 6): x for x in rows_on}
            a_sp = {round(x["time"], 6): x for x in rows_sp}
            b = {round(x["time"], 6): x for x in rows_off}
            c = {round(x["time"], 6): x for x in rows_rev}
            ts = sorted(set(a) & set(a_sp) & set(b) & set(c))
            vis_diff = finite_max(finite_max([abs(a[t]["y1"] - b[t]["y1"]), abs(a[t]["y2"] - b[t]["y2"]),
                                              abs(a[t]["rope.T"] - b[t]["rope.T"])]) for t in ts)
            spin_diff = finite_max(finite_max([abs(a_sp[t]["y1"] - b[t]["y1"]), abs(a_sp[t]["y2"] - b[t]["y2"]),
                                               abs(a_sp[t]["rope.T"] - b[t]["rope.T"])]) for t in ts)
            rev_diff = finite_max(finite_max([abs(b[t]["y1"] - c[t]["y1"]), abs(b[t]["y2"] - c[t]["y2"]),
                                              abs(b[t]["rope.T"] - c[t]["rope.T"])]) for t in ts)
            if r_leg["success"]:
                rows_leg = load_csv(r_leg["result_file"])
                v_leg, _ = validate_trajectory(rows_leg, ["y1", "y2"], expected_stop=2.0, expected_dt=0.01, min_samples=201)
                if v_leg:
                    d = {round(x["time"], 6): x for x in rows_leg}
                    ts_leg = sorted(set(b) & set(d))
                    leg_diff = finite_max(finite_max([abs(b[t]["y1"] - d[t]["y1"]), abs(b[t]["y2"] - d[t]["y2"])]) for t in ts_leg)
                    leg_ok = len(ts_leg) >= 201 and check_finite_bound(leg_diff, 1e-5)
                    leg_str = f"legacy_y1y2_diff={leg_diff:.2e}"
                else:
                    leg_ok = False
                    leg_str = "legacy_traj_invalid"
            else:
                leg_ok = True
                leg_str = "legacy_unavailable_on_omc"

            e0 = rows100[0]["totalEnergy"]
            de100 = finite_max(abs(x["totalEnergy"] - e0) for x in rows100)
            ph100 = finite_max(finite_max([x["rope.phaseResidual[1]"], x["rope.phaseResidual[2]"]]) for x in rows100)
            un100 = finite_max(finite_max([x["rope.unitNormResidual[1]"], x["rope.unitNormResidual[2]"]]) for x in rows100)

            # Independent polar-circle geometric length reconstruction across all 2001+ samples of 100 s run
            L_polar_0 = two_pulley_oblique_polar_length(rows100[0]["y1"], rows100[0]["y2"])
            L_polar_init_err = abs(L_polar_0 - rope_length(rows100[0], (0.35, 0.25)))
            L_polar_drift = finite_max(
                abs(two_pulley_oblique_polar_length(x["y1"], x["y2"]) - L_polar_0) for x in rows100
            )

            q14_metrics.update({
                "samples_100s": len(rows100),
                "de100_J": de100,
                "phaseResidual_chord": ph100,
                "unitNormResidual": un100,
                "polar_L0_err_m": L_polar_init_err,
                "polar_L_drift_100s_m": L_polar_drift,
            })
            ok = (len(ts) >= 201 and check_finite_bound(vis_diff, 1e-12) and check_finite_bound(spin_diff, 1e-5)
                  and check_finite_bound(rev_diff, 1e-5) and leg_ok
                  and check_finite_bound(de100, 1e-5) and check_finite_bound(ph100, 1e-5)
                  and check_finite_bound(un100, 1e-13)
                  and check_finite_bound(L_polar_init_err, 1e-12)
                  and check_finite_bound(L_polar_drift, 1e-5)
                  and r_vis_on["sim_err"] == "")
            det = (f"vis_diff={vis_diff:.2e}, spin_diff={spin_diff:.2e}, rev_diff={rev_diff:.2e}, "
                   f"{leg_str}, 100s({len(rows100)} rows):|dE|={de100:.2e} J, "
                   f"phaseRes={ph100:.2e} (chord), unitNorm={un100:.2e}, "
                   f"polar|dL|={L_polar_drift:.2e} m (t0_err={L_polar_init_err:.2e} m)")
        else:
            det = "; ".join(m for ok_v, m in v_checks if not ok_v)
    record("Q14", "TwoPulleyOblique invariance, 100s drift & independent polar length",
           ok, det, r_vis_on["sim_err"], metrics=q14_metrics)

    # Q15: SixPulleyOblique y0 parity with legacy (when buildable) + zero warnings + energy/phase
    r_6new = runner.simulate_case("q15_6p_new", "Sollab.Examples.SixPulleyOblique",
                                  stop_time=1.1, intervals=110, tolerance=1e-8)
    r_6leg = runner.simulate_case("q15_6p_legacy", "SollabRope.SixPulleyOblique",
                                  stop_time=1.1, intervals=110, tolerance=1e-8, load_legacy=True)
    ok = False
    det = r_6new["sim_msg"]
    if r_6new["success"]:
        rows6 = load_csv(r_6new["result_file"])
        req6 = ["y0", "totalEnergy"] + [f"rope.phaseResidual[{k}]" for k in range(1, 7)]
        v_ok, v_msg = validate_trajectory(rows6, req6, expected_stop=1.1, expected_dt=0.01, min_samples=111)
        if v_ok:
            rn = {round(x["time"], 6): x for x in rows6}
            e0 = rn[0.0]["totalEnergy"]
            de6 = finite_max(abs(rn[t]["totalEnergy"] - e0) for t in rn)
            ph6 = finite_max(finite_max(rn[t][f"rope.phaseResidual[{k}]"] for k in range(1, 7)) for t in rn)
            y0_end_err = abs(rn[1.1]["y0"] - (-1.4916551))
            if r_6leg["success"]:
                rows6l = load_csv(r_6leg["result_file"])
                v_leg, _ = validate_trajectory(rows6l, ["y0"], expected_stop=1.1, expected_dt=0.01, min_samples=111)
                if v_leg:
                    rl = {round(x["time"], 6): x for x in rows6l}
                    ts = sorted(set(rn) & set(rl))
                    diff6 = finite_max(abs(rn[t]["y0"] - rl[t]["y0"]) for t in ts)
                    leg_ok = len(ts) >= 111 and check_finite_bound(diff6, 1e-5)
                    leg_str = f"legacy_y0_diff={diff6:.2e}, legacy_backend={r_6leg['time_backend']:.2f}s"
                else:
                    leg_ok = False
                    leg_str = "legacy_traj_invalid"
            else:
                leg_ok = check_finite_bound(y0_end_err, 1e-5)
                leg_str = f"y0(1.1)={rn[1.1]['y0']:.7f} (legacy_unavailable_on_omc)"
            ok = (leg_ok and check_finite_bound(de6 / abs(e0), 1e-6)
                  and check_finite_bound(ph6, 1e-5) and r_6new["sim_err"] == "")
            det = (f"{leg_str}, |dE|={de6:.2e} J (rel={de6/abs(e0):.2e}), "
                   f"phaseRes={ph6:.2e} (chord), backend={r_6new['time_backend']:.2f}s")
        else:
            det = v_msg
    record("Q15", "SixPulleyOblique y0 parity, energy, phase & cost vs legacy",
           ok, det, r_6new["sim_err"],
           metrics={"new_backend_s": r_6new["time_backend"], "legacy_backend_s": r_6leg["time_backend"],
                    "legacy_warning_lines": len(r_6leg["sim_err"].splitlines())})

    # Q16: Lower wrap lift-off (m1=3.0) across tol=1e-4, 1e-8, 1e-10 (assert & terminate)
    lift_ok = True
    lift_parts = []
    for tol, stop_mode in [(1e-4, False), (1e-8, False), (1e-10, False), (1e-4, True), (1e-8, True)]:
        tag = f"q16_lift_t{str(tol).replace('.', 'p').replace('-', 'm')}_s{int(stop_mode)}"
        r = runner.simulate_case(
            tag, "Sollab.Examples.TwoPulleyOblique",
            extra_mod=f"m1=3.0, animate=false, stopAtDomainBoundary={'true' if stop_mode else 'false'}",
            stop_time=2.0, intervals=200, tolerance=tol,
        )
        rows = load_csv(r["result_file"]) if r["result_file"] else []
        v_ok, _ = validate_trajectory(rows, ["rope.sin_wrap[2]"], min_samples=2) if rows else (False, "no csv")
        t_end = rows[-1]["time"] if v_ok else math.nan
        # Exact sin(minWrap) = sin(1e-3) ~ 0.001; require stopping strictly before sin_wrap[2] < 0.0005
        min_sin2 = finite_min(x["rope.sin_wrap[2]"] for x in rows) if v_ok else math.nan
        if stop_mode:
            case_ok = (r["success"] and r["terminated"] and v_ok
                       and (1.08 <= t_end <= 1.095) and math.isfinite(min_sin2) and min_sin2 >= 0.0005)
        else:
            ref_ok, _ = check_refusal(r, ["exited smooth (0, 2*pi) wrap domain"], require_dynamic=True)
            case_ok = (ref_ok and v_ok and (1.08 <= t_end <= 1.095)
                       and math.isfinite(min_sin2) and min_sin2 >= 0.0005)
        lift_ok = lift_ok and case_ok
        lift_parts.append(f"tol={tol}/term={stop_mode}:t={t_end:.4f}s,minSin={min_sin2:.5f}({'OK' if case_ok else 'BAD'})")
    record("Q16", "TwoPulley lift-off (m1=3.0) across tol 1e-4..1e-10 (assert & terminate)",
           lift_ok, "; ".join(lift_parts))

    # Q17: Upper 2*pi boundary (assert & terminate)
    r_u_assert = runner.simulate_case("q17_upper_assert", "SollabQualification.T11_UpperBoundary2Pi",
                                      extra_mod="stopAtDomainBoundary=false")
    r_u_term = runner.simulate_case("q17_upper_term", "SollabQualification.T11_UpperBoundary2Pi",
                                    extra_mod="stopAtDomainBoundary=true")
    ref_u_ok, ref_u_msg = check_refusal(r_u_assert, ["exited smooth (0, 2*pi) wrap domain"], require_dynamic=True)
    rows_ut = load_csv(r_u_term["result_file"]) if r_u_term["result_file"] else []
    v_ut, _ = validate_trajectory(rows_ut, ["rope.wrap[1]"], min_samples=2) if rows_ut else (False, "no csv")
    t_ut = rows_ut[-1]["time"] if v_ut else math.nan
    w_ut = rows_ut[-1]["rope.wrap[1]"] if v_ut else math.nan
    ok = (ref_u_ok and r_u_term["success"] and r_u_term["terminated"] and v_ut
          and (0.5 < t_ut < 3.5) and check_finite_bound(abs(w_ut - (2 * math.pi - 1e-3)), 2e-3))
    record("Q17", "Upper 2*pi wrap boundary (assert & terminate)",
           ok, f"assert_refused={ref_u_ok} ({ref_u_msg}), term_t={t_ut:.4f}s, wrap={w_ut:.5f} rad")

    # Q18: Grazing / brief departure followed by re-entry (caught on FIRST crossing!)
    r_gr = runner.simulate_case("q18_grazing", "SollabQualification.T12_GrazingReentry",
                                stop_time=1.0, intervals=20, tolerance=1e-8)
    rows_gr = load_csv(r_gr["result_file"]) if r_gr["result_file"] else []
    v_gr, _ = validate_trajectory(rows_gr, ["time"], min_samples=2) if rows_gr else (False, "no csv")
    t_gr = rows_gr[-1]["time"] if v_gr else math.nan
    t_exp = math.asin(0.08 / 0.095) / math.pi
    ok = r_gr["success"] and r_gr["terminated"] and v_gr and check_finite_bound(abs(t_gr - t_exp), 1e-3)
    record("Q18", "Grazing / brief boundary dip caught on first crossing",
           ok, f"t_stop={t_gr:.5f}s (exact first crossing {t_exp:.5f}s)")

    # Q19: Dynamic slackness transition (assert & terminate)
    r_s_assert = runner.simulate_case("q19_slack_assert", "SollabQualification.T13_DynamicSlack",
                                      extra_mod="stopAtDomainBoundary=false")
    r_s_term = runner.simulate_case("q19_slack_term", "SollabQualification.T13_DynamicSlack",
                                    extra_mod="stopAtDomainBoundary=true")
    ref_s_ok, ref_s_msg = check_refusal(r_s_assert, ["rope tension became non-positive (slack"], require_dynamic=True)
    rows_st = load_csv(r_s_term["result_file"]) if r_s_term["result_file"] else []
    v_st, _ = validate_trajectory(rows_st, ["bob.r[2]"], min_samples=2) if rows_st else (False, "no csv")
    t_st = rows_st[-1]["time"] if v_st else math.nan
    y_st = rows_st[-1]["bob.r[2]"] if v_st else math.nan  # exact slack at cos(theta)=-0.5 => y = +0.5 m
    ok = (ref_s_ok and r_s_term["success"] and r_s_term["terminated"] and v_st
          and check_finite_bound(abs(y_st - 0.5), 1e-3))
    record("Q19", "Dynamic slack transition (T->0, assert & terminate)",
           ok, f"assert_refused={ref_s_ok} ({ref_s_msg}), term_t={t_st:.4f}s, y_slack={y_st:.6f} (exact 0.5)")

    # Q20: Degenerate tangent leg (static & dynamic)
    r_ds = runner.simulate_case("q20_deg_static", "SollabQualification.T14a_DegenerateLegStatic")
    r_dda = runner.simulate_case("q20_deg_dyn_assert", "SollabQualification.T14b_DegenerateLegDynamic",
                                 extra_mod="stopAtDomainBoundary=false")
    r_ddt = runner.simulate_case("q20_deg_dyn_term", "SollabQualification.T14b_DegenerateLegDynamic",
                                 extra_mod="stopAtDomainBoundary=true")
    ref_ds_ok, ref_ds_msg = check_refusal(
        r_ds,
        ["argument of sqrt(rope.radicand[", "degenerate or infeasible tangent geometry"],
        require_init_failure=True,
    )
    ref_dda_ok, ref_dda_msg = check_refusal(
        r_dda,
        ["degenerate or infeasible tangent geometry on span"],
        require_dynamic=True,
    )
    rows_dt = load_csv(r_ddt["result_file"]) if r_ddt["result_file"] else []
    v_dt, _ = validate_trajectory(rows_dt, ["rope.L_seg[1]"], min_samples=2) if rows_dt else (False, "no csv")
    l1_end = rows_dt[-1]["rope.L_seg[1]"] if v_dt else math.nan
    ok = (ref_ds_ok and ref_dda_ok and r_ddt["success"] and r_ddt["terminated"] and v_dt
          and check_finite_bound(abs(l1_end - 0.05), 2e-3))
    record("Q20", "Degenerate tangent leg refusal (static & dynamic)",
           ok, f"static_refused={ref_ds_ok} ({ref_ds_msg}), dyn_assert_refused={ref_dda_ok} ({ref_dda_msg}), term_L1={l1_end:.5f} (0.05)")

    # Q21: Fixed-length initialization (seeded valid + infeasible refusal)
    # At x_B = 4.8 (L_2 = 3.8), exact curvature bias is 4 + 4/3.8 = 96/19 => T = 64/19, alpha = 32/19
    r_fx = runner.simulate_case("q21_fixed_ok", "SollabQualification.T15a_FixedLengthSeeded")
    r_fx_bad = runner.simulate_case("q21_fixed_bad", "SollabQualification.T15a_FixedLengthSeeded",
                                    extra_mod="L_fixed=1.0")
    ok = False
    det = r_fx["sim_msg"]
    if r_fx["success"]:
        rows = load_csv(r_fx["result_file"])
        v_ok, v_msg = validate_trajectory(rows, ["massB.r[1]", "massB.v[1]", "rope.T", "alpha_carrier"],
                                          expected_stop=0.1, min_samples=2)
        if v_ok:
            row = rows[0]
            mx = finite_max([
                abs(row["massB.r[1]"] - 4.8),
                abs(row["massB.v[1]"] - 2.0),
                abs(row["rope.T"] - 64.0 / 19.0),
                abs(row["alpha_carrier"] - 32.0 / 19.0),
            ])
            ref_bad_ok, ref_bad_msg = check_refusal(
                r_fx_bad,
                [
                    "assertion failed during initialization",
                    "terminated by an assertion at initialization",
                    "error in initialization",
                    "while solving non-linear system an assertion failed during initialization",
                ],
                require_init_failure=True,
            )
            ok = check_finite_bound(mx, 1e-10) and ref_bad_ok
            det = (f"xB(0)={row['massB.r[1]']:.8f} (4.8), T={row['rope.T']:.8f} (64/19), "
                   f"alpha={row['alpha_carrier']:.8f} (32/19), bad_L1_refused={ref_bad_ok} ({ref_bad_msg})")
        else:
            det = v_msg
    record("Q21", "Fixed-length initialization (seeded valid & infeasible refusal)", ok, det, r_fx["sim_err"])

    # Q22: Warm -override & _init.xml parameter editability on compiled TwoPulleyOblique (auto-L0 mode)
    init_xml = runner.workdir / "q14_2p_vison_init.xml"
    exe_path = runner.workdir / "q14_2p_vison.exe"
    if not exe_path.exists():
        exe_path = runner.workdir / "q14_2p_vison"
    ok = False
    det = "missing init xml or binary"
    if init_xml.exists() and exe_path.exists():
        tree = ET.parse(init_xml)
        changeable = {}
        for sv in tree.findall(".//ScalarVariable"):
            name = sv.attrib.get("name", "")
            if name in ("m1", "m2", "R1", "R2"):
                changeable[name] = sv.attrib.get("isValueChangeable") == "true"
        ovr_mat = runner.workdir / "q22_override_res.mat"
        if ovr_mat.exists():
            ovr_mat.unlink()
        proc = subprocess.run(
            [str(exe_path), "-override=m1=2.0,R1=0.40", "-stopTime=1.0", "-outputFormat=mat", f"-r={ovr_mat}"],
            cwd=str(runner.workdir), capture_output=True, text=True, env=runner.env, timeout=60,
        )
        require_overrides_applied(proc.stdout + proc.stderr)
        if proc.returncode == 0 and ovr_mat.exists():
            require_effective_overrides(ovr_mat, "m1=2.0,R1=0.40")
            rows_ovr = load_mat(ovr_mat)
            v_ok, v_msg = validate_trajectory(rows_ovr, ["totalEnergy", "y1", "y2"], expected_stop=1.0, expected_dt=0.01, min_samples=101)
            if v_ok:
                e0 = rows_ovr[0]["totalEnergy"]
                de_ovr = finite_max(abs(x["totalEnergy"] - e0) for x in rows_ovr)
                L0_orig = rope_length(load_csv(r_vis_on["result_file"])[0], (0.35, 0.25))
                L0_ovr = rope_length(rows_ovr[0], (0.40, 0.25))
                t_end_ovr = rows_ovr[-1]["time"]
                ok = (all(changeable.values()) and len(changeable) == 4
                      and check_finite_bound(de_ovr / abs(e0), 1e-6)
                      and math.isfinite(L0_ovr) and abs(L0_ovr - L0_orig) > 0.05
                      and abs(t_end_ovr - 1.0) < 1e-6)
                det = (f"auto-L0 sweep (m1=2.0, R1=0.40): changeable={changeable}, "
                       f"L0:{L0_orig:.4f}->{L0_ovr:.4f}, stopTime={t_end_ovr:.2f}, "
                       f"|dE|={de_ovr:.2e} (rel={de_ovr/abs(e0):.2e})")
            else:
                det = v_msg
        else:
            det = f"override rc={proc.returncode}: {(proc.stdout + proc.stderr)[:200]}"
    record("Q22", "Warm -override & -stopTime without recompilation (auto-L0 mode)", ok, det)

    # Q23: Matched authoring & translation cost summary (single-model LOC + full-package LOC)
    two_loc = len((repo_root / "Sollab/Examples/TwoPulleyOblique.mo").read_text(encoding="utf-8").splitlines())
    six_loc = len((repo_root / "Sollab/Examples/SixPulleyOblique.mo").read_text(encoding="utf-8").splitlines())
    leg_pkg_loc = len(runner.legacy_rope_mo.read_text(encoding="utf-8").splitlines())
    leg_two_loc = count_model_lines(runner.legacy_rope_mo, "TwoPulleyOblique")
    leg_six_loc = count_model_lines(runner.legacy_rope_mo, "SixPulleyOblique")
    leg6_cost = (
        f"legacy {r_6leg['time_backend']:.2f}s ({len(r_6leg['sim_err'].splitlines())} warn lines)"
        if r_6leg["success"]
        else "legacy unavailable (failed build on OMC)"
    )
    ok = r_vis_on["sim_err"] == "" and r_6new["sim_err"] == ""
    det = (f"LOC: TwoPulley={two_loc} (legacy model={leg_two_loc}), SixPulley={six_loc} (legacy model={leg_six_loc}, "
           f"full legacy SollabRope pkg={leg_pkg_loc}); "
           f"6-pulley backend {r_6new['time_backend']:.2f}s (0 warns) vs {leg6_cost}")
    record("Q23", "Matched authoring & translation cost (model vs model + full legacy pkg)", ok, det,
           metrics={
               "two_pulley_loc": two_loc, "legacy_two_model_loc": leg_two_loc,
               "six_pulley_loc": six_loc, "legacy_six_model_loc": leg_six_loc,
               "legacy_sollabrope_pkg_loc": leg_pkg_loc,
               "two_new_backend_s": r_vis_on["time_backend"], "two_leg_backend_s": r_leg["time_backend"],
               "six_new_backend_s": r_6new["time_backend"], "six_leg_backend_s": r_6leg["time_backend"],
           })

    # Q24: Dynamically interacting two-rope compound Atwood (ChatGPT Pro independent benchmark, full 0.1s)
    r_2r = runner.simulate_case("q24_two_ropes_coupled", "SollabQualification.T18_InteractingTwoRopes")
    ok = False
    det = r_2r["sim_msg"]
    q24_metrics: dict[str, Any] = {}
    if r_2r["success"]:
        rows = load_csv(r_2r["result_file"])
        v_ok, v_msg = validate_trajectory(rows, ["ropeUpper.T", "ropeLower.T", "a1", "ac", "a3", "a4"],
                                          expected_stop=0.1, expected_dt=0.01, min_samples=11)
        if v_ok:
            mx = finite_max(
                finite_max([
                    abs(x["ropeUpper.T"] - 280.0 / 11.0),
                    abs(x["ropeLower.T"] - 120.0 / 11.0),
                    abs(x["a1"] - 30.0 / 11.0),
                    abs(x["ac"] + 30.0 / 11.0),
                    abs(x["a3"] - 10.0 / 11.0),
                    abs(x["a4"] + 70.0 / 11.0),
                ])
                for x in rows
            )
            ok = check_finite_bound(mx, 1e-10) and r_2r["sim_err"] == ""
            q24_metrics = {
                "samples": len(rows),
                "T_upper": rows[-1]["ropeUpper.T"],
                "T_lower": rows[-1]["ropeLower.T"],
                "max_err": mx,
            }
            det = (f"0.1s ({len(rows)} rows): T_up={rows[-1]['ropeUpper.T']:.8f} (280/11), "
                   f"T_lo={rows[-1]['ropeLower.T']:.8f} (120/11), max_err={mx:.2e}")
        else:
            det = v_msg
    record("Q24", "Dynamically interacting two-rope compound Atwood (Pro benchmark, 0.1s)",
           ok, det, r_2r["sim_err"], metrics=q24_metrics)

    # Q25: Overlapping pulley disks (Pro Counterexample A: default refusal + explicit pulleyPlane={1,2} exemption)
    r_ov_def = runner.simulate_case("q25_overlap_default", "SollabQualification.T19_OverlappingDisks")
    r_ov_ex = runner.simulate_case("q25_overlap_plane2", "SollabQualification.T19_OverlappingDisks",
                                   extra_mod="plane2=2")
    ref_ov_ok, ref_ov_msg = check_refusal(r_ov_def, ["initial pulley disk overlap between pulleys"], require_init_failure=True)
    ex_ok = False
    ex_err = math.nan
    ex_det = r_ov_ex["sim_msg"]
    if r_ov_ex["success"]:
        rows = load_csv(r_ov_ex["result_file"])
        v_ok, v_msg = validate_trajectory(rows, ["rope.T", "aA", "aB"], expected_stop=0.1, expected_dt=0.01, min_samples=11)
        if v_ok:
            ex_err = finite_max(
                finite_max([abs(x["rope.T"] - 15.0), abs(x["aA"] - 5.0), abs(x["aB"] + 5.0)])
                for x in rows
            )
            ex_ok = check_finite_bound(ex_err, 1e-10) and r_ov_ex["sim_err"] == ""
            ex_det = f"plane2=2 max_err={ex_err:.2e} (T=15, a=+-5)"
        else:
            ex_det = v_msg
    ok = ref_ov_ok and ex_ok
    det = f"default(plane={{1,1}}) refused={ref_ov_ok} ({ref_ov_msg}); exempted(plane={{1,2}}): {ex_det}"
    record("Q25", "Same-plane overlapping pulley disk refusal & pulleyPlane exemption (Pro CE-A)",
           ok, det, r_ov_ex["sim_err"],
           metrics={"default_refused": ref_ov_ok, "exempted_max_err": ex_err})

    # Q26: Nonincident pulley obstruction (Pro Counterexample B) + ThreeMovablePulley unexempted refusal
    r_obs = runner.simulate_case("q26_obstruction", "SollabQualification.T20_NonincidentObstruction")
    r_3m_unex = runner.simulate_case("q26_threemov_unexempt", "Sollab.Examples.ThreeMovablePulley",
                                     extra_mod="animate=false, rope(endMountPulley=0)")
    ref_obs_ok, ref_obs_msg = check_refusal(r_obs, ["penetrates pulley"], require_init_failure=True)
    ref_3m_ok, ref_3m_msg = check_refusal(r_3m_unex, ["penetrates pulley"], require_init_failure=True)
    ok = ref_obs_ok and ref_3m_ok
    det = (f"CE-B obstruction refused={ref_obs_ok} ({ref_obs_msg}); "
           f"ThreeMovablePulley(endMountPulley=0) refused={ref_3m_ok} ({ref_3m_msg})")
    record("Q26", "Nonincident span-pulley obstruction refusal & narrow mount exemption (Pro CE-B)",
           ok, det, metrics={"ce_b_refused": ref_obs_ok, "threemov_unexempt_refused": ref_3m_ok})

    # Q27: Sollab.Geometry.placeTangentNode & framePoint round-trip accuracy & invalid-input refusal
    r_ptn = runner.simulate_case("q27_ptn_probe", "SollabQualification.T21_PlaceTangentNodeProbe")
    r_ptn_bad = runner.simulate_case("q27_ptn_invalid", "SollabQualification.T22_PlaceTangentNodeInvalid")
    r_fp = runner.simulate_case("q27_fp_probe", "SollabQualification.T23_FramePointProbe")
    ok = False
    det = r_ptn["sim_msg"]
    if r_ptn["success"] and r_fp["success"]:
        rows = load_csv(r_ptn["result_file"])
        rows_fp = load_csv(r_fp["result_file"])
        req = [
            "L_pp", "u_pp[1]", "u_pp[2]",
            "L_p2c", "u_p2c[1]", "u_p2c[2]",
            "L_ext", "u_ext[1]", "u_ext[2]",
            "L_int", "u_int[1]", "u_int[2]",
            "L_c2p", "u_c2p[1]", "u_c2p[2]",
        ]
        v_ok, v_msg = validate_trajectory(rows, req, expected_stop=0.01, min_samples=2)
        v_fp_ok, v_fp_msg = validate_trajectory(rows_fp, ["fp_pt[1]", "fp_pt[2]", "fp_pt[3]"], expected_stop=0.01, min_samples=2)
        if v_ok and v_fp_ok:
            row = rows[0]
            rfp = rows_fp[0]
            mx = finite_max([
                abs(row["L_pp"] - 5.0), abs(row["u_pp[1]"] - 0.6), abs(row["u_pp[2]"] - 0.8),
                abs(row["L_p2c"] - 2.5), abs(row["u_p2c[1]"] - math.cos(0.5)), abs(row["u_p2c[2]"] - math.sin(0.5)),
                abs(row["L_ext"] - 12.0), abs(row["u_ext[1]"] - 12 / 13), abs(row["u_ext[2]"] + 5 / 13),
                abs(row["L_int"] - 4.0), abs(row["u_int[1]"] - 0.8), abs(row["u_int[2]"] - 0.6),
                abs(row["L_c2p"] - 3.0), abs(row["u_c2p[1]"]), abs(row["u_c2p[2]"] - 1.0),
                abs(rfp["fp_pt[1]"] - 3.4), abs(rfp["fp_pt[2]"] - 0.3), abs(rfp["fp_pt[3]"] + 0.05),
            ])
            ref_inv_ok, ref_inv_msg = check_refusal(
                r_ptn_bad,
                ["source node requires (rfrom=0, sfrom=0)"],
                require_init_failure=True,
            )
            ok = (
                check_finite_bound(mx, 1e-12) and ref_inv_ok
                and r_ptn["sim_err"] == "" and r_ptn["chk_err"] == ""
                and r_fp["sim_err"] == "" and r_fp["chk_err"] == ""
            )
            det = f"5/5 placeTangentNode + framePoint max_err={mx:.2e}, invalid(R=1,s=0) refused={ref_inv_ok} ({ref_inv_msg})"
        else:
            det = f"{v_msg}; fp={v_fp_msg}"
    record("Q27", "Sollab.Geometry.placeTangentNode & framePoint round-trips & invalid-input refusal", ok, det, r_ptn["sim_err"])

    # Q28: InclineFourPulleySpring warm -override (theta, R1..R4, block/ramp dims, eyeOffsetAlong),
    # visual seating & exact-stroke spring verification, animate invariance, G1 & finite-footprint refusals
    r_inc_off = runner.simulate_case(
        "q28_inc4p_off", "Sollab.Examples.InclineFourPulleySpring",
        extra_mod="animate=false", stop_time=1.0, intervals=100, tolerance=1e-8,
    )
    r_inc = runner.simulate_case(
        "q28_inc4p", "Sollab.Examples.InclineFourPulleySpring",
        extra_mod="animate=true, animateKinematicSpin=false", stop_time=1.0, intervals=100, tolerance=1e-8,
    )
    init_xml_28 = runner.workdir / "q28_inc4p_init.xml"
    exe_28 = runner.workdir / "q28_inc4p.exe"
    if not exe_28.exists():
        exe_28 = runner.workdir / "q28_inc4p"
    ok = False
    det = r_inc["sim_msg"]
    q28_metrics: dict[str, Any] = {}
    if r_inc["success"] and r_inc_off["success"] and init_xml_28.exists() and exe_28.exists():
        exe_sha_before = hashlib.sha256(exe_28.read_bytes()).hexdigest()
        tree = ET.parse(init_xml_28)
        wanted_params = (
            "theta", "R1", "R2", "R3", "R4",
            "inclineLength", "pulley1Clearance", "blockLength", "blockHeight", "rampThickness",
            "eyeFrontOffset", "h_attach",
        )
        changeable = {}
        for sv in tree.findall(".//ScalarVariable"):
            name = sv.attrib.get("name", "")
            if name in wanted_params:
                changeable[name] = sv.attrib.get("isValueChangeable") == "true"

        # Verify animate=true vs animate=false physical invariance
        rows_inc_off = load_csv(r_inc_off["result_file"])
        rows_inc_on = load_csv(r_inc["result_file"])
        v_off, _ = validate_trajectory(rows_inc_off, ["q_block", "y2", "y4", "rope.T"], expected_stop=1.0, expected_dt=0.01, min_samples=101)
        by_t_off = {round(x["time"], 6): x for x in rows_inc_off}
        by_t_on = {round(x["time"], 6): x for x in rows_inc_on}
        ts_28 = sorted(set(by_t_off) & set(by_t_on))
        anim_diff = finite_max(
            finite_max([
                abs(by_t_off[t]["q_block"] - by_t_on[t]["q_block"]),
                abs(by_t_off[t]["y2"] - by_t_on[t]["y2"]),
                abs(by_t_off[t]["y4"] - by_t_on[t]["y4"]),
                abs(by_t_off[t]["rope.T"] - by_t_on[t]["rope.T"]),
            ])
            for t in ts_28
        ) if v_off and len(ts_28) >= 101 else math.nan

        # (name, override, theta, blockHeight, rampThickness, expectedSupportLength)
        # pulley1BracketVis.A sits at framePoint(inclineOrigin, theta, {supportLength, -blockHeight/2 - rampThickness/2, -0.05})
        trials = [
            ("nom", None, 0.50, 0.22, 0.10, 3.0 - 0.30 - 0.20),
            ("theta", "theta=0.72", 0.72, 0.22, 0.10, 3.0 - 0.30 - 0.20),
            ("R2", "R2=0.35", 0.50, 0.22, 0.10, 3.0 - 0.30 - 0.20),
            ("comb", "theta=0.72,R1=0.38,R2=0.34,R3=0.30,R4=0.32,blockLength=0.46,blockHeight=0.28,rampThickness=0.14,eyeFrontOffset=0.08",
             0.72, 0.28, 0.14, 3.0 - 0.38 - 0.20),
        ]
        trial_ok = True
        trial_msgs = []
        p2x_by_trial: dict[str, float] = {}
        max_dir_all = 0.0
        max_ma_all = 0.0
        max_de_all = 0.0
        max_seat_all = 0.0
        max_sp_all = 0.0
        max_sup_err = 0.0
        for tname, ovr, th_exp, bh_exp, rt_exp, sup_exp in trials:
            if ovr is None:
                rows_t = load_csv(r_inc["result_file"])
            else:
                mat_t = runner.workdir / f"q28_{tname}_res.mat"
                mat_t.unlink(missing_ok=True)
                proc = subprocess.run(
                    [str(exe_28), f"-override={ovr}", "-stopTime=1.0", "-outputFormat=mat", f"-r={mat_t}"],
                    cwd=str(runner.workdir), capture_output=True, text=True, env=runner.env, timeout=60,
                )
                require_overrides_applied(proc.stdout + proc.stderr)
                if proc.returncode != 0 or not mat_t.exists():
                    trial_ok = False
                    trial_msgs.append(f"{tname}:rc={proc.returncode}")
                    continue
                require_effective_overrides(mat_t, ovr)
                rows_t = load_mat(mat_t)
            req_t = [
                "q_block", "rope.T", "N_incline", "totalEnergy", "alignedLengthCombo", "y2", "y4", "p2_x",
                "rope.u[1,1]", "rope.u[1,2]", "rope.u[2,1]", "rope.u[2,2]",
                "rope.u[3,1]", "rope.u[3,2]", "rope.u[4,1]", "rope.u[4,2]",
                "rope.u[5,1]", "rope.u[5,2]",
                "blockVis.boxShape.r[1]", "blockVis.boxShape.r[2]",
                "blockVis.boxShape.lengthDirection[1]", "blockVis.boxShape.lengthDirection[2]",
                "rampVis.boxShape.r[1]", "rampVis.boxShape.r[2]",
                "pulley1BracketVis.A[1]", "pulley1BracketVis.A[2]",
                "springVis.L",
            ]
            v_ok, v_msg = validate_trajectory(rows_t, req_t, expected_stop=1.0, expected_dt=0.01, min_samples=101)
            if not v_ok:
                trial_ok = False
                trial_msgs.append(f"{tname}:{v_msg}")
                continue
            ct, st = math.cos(th_exp), math.sin(th_exp)
            nx, ny = -st, ct
            dir_err = finite_max(
                finite_max([
                    abs(x["rope.u[1,1]"] - ct), abs(x["rope.u[1,2]"] - st),
                    abs(x["rope.u[2,1]"]), abs(x["rope.u[2,2]"] + 1.0),
                    abs(x["rope.u[3,1]"]), abs(x["rope.u[3,2]"] - 1.0),
                    abs(x["rope.u[4,1]"]), abs(x["rope.u[4,2]"] + 1.0),
                    abs(x["rope.u[5,1]"]), abs(x["rope.u[5,2]"] - 1.0),
                    abs(x["blockVis.boxShape.lengthDirection[1]"] - ct),
                    abs(x["blockVis.boxShape.lengthDirection[2]"] - st),
                ])
                for x in rows_t
            )
            # Reconstruct exact normal gap between block bottom face and ramp top face
            seat_gap = finite_max(
                abs(
                    (x["blockVis.boxShape.r[1]"] * nx + x["blockVis.boxShape.r[2]"] * ny - bh_exp / 2.0)
                    - (x["rampVis.boxShape.r[1]"] * nx + x["rampVis.boxShape.r[2]"] * ny + rt_exp / 2.0)
                )
                for x in rows_t
            )
            # Reconstruct bracket anchor along-incline coordinate to verify framePoint & automatic supportLength tracking
            sup_err = finite_max(
                abs((x["pulley1BracketVis.A[1]"] * ct + x["pulley1BracketVis.A[2]"] * st) - sup_exp)
                for x in rows_t
            )
            # Spring coil length must equal exact physical stroke q_block even when eyeFrontOffset != 0
            spring_err = finite_max(abs(x["springVis.L"] - x["q_block"]) for x in rows_t)
            e0 = rows_t[0]["totalEnergy"]
            de = finite_max(abs(x["totalEnergy"] - e0) for x in rows_t)
            ma0 = rows_t[0]["alignedLengthCombo"]
            dma = finite_max(abs(x["alignedLengthCombo"] - ma0) for x in rows_t)
            min_T = finite_min(x["rope.T"] for x in rows_t)
            min_N = finite_min(x["N_incline"] for x in rows_t)
            dy2 = abs(rows_t[-1]["y2"] - rows_t[0]["y2"])
            dy4 = abs(rows_t[-1]["y4"] - rows_t[0]["y4"])
            p2x_by_trial[tname] = rows_t[0]["p2_x"]
            max_dir_all = finite_max([max_dir_all, dir_err])
            max_ma_all = finite_max([max_ma_all, dma])
            max_de_all = finite_max([max_de_all, de])
            max_seat_all = finite_max([max_seat_all, seat_gap])
            max_sp_all = finite_max([max_sp_all, spring_err])
            max_sup_err = finite_max([max_sup_err, sup_err])
            t_pass = (
                check_finite_bound(dir_err, 1e-12)
                and check_finite_bound(seat_gap, 1e-12)
                and check_finite_bound(sup_err, 1e-12)
                and check_finite_bound(spring_err, 1e-12)
                and check_finite_bound(de, 1e-5)
                and check_finite_bound(dma, 1e-7)
                and math.isfinite(min_T) and min_T > 1.0
                and math.isfinite(min_N) and min_N > 1.0
                and dy2 > 0.01 and dy4 > 0.01
            )
            trial_ok = trial_ok and t_pass
            trial_msgs.append(f"{tname}:dir={dir_err:.1e},seat={seat_gap:.1e},sp={spring_err:.1e},dE={de:.1e}({'OK' if t_pass else 'BAD'})")

        # Isolated G1 refusal (eyeFrontOffset=1.70 pushes rope eye past pulley 1 while block footprint stays inside supportLength=2.5)
        g1_csv = runner.workdir / "q28_g1_bad_res.csv"
        if g1_csv.exists():
            g1_csv.unlink()
        proc_g1 = subprocess.run(
            [str(exe_28), "-override=eyeFrontOffset=1.70", "-stopTime=0.1", f"-r={g1_csv}"],
            cwd=str(runner.workdir), capture_output=True, text=True, env=runner.env, timeout=60,
        )
        require_overrides_applied(proc_g1.stdout + proc_g1.stderr)
        g1_rec = {
            "success": proc_g1.returncode == 0,
            "build_failed": False,
            "sim_msg": proc_g1.stdout,
            "sim_err": proc_g1.stderr,
            "result_file": str(g1_csv) if g1_csv.exists() else "",
        }
        g1_ok, g1_msg = check_refusal(
            g1_rec,
            ["pulley 1 station must stay strictly ahead of initial rope eye"],
            require_init_failure=True,
        )

        # Isolated finite-footprint refusal (pulley1Clearance=1.40 -> supportLength=1.30 < s0+blockLength/2=1.37; G1 stays valid)
        fp_csv = runner.workdir / "q28_fp_bad_res.csv"
        if fp_csv.exists():
            fp_csv.unlink()
        proc_fp = subprocess.run(
            [str(exe_28), "-override=pulley1Clearance=1.40", "-stopTime=0.1", f"-r={fp_csv}"],
            cwd=str(runner.workdir), capture_output=True, text=True, env=runner.env, timeout=60,
        )
        require_overrides_applied(proc_fp.stdout + proc_fp.stderr)
        fp_rec = {
            "success": proc_fp.returncode == 0,
            "build_failed": False,
            "sim_msg": proc_fp.stdout,
            "sim_err": proc_fp.stderr,
            "result_file": str(fp_csv) if fp_csv.exists() else "",
        }
        fp_ok, fp_msg = check_refusal(
            fp_rec,
            ["initial block footprint lies outside drawn finite support"],
            require_init_failure=True,
        )

        exe_sha_after = hashlib.sha256(exe_28.read_bytes()).hexdigest()
        r2_shift_ok = (
            "nom" in p2x_by_trial and "R2" in p2x_by_trial
            and abs((p2x_by_trial["R2"] - p2x_by_trial["nom"]) - 0.08) < 1e-12
        )
        ok = (
            all(changeable.values()) and len(changeable) == len(wanted_params)
            and check_finite_bound(anim_diff, 1e-12)
            and exe_sha_before == exe_sha_after
            and trial_ok and r2_shift_ok and g1_ok and fp_ok and r_inc["sim_err"] == ""
        )
        q28_metrics = {
            "changeable": changeable,
            "anim_diff": anim_diff,
            "exe_sha_unchanged": exe_sha_before == exe_sha_after,
            "max_dir_err": max_dir_all,
            "max_seat_gap_m": max_seat_all,
            "max_sup_err_m": max_sup_err,
            "max_spring_stroke_err_m": max_sp_all,
            "max_ma_drift_m": max_ma_all,
            "max_dE_J": max_de_all,
            "p2_x_shift_R2_m": (p2x_by_trial["R2"] - p2x_by_trial["nom"]) if ("nom" in p2x_by_trial and "R2" in p2x_by_trial) else math.nan,
            "g1_refused": g1_ok,
            "footprint_refused": fp_ok,
        }
        det = (
            f"12/12 changeable, anim_diff={anim_diff:.1e}, sha_same={exe_sha_before == exe_sha_after}, "
            f"sup_err={max_sup_err:.1e}, R2_shift={q28_metrics['p2_x_shift_R2_m']:.4f}m, G1={g1_ok}, fp={fp_ok}; " + "; ".join(trial_msgs)
        )
    record("Q28", "InclineFourPulleySpring warm -override, BoxView/SpringView seating, G1 & footprint guards",
           ok, det, r_inc["sim_err"], metrics=q28_metrics)

    # Q29: WedgeMultiPulleySprings animate invariance, unrotated-rail BoxView seating & dual SpringView coils
    r_w_off = runner.simulate_case(
        "q29_wedge_off", "Sollab.Examples.WedgeMultiPulleySprings",
        extra_mod="animate=false", stop_time=2.0, intervals=200, tolerance=1e-8,
    )
    r_w_on = runner.simulate_case(
        "q29_wedge_on", "Sollab.Examples.WedgeMultiPulleySprings",
        extra_mod="animate=true, animateKinematicSpin=false", stop_time=2.0, intervals=200, tolerance=1e-8,
    )
    ok = False
    det = r_w_on["sim_msg"]
    q29_metrics: dict[str, Any] = {}
    if r_w_off["success"] and r_w_on["success"]:
        rows_wo = load_csv(r_w_off["result_file"])
        rows_wn = load_csv(r_w_on["result_file"])
        req_w = [
            "x_wedge", "s_A", "y_B", "y_C", "rope.T", "N_floor", "N_incline", "totalEnergy",
            "blockAVis.boxShape.r[1]", "blockAVis.boxShape.r[2]",
            "blockAVis.boxShape.lengthDirection[1]", "blockAVis.boxShape.lengthDirection[2]",
            "wedgeSlopeVis.boxShape.r[1]", "wedgeSlopeVis.boxShape.r[2]",
            "wallSpringVis.L", "inclineSpringVis.L",
        ]
        v1, m1 = validate_trajectory(rows_wo, ["x_wedge", "s_A", "y_B", "y_C", "rope.T"], expected_stop=2.0, expected_dt=0.01, min_samples=201)
        v2, m2 = validate_trajectory(rows_wn, req_w, expected_stop=2.0, expected_dt=0.01, min_samples=201)
        if v1 and v2:
            bo = {round(x["time"], 6): x for x in rows_wo}
            bn = {round(x["time"], 6): x for x in rows_wn}
            ts_w = sorted(set(bo) & set(bn))
            w_anim_t0_diff = finite_max([
                abs(rows_wo[0]["x_wedge"] - rows_wn[0]["x_wedge"]),
                abs(rows_wo[0]["s_A"] - rows_wn[0]["s_A"]),
                abs(rows_wo[0]["y_B"] - rows_wn[0]["y_B"]),
                abs(rows_wo[0]["y_C"] - rows_wn[0]["y_C"]),
                abs(rows_wo[0]["rope.T"] - rows_wn[0]["rope.T"]),
            ])
            w_anim_diff = finite_max(
                finite_max([
                    abs(bo[t]["x_wedge"] - bn[t]["x_wedge"]),
                    abs(bo[t]["s_A"] - bn[t]["s_A"]),
                    abs(bo[t]["y_B"] - bn[t]["y_B"]),
                    abs(bo[t]["y_C"] - bn[t]["y_C"]),
                    abs(bo[t]["rope.T"] - bn[t]["rope.T"]),
                ])
                for t in ts_w
            )
            e0 = rows_wn[0]["totalEnergy"]
            de_w = finite_max(abs(x["totalEnergy"] - e0) for x in rows_wn)
            # Unrotated massA.frame_a must render blockAVis oriented at 3-4-5 slope {0.8, 0.6}, seated flush on wedgeSlopeVis
            slope_dir_err = finite_max(
                finite_max([
                    abs(x["blockAVis.boxShape.lengthDirection[1]"] - 0.8),
                    abs(x["blockAVis.boxShape.lengthDirection[2]"] - 0.6),
                ])
                for x in rows_wn
            )
            # Slope normal is {-0.6, 0.8}; blockAVis height=0.22 (bottom at -0.11), wedgeSlopeVis height=0.08 (top at +0.04)
            w_seat_gap = finite_max(
                abs(
                    (x["blockAVis.boxShape.r[1]"] * (-0.6) + x["blockAVis.boxShape.r[2]"] * 0.8 - 0.11)
                    - (x["wedgeSlopeVis.boxShape.r[1]"] * (-0.6) + x["wedgeSlopeVis.boxShape.r[2]"] * 0.8 + 0.04)
                )
                for x in rows_wn
            )
            w_sp_err = finite_max(
                finite_max([
                    abs(x["wallSpringVis.L"] - (1.4 + x["x_wedge"])),
                    abs(x["inclineSpringVis.L"] - x["s_A"]),
                ])
                for x in rows_wn
            )
            ok = (
                len(ts_w) >= 201
                and check_finite_bound(w_anim_t0_diff, 1e-12)
                and check_finite_bound(w_anim_diff, 1e-9)
                and check_finite_bound(de_w, 1e-5)
                and check_finite_bound(slope_dir_err, 1e-12)
                and check_finite_bound(w_seat_gap, 1e-12)
                and check_finite_bound(w_sp_err, 1e-12)
                and r_w_on["sim_err"] == ""
            )
            q29_metrics = {
                "anim_t0_diff": w_anim_t0_diff,
                "anim_diff": w_anim_diff,
                "max_dE_J": de_w,
                "slope_dir_err": slope_dir_err,
                "seat_gap_m": w_seat_gap,
                "spring_len_err_m": w_sp_err,
            }
            det = (
                f"2s: anim_t0={w_anim_t0_diff:.1e}, anim_diff={w_anim_diff:.1e}, |dE|={de_w:.2e} J, "
                f"slope_dir={slope_dir_err:.1e}, seat_gap={w_seat_gap:.1e}, spring_err={w_sp_err:.1e}"
            )
        else:
            det = f"traj invalid: off={m1}, on={m2}"
    record("Q29", "WedgeMultiPulleySprings animate invariance, unrotated-rail BoxView & dual SpringView",
           ok, det, r_w_on["sim_err"], metrics=q29_metrics)

    return results


def main() -> int:
    ap = argparse.ArgumentParser(description="Qualify Sollab Milestone 1 package.")
    ap.add_argument("--self-test", action="store_true", help="Run harness fail-closed self-tests (no OMC needed)")
    ap.add_argument("--omc", default=None, help="Path to omc executable")
    ap.add_argument("--planar", default=None, help="Path to PlanarMechanics/package.mo")
    ap.add_argument("--sollab", default=None, help="Path to Sollab/package.mo")
    ap.add_argument("--appdata", default=None, help="Optional APPDATA override for isolated OMC profile")
    ap.add_argument("--out", default=None, help="Scratch directory for simulation outputs and JSON report")
    args = ap.parse_args()

    if args.self_test:
        rep = run_self_test()
        if args.out:
            out_dir = Path(args.out)
            out_dir.mkdir(parents=True, exist_ok=True)
            out_path = out_dir / "self_test_report.json"
            out_path.write_text(json.dumps(rep, indent=2), encoding="utf-8")
            print(f"=== SELF-TEST SUMMARY: {rep['passed']}/{rep['total']} PASSED (report: {out_path}) ===")
        else:
            print(f"=== SELF-TEST SUMMARY: {rep['passed']}/{rep['total']} PASSED ===")
        return 0 if rep["all_passed"] else 1

    missing = [name for name in ("omc", "planar", "sollab", "out") if getattr(args, name) is None]
    if missing:
        ap.error(f"missing required arguments (unless --self-test): {', '.join('--' + m for m in missing)}")

    here = Path(__file__).resolve().parent
    repo_root = here.parents[1]
    qual_mo = here / "SollabQualification.mo"
    legacy_mo = repo_root / "experiments/planarmechanics-omedit/physics-lab/models/SollabRope.mo"

    runner = OmcRunner(
        omc=Path(args.omc),
        planar_pkg=Path(args.planar),
        sollab_pkg=Path(args.sollab),
        qual_mo=qual_mo,
        legacy_rope_mo=legacy_mo,
        workdir=Path(args.out),
        appdata=Path(args.appdata) if args.appdata else None,
    )
    ver = runner.omc_version()
    print(f"=== Sollab Milestone 1 Qualification ({ver}) ===")
    results = run_all_checks(runner, repo_root)
    passed = sum(1 for r in results if r["passed"])
    total = len(results)
    report = {
        "omc_version": ver,
        "passed": passed,
        "total": total,
        "all_passed": passed == total,
        "results": results,
    }
    report_path = Path(args.out) / "qualification_report.json"
    report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"=== SUMMARY: {passed}/{total} PASSED (report: {report_path}) ===")
    return 0 if passed == total else 1


if __name__ == "__main__":
    sys.exit(main())
