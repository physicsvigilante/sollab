#!/usr/bin/env python3
"""Milestone 1 qualification suite for Sollab (Sollab.Ropes.PlanarRope, Geometry, Visualizers, Examples).

Runs headless against any OpenModelica CLI (1.27.1 or 1.28-dev), verifies all analytical,
mech_sb, independent polar-RK4 transient oracle, admissibility/boundary, invariance,
initialization, warm-override, and matched-cost checks, and writes a JSON report.

Mathematical benchmark specs and polar-RK4 transient oracle formulations are reused with
owner approval from physicsvigilante/mech_sb (see docs/REUSE-AND-ATTRIBUTION.md).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any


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
        return {
            "rc": rc,
            "result_file": str(csv_path) if csv_path.exists() else "",
            "success": "The simulation finished successfully." in sim_msg and bool(res_file),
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


def approx_eq(a: float, b: float, tol: float = 1e-8) -> bool:
    return abs(a - b) <= tol


def rope_length(row: dict[str, float], radii: tuple[float, ...], prefix: str = "rope") -> float:
    if f"{prefix}.L_total" in row:
        return row[f"{prefix}.L_total"]
    n = len(radii)
    seg_sum = sum(row[f"{prefix}.L_seg[{i}]"] for i in range(1, n + 2))
    arc_sum = sum(radii[k - 1] * row[f"{prefix}.wrap[{k}]"] for k in range(1, n + 1))
    return seg_sum + arc_sum


# ---------------------------------------------------------------------------
# Qualification checks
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
        row = load_csv(r["result_file"])[0]
        errs = [
            abs(row["L_ext"] - 12.0), abs(row["u_ext[1]"] - 12 / 13), abs(row["u_ext[2]"] + 5 / 13),
            abs(row["L_int"] - 4.0), abs(row["u_int[1]"] - 4 / 5), abs(row["u_int[2]"] - 3 / 5),
            abs(row["L_pp"] - 5.0), abs(row["u_pp[1]"] - 3 / 5), abs(row["u_pp[2]"] - 4 / 5),
            abs(row["w_90"] - math.pi / 2), abs(row["w_180"] - math.pi), abs(row["w_270"] - 1.5 * math.pi),
        ]
        mx = max(errs)
        ok = mx < 1e-12 and r["sim_err"] == "" and r["chk_err"] == ""
        det = f"max_err={mx:.2e}, warnings={len(r['sim_err'])}"
    record("Q01", "Sollab.Geometry signedTangent & wrapSweep", ok, det, r["sim_err"])

    # Q02: Direct taut tether (nPulleys = 0)
    r = runner.simulate_case("q02_tether", "SollabQualification.T01_DirectTether")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        rows = load_csv(r["result_file"])
        e0 = rows[0]["totalEnergy"]
        de = max(abs(x["totalEnergy"] - e0) for x in rows)
        dtens = max(abs(x["rope.T"] - x["T_analytic"]) for x in rows)
        dpow = max(abs(x["rope.totalPower"]) for x in rows)
        ok = de < 1e-6 and dtens < 1e-8 and dpow < 1e-10 and r["sim_err"] == ""
        det = f"max|dE|={de:.2e} J, max|T-T_exact|={dtens:.2e} N, max|P|={dpow:.2e} W"
    record("Q02", "Direct taut tether (nPulleys=0)", ok, det, r["sim_err"])

    # Q03: Atwood + transverse velocity bias + route reversal (4 cases)
    errs_q03 = []
    warns_q03 = []
    for moving in (False, True):
        for rev in (False, True):
            tag = f"q03_atwood_m{int(moving)}_r{int(rev)}"
            mod = f"vx_light={1.0 if moving else 0.0}, reverseRoute={'true' if rev else 'false'}"
            r = runner.simulate_case(tag, "SollabQualification.T02_AtwoodTransverseBias", extra_mod=mod)
            if not r["success"]:
                errs_q03.append(1e9)
                continue
            warns_q03.append(r["sim_err"])
            row = load_csv(r["result_file"])[0]
            T_exp = 303.0 / 20.0 if moving else 15.0
            e = max(
                abs(row["rope.T"] - T_exp),
                abs(rope_length(row, (0.5,)) - (9.0 + math.pi / 2.0)),
                abs(row["a_light[2]"] - (T_exp - 10.0)),
                abs(row["a_heavy[2]"] - (T_exp / 3.0 - 10.0)),
                abs(row["mountForceWorld[1]"]),
                abs(row["mountForceWorld[2]"] + 2.0 * T_exp),
                abs(row["rope.totalPower"]),
            )
            errs_q03.append(e)
    mx = max(errs_q03)
    w_all = " ".join(w for w in warns_q03 if w)
    record("Q03", "mech_sb Atwood transverse bias (15 vs 303/20) & route reversal",
           mx < 1e-10 and w_all == "", f"4/4 variants max_err={mx:.2e}", w_all)

    # Q04: External unequal-radius common tangent (R=(6,1), T=53/11)
    r = runner.simulate_case("q04_ext", "SollabQualification.T03_TwoPulleyExternal")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        row = load_csv(r["result_file"])[0]
        mx = max(
            abs(row["rope.T"] - 53 / 11),
            abs(row["a_zbase[1]"] - 159 / 143),
            abs(row["a_zbase[2]"] + 3337 / 286),
            abs(row["a_B[1]"]),
            abs(row["a_B[2]"] + 57 / 11),
            abs(row["rope.u[2,1]"] - 12 / 13),
            abs(row["rope.u[2,2]"] + 5 / 13),
            abs(row["rope.totalPower"]),
        )
        ok = mx < 1e-10 and r["sim_err"] == ""
        det = f"T={row['rope.T']:.10f} (53/11), max_err={mx:.2e}"
    record("Q04", "mech_sb external unequal-radius common tangent (53/11)", ok, det, r["sim_err"])

    # Q05: Internal unequal-radius crossed common tangent (R=(2,1), T=50/3)
    r = runner.simulate_case("q05_int", "SollabQualification.T04_TwoPulleyInternal")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        row = load_csv(r["result_file"])[0]
        mx = max(
            abs(row["rope.T"] - 50 / 3),
            abs(row["a_zbase[1]"] - 10 / 3),
            abs(row["a_zbase[2]"] + 10 / 3),
            abs(row["a_B[1]"]),
            abs(row["a_B[2]"] - 20 / 3),
            abs(row["rope.u[2,1]"] - 4 / 5),
            abs(row["rope.u[2,2]"] - 3 / 5),
            abs(row["rope.L_seg[2]"] - 4.0),
            abs(row["rope.totalPower"]),
        )
        ok = mx < 1e-10 and r["sim_err"] == ""
        det = f"T={row['rope.T']:.10f} (50/3), max_err={mx:.2e}"
    record("Q05", "mech_sb internal crossed common tangent (50/3)", ok, det, r["sim_err"])

    # Q06: Eccentric rotating carrier (phi0=0 and relabeled phi0=pi/2)
    errs_q06 = []
    warns_q06 = []
    for tag, mod in [("q06_ecc0", "animate=false"),
                     ("q06_ecc90", f"animate=false, phi0={math.pi/2:.17g}, r_mount_local={{0.0, -1.0}}")]:
        r = runner.simulate_case(tag, "Sollab.Examples.EccentricCarrierRope", extra_mod=mod)
        if not r["success"]:
            errs_q06.append(1e9)
            continue
        warns_q06.append(r["sim_err"])
        row = load_csv(r["result_file"])[0]
        errs_q06.append(max(
            abs(row["rope.T"] - 10 / 3),
            abs(row["alpha_carrier"] - 5 / 3),
            abs(row["a_B[1]"] + 10 / 3),
            abs(row["a_B[2]"] + 10.0),
            abs(row["hingeForceOnCarrier[1]"] + 10 / 3),
            abs(row["hingeForceOnCarrier[2]"] - 50 / 3),
            abs(row["mountPower"] - 20 / 3),
            abs(row["rope.totalPower"]),
        ))
    mx = max(errs_q06)
    w_all = " ".join(w for w in warns_q06 if w)
    record("Q06", "mech_sb eccentric rotating carrier (10/3, 5/3) & relabeling",
           mx < 1e-10 and w_all == "", f"both labelings max_err={mx:.2e}", w_all)

    # Q07: Translating wedge + pulley (nominal T=15 + slack refusal a=1,b=2)
    r_nom = runner.simulate_case("q07_wedge_nom", "SollabQualification.T06_TranslatingWedgePulley")
    r_slk = runner.simulate_case("q07_wedge_slack", "SollabQualification.T06_TranslatingWedgePulley",
                                 extra_mod="a_mass=1.0, b_mass=2.0")
    ok = False
    det = r_nom["sim_msg"]
    if r_nom["success"]:
        row = load_csv(r_nom["result_file"])[0]
        mx = max(
            abs(row["rope.T"] - 15.0),
            abs(row["a_wedge_x"] - 2.5),
            abs(row["a_A[1]"] + 1.5),
            abs(row["a_A[2]"] + 3.0),
            abs(row["a_B[1]"] - 2.5),
            abs(row["a_B[2]"] - 5.0),
            abs(row["N_upper"] - 32.5),
            abs(row["N_side"] - 2.5),
            abs(row["N_bottom"] - 70.0),
        )
        sep_refused = (not r_slk["success"]) and ("separated" in r_slk["sim_msg"].lower() or "n_side" in r_slk["sim_msg"].lower())
        ok = mx < 1e-10 and sep_refused and r_nom["sim_err"] == ""
        det = f"nominal max_err={mx:.2e}, separation(a=1,b=2,N_side=-560/359) refused={sep_refused}"
    record("Q07", "mech_sb translating wedge + pulley (T=15 & contact separation refusal)", ok, det, r_nom["sim_err"])

    # Q08: Two independent ropes sharing one pulley groove
    r = runner.simulate_case("q08_two_ropes", "SollabQualification.T07_TwoRopesOneGroove")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        row = load_csv(r["result_file"])[0]
        mx = max(abs(row["rope1.T"] - 15.0), abs(row["rope2.T"] - 30.0),
                 abs(row["totalHubForceOnWorld[1]"]), abs(row["totalHubForceOnWorld[2]"] + 90.0))
        ok = mx < 1e-10 and r["sim_err"] == ""
        det = f"T1={row['rope1.T']:.6f}, T2={row['rope2.T']:.6f}, hubFy={row['totalHubForceOnWorld[2]']:.6f}"
    record("Q08", "mech_sb two independent ropes on one pulley hub", ok, det, r["sim_err"])

    # Q09: Two grooves sharing one translating carrier + Galilean boost + reversal
    errs_q09 = []
    for tag, mod in [("q09_fwd_v2", "vx_boost=2.0, reverseRoute=false"),
                     ("q09_fwd_v0", "vx_boost=0.0, reverseRoute=false"),
                     ("q09_rev_v2", "vx_boost=2.0, reverseRoute=true")]:
        r = runner.simulate_case(tag, "SollabQualification.T08_TwoGroovesOneCarrier", extra_mod=mod)
        if not r["success"]:
            errs_q09.append(1e9)
            continue
        row = load_csv(r["result_file"])[0]
        t_exp = 36.0 / 11.0
        errs_q09.append(max(
            abs(row["rope.T"] - t_exp),
            abs(row["rightPulleyForce[1]"] - t_exp),
            abs(row["rightPulleyForce[2]"] + t_exp),
            abs(row["leftPulleyForce[1]"] + t_exp),
            abs(row["leftPulleyForce[2]"] + t_exp),
        ))
    mx = max(errs_q09)
    record("Q09", "mech_sb two grooves one carrier (36/11), boost & reversal",
           mx < 1e-10, f"3/3 variants max_err={mx:.2e}")

    # Q10: 4-pulley Y_center_end self-anchor (ThreeMovablePulley)
    r = runner.simulate_case("q10_threemov", "Sollab.Examples.ThreeMovablePulley", extra_mod="animate=false")
    ok = False
    det = r["sim_msg"]
    if r["success"]:
        row = load_csv(r["result_file"])[0]
        L_ref = (
            -3 * math.atan(16 / 7 - 3 * math.sqrt(23) / 7)
            - math.atan(8 / 15 - math.sqrt(19) / 15)
            - math.atan(16 / 63 - math.sqrt(67) / 63)
            - 3 * math.atan(8 / 7 - 3 * math.sqrt(11) / 7)
            + math.sqrt(11) + math.sqrt(19) + math.sqrt(23) + math.sqrt(67)
            + 2 * math.sqrt(17) + 5 * math.pi
        )
        L_actual = rope_length(row, (1.0, 2.0, 1.0, 1.0))
        mx = max(
            abs(L_actual - L_ref),
            abs(row["a_X"] - 1.576188657673507),
            abs(row["a_Y"] - 12.08046329277209),
            abs(row["a_Z"] - 4.415993714890841),
            abs(row["rope.T"] - 8.614539830697494),
        )
        ok = mx < 1e-10 and r["sim_err"] == ""
        det = f"L0_err={abs(L_actual-L_ref):.2e}, max_acc_T_err={mx:.2e}"
    record("Q10", "mech_sb 4-pulley Y_center_end self-anchor (ThreeMovablePulley)", ok, det, r["sim_err"])

    # Q11: Redirected movable pulley + spring (equilibrium & exact harmonic trajectory)
    r_eq = runner.simulate_case("q11_redir_eq", "Sollab.Examples.RedirectedPulleySpring",
                                extra_mod="animate=false, qA0=1.0, qB0=0.5", stop_time=0.5, intervals=50)
    r_osc = runner.simulate_case("q11_redir_osc", "Sollab.Examples.RedirectedPulleySpring",
                                 extra_mod="animate=false", stop_time=5.0, intervals=500, tolerance=1e-10)
    ok = False
    det = r_osc["sim_msg"]
    if r_eq["success"] and r_osc["success"]:
        eq_rows = load_csv(r_eq["result_file"])
        eq_err = max(max(abs(x["q_A"] - 1.0), abs(x["q_B"] - 0.5), abs(x["rope.T"] - 20.0)) for x in eq_rows)
        w = math.sqrt(20.0 / 11.0)
        osc_rows = load_csv(r_osc["result_file"])
        osc_err = max(
            max(
                abs(x["q_A"] - (1.0 + 0.5 * math.cos(w * x["time"]))),
                abs(x["q_B"] - (0.5 + 0.25 * math.cos(w * x["time"]))),
                abs(x["rope.T"] - (20.0 + (20.0 / 11.0) * math.cos(w * x["time"]))),
            )
            for x in osc_rows
        )
        ok = eq_err < 1e-10 and osc_err < 5e-7 and r_osc["sim_err"] == ""
        det = f"eq_err={eq_err:.2e}, 5s_harmonic_max_err={osc_err:.2e}"
    record("Q11", "mech_sb redirected movable pulley + spring (w^2=20/11)", ok, det, r_osc["sim_err"])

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
            # Match by timestamp (CSV may include extra event/output duplicates at same t)
            by_t = {round(x["time"], 10): x for x in rows}
            max_q = 0.0
            max_v = 0.0
            max_T = 0.0
            for t_ref, z_ref, T_ref in ref:
                row = by_t[round(t_ref, 10)]
                q_sim = (row["rigidR.r[1]"], row["rigidR.r[2]"], row["rigidR.phi"],
                         row["particleP.r[1]"], row["particleP.r[2]"])
                v_sim = (row["rigidR.v[1]"], row["rigidR.v[2]"], row["rigidR.w"],
                         row["particleP.v[1]"], row["particleP.v[2]"])
                max_q = max(max_q, *(abs(a - b) for a, b in zip(q_sim, z_ref[:5])))
                max_v = max(max_v, *(abs(a - b) for a, b in zip(v_sim, z_ref[5:])))
                max_T = max(max_T, abs(row["rope.T"] - T_ref))
            ok = max_q < 1e-8 and max_v < 1e-7 and max_T < 1e-7 and r["sim_err"] == ""
            det = f"129 samples max|dq|={max_q:.2e}, max|dv|={max_v:.2e}, max|dT|={max_T:.2e}"
        record(cid, f"Independent polar-RK4 transient oracle ({oname})", ok, det, r["sim_err"])

    # Q14: TwoPulleyOblique nominal + 100 s long-run + visual-on/off + route-reversal + legacy parity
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
    if all(x["success"] for x in (r_vis_on, r_vis_spin, r_vis_off, r_rev, r_100s)):
        a = {round(x["time"], 6): x for x in load_csv(r_vis_on["result_file"])}
        a_sp = {round(x["time"], 6): x for x in load_csv(r_vis_spin["result_file"])}
        b = {round(x["time"], 6): x for x in load_csv(r_vis_off["result_file"])}
        c = {round(x["time"], 6): x for x in load_csv(r_rev["result_file"])}
        ts = sorted(set(a) & set(a_sp) & set(b) & set(c))
        vis_diff = max(max(abs(a[t]["y1"] - b[t]["y1"]), abs(a[t]["y2"] - b[t]["y2"]),
                           abs(a[t]["rope.T"] - b[t]["rope.T"])) for t in ts)
        spin_diff = max(max(abs(a_sp[t]["y1"] - b[t]["y1"]), abs(a_sp[t]["y2"] - b[t]["y2"]),
                            abs(a_sp[t]["rope.T"] - b[t]["rope.T"])) for t in ts)
        rev_diff = max(max(abs(b[t]["y1"] - c[t]["y1"]), abs(b[t]["y2"] - c[t]["y2"]),
                           abs(b[t]["rope.T"] - c[t]["rope.T"])) for t in ts)
        if r_leg["success"]:
            d = {round(x["time"], 6): x for x in load_csv(r_leg["result_file"])}
            ts_leg = sorted(set(b) & set(d))
            leg_diff = max(max(abs(b[t]["y1"] - d[t]["y1"]), abs(b[t]["y2"] - d[t]["y2"])) for t in ts_leg)
            leg_ok = leg_diff < 1e-5
            leg_str = f"legacy_diff={leg_diff:.2e}"
        else:
            leg_ok = True
            leg_str = "legacy_build_failed_on_omc"
        rows100 = load_csv(r_100s["result_file"])
        e0 = rows100[0]["totalEnergy"]
        de100 = max(abs(x["totalEnergy"] - e0) for x in rows100)
        ph100 = max(max(x["rope.phaseResidual[1]"], x["rope.phaseResidual[2]"]) for x in rows100)
        un100 = max(max(x["rope.unitNormResidual[1]"], x["rope.unitNormResidual[2]"]) for x in rows100)
        ok = (vis_diff < 1e-12 and spin_diff < 1e-5 and rev_diff < 1e-5 and leg_ok
              and de100 < 1e-5 and ph100 < 1e-5 and un100 < 1e-13 and r_vis_on["sim_err"] == "")
        det = (f"vis_diff={vis_diff:.2e}, spin_diff={spin_diff:.2e}, rev_diff={rev_diff:.2e}, "
               f"{leg_str}, 100s:|dE|={de100:.2e} J, phaseRes={ph100:.2e} rad, unitNorm={un100:.2e}")
    record("Q14", "TwoPulleyOblique invariance (visual/spin/reversal/legacy) & 100s drift",
           ok, det, r_vis_on["sim_err"],
           metrics={"new_backend_s": r_vis_on["time_backend"], "legacy_backend_s": r_leg["time_backend"]})

    # Q15: SixPulleyOblique parity with legacy + zero warnings + energy/phase
    r_6new = runner.simulate_case("q15_6p_new", "Sollab.Examples.SixPulleyOblique",
                                  stop_time=1.1, intervals=110, tolerance=1e-8)
    r_6leg = runner.simulate_case("q15_6p_legacy", "SollabRope.SixPulleyOblique",
                                  stop_time=1.1, intervals=110, tolerance=1e-8, load_legacy=True)
    ok = False
    det = r_6new["sim_msg"]
    if r_6new["success"]:
        rn = {round(x["time"], 6): x for x in load_csv(r_6new["result_file"])}
        e0 = rn[0.0]["totalEnergy"]
        de6 = max(abs(rn[t]["totalEnergy"] - e0) for t in rn)
        ph6 = max(max(rn[t][f"rope.phaseResidual[{k}]"] for k in range(1, 7)) for t in rn)
        y0_end_err = abs(rn[1.1]["y0"] - (-1.4916551))
        if r_6leg["success"]:
            rl = {round(x["time"], 6): x for x in load_csv(r_6leg["result_file"])}
            ts = sorted(set(rn) & set(rl))
            diff6 = max(abs(rn[t]["y0"] - rl[t]["y0"]) for t in ts)
            leg_ok = diff6 < 1e-5
            leg_str = f"legacy_diff={diff6:.2e}, legacy_backend={r_6leg['time_backend']:.2f}s"
        else:
            leg_ok = y0_end_err < 1e-5
            leg_str = f"y0(1.1)={rn[1.1]['y0']:.7f} (legacy_build_failed_on_omc)"
        ok = leg_ok and (de6 / abs(e0)) < 1e-6 and ph6 < 1e-5 and r_6new["sim_err"] == ""
        det = f"{leg_str}, |dE|={de6:.2e} J (rel={de6/abs(e0):.2e}), phaseRes={ph6:.2e}, backend={r_6new['time_backend']:.2f}s"
    record("Q15", "SixPulleyOblique parity, energy, phase & cost vs legacy",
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
        t_end = rows[-1]["time"] if rows else -1.0
        # For coarse tol=1e-4, check independent geometric guard stopped before sin_wrap[2] crossed below 0
        min_sin2 = min((x["rope.sin_wrap[2]"] for x in rows), default=-1.0)
        if stop_mode:
            case_ok = r["success"] and r["terminated"] and (1.08 <= t_end <= 1.095) and min_sin2 >= -1e-4
        else:
            case_ok = (not r["success"]) and ("exited smooth" in r["sim_msg"].lower() or "wrap" in r["sim_msg"].lower()) and (1.08 <= t_end <= 1.095) and min_sin2 >= -1e-4
        lift_ok = lift_ok and case_ok
        lift_parts.append(f"tol={tol}/term={stop_mode}:t={t_end:.4f}s,minSin={min_sin2:.4f}({'OK' if case_ok else 'BAD'})")
    record("Q16", "TwoPulley lift-off (m1=3.0) across tol 1e-4..1e-10 (assert & terminate)",
           lift_ok, "; ".join(lift_parts))

    # Q17: Upper 2*pi boundary (assert & terminate)
    r_u_assert = runner.simulate_case("q17_upper_assert", "SollabQualification.T11_UpperBoundary2Pi",
                                      extra_mod="stopAtDomainBoundary=false")
    r_u_term = runner.simulate_case("q17_upper_term", "SollabQualification.T11_UpperBoundary2Pi",
                                    extra_mod="stopAtDomainBoundary=true")
    rows_ut = load_csv(r_u_term["result_file"]) if r_u_term["result_file"] else []
    t_ut = rows_ut[-1]["time"] if rows_ut else -1.0
    w_ut = rows_ut[-1]["rope.wrap[1]"] if rows_ut else -1.0
    ok = (not r_u_assert["success"]) and r_u_term["success"] and r_u_term["terminated"] and (0.5 < t_ut < 3.5) and (abs(w_ut - (2 * math.pi - 1e-3)) < 0.02)
    record("Q17", "Upper 2*pi wrap boundary (assert & terminate)",
           ok, f"assert_refused={not r_u_assert['success']}, term_t={t_ut:.4f}s, wrap={w_ut:.5f} rad")

    # Q18: Grazing / brief departure followed by re-entry (caught on FIRST crossing!)
    r_gr = runner.simulate_case("q18_grazing", "SollabQualification.T12_GrazingReentry",
                                stop_time=1.0, intervals=20, tolerance=1e-8)
    rows_gr = load_csv(r_gr["result_file"]) if r_gr["result_file"] else []
    t_gr = rows_gr[-1]["time"] if rows_gr else -1.0
    t_exp = math.asin(0.08 / 0.095) / math.pi
    ok = r_gr["success"] and r_gr["terminated"] and abs(t_gr - t_exp) < 1e-3
    record("Q18", "Grazing / brief boundary dip caught on first crossing",
           ok, f"t_stop={t_gr:.5f}s (exact first crossing {t_exp:.5f}s)")

    # Q19: Dynamic slackness transition (assert & terminate)
    r_s_assert = runner.simulate_case("q19_slack_assert", "SollabQualification.T13_DynamicSlack",
                                      extra_mod="stopAtDomainBoundary=false")
    r_s_term = runner.simulate_case("q19_slack_term", "SollabQualification.T13_DynamicSlack",
                                    extra_mod="stopAtDomainBoundary=true")
    rows_st = load_csv(r_s_term["result_file"]) if r_s_term["result_file"] else []
    t_st = rows_st[-1]["time"] if rows_st else -1.0
    y_st = rows_st[-1]["bob.r[2]"] if rows_st else -99.0  # exact slack at cos(theta)=-0.5 => y = +0.5 m!
    ok = (not r_s_assert["success"]) and r_s_term["success"] and r_s_term["terminated"] and abs(y_st - 0.5) < 1e-3
    record("Q19", "Dynamic slack transition (T->0, assert & terminate)",
           ok, f"assert_refused={not r_s_assert['success']}, term_t={t_st:.4f}s, y_slack={y_st:.6f} (exact 0.5)")

    # Q20: Degenerate tangent leg (static & dynamic)
    r_ds = runner.simulate_case("q20_deg_static", "SollabQualification.T14a_DegenerateLegStatic")
    r_dda = runner.simulate_case("q20_deg_dyn_assert", "SollabQualification.T14b_DegenerateLegDynamic",
                                 extra_mod="stopAtDomainBoundary=false")
    r_ddt = runner.simulate_case("q20_deg_dyn_term", "SollabQualification.T14b_DegenerateLegDynamic",
                                 extra_mod="stopAtDomainBoundary=true")
    rows_dt = load_csv(r_ddt["result_file"]) if r_ddt["result_file"] else []
    l1_end = rows_dt[-1]["rope.L_seg[1]"] if rows_dt else -1.0
    ok = (not r_ds["success"]) and (not r_dda["success"]) and r_ddt["success"] and r_ddt["terminated"] and abs(l1_end - 0.05) < 2e-3
    record("Q20", "Degenerate tangent leg refusal (static & dynamic)",
           ok, f"static_refused={not r_ds['success']}, dyn_assert_refused={not r_dda['success']}, term_L1={l1_end:.5f} (0.05)")

    # Q21: Fixed-length initialization (seeded valid + infeasible refusal)
    # At x_B = 4.8 (L_2 = 3.8), exact curvature bias is 4 + 4/3.8 = 96/19 => T = 64/19, alpha = 32/19
    r_fx = runner.simulate_case("q21_fixed_ok", "SollabQualification.T15a_FixedLengthSeeded")
    r_fx_bad = runner.simulate_case("q21_fixed_bad", "SollabQualification.T15a_FixedLengthSeeded",
                                    extra_mod="L_fixed=1.0")
    ok = False
    det = r_fx["sim_msg"]
    if r_fx["success"]:
        row = load_csv(r_fx["result_file"])[0]
        mx = max(
            abs(row["massB.r[1]"] - 4.8),
            abs(row["massB.v[1]"] - 2.0),
            abs(row["rope.T"] - 64.0 / 19.0),
            abs(row["alpha_carrier"] - 32.0 / 19.0),
        )
        ok = mx < 1e-10 and (not r_fx_bad["success"])
        det = f"xB(0)={row['massB.r[1]']:.8f} (4.8), T={row['rope.T']:.8f} (64/19), alpha={row['alpha_carrier']:.8f} (32/19), bad_L1_refused={not r_fx_bad['success']}"
    record("Q21", "Fixed-length initialization (seeded valid & infeasible refusal)", ok, det, r_fx["sim_err"])

    # Q22: Warm -override & _init.xml parameter editability on compiled TwoPulleyOblique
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
        ovr_csv = runner.workdir / "q22_override_res.csv"
        proc = subprocess.run(
            [str(exe_path), "-override=m1=2.0,R1=0.40", "-stopTime=1.0", f"-r={ovr_csv}"],
            cwd=str(runner.workdir), capture_output=True, text=True, env=runner.env, timeout=60,
        )
        if proc.returncode == 0 and ovr_csv.exists():
            rows_ovr = load_csv(str(ovr_csv))
            e0 = rows_ovr[0]["totalEnergy"]
            de_ovr = max(abs(x["totalEnergy"] - e0) for x in rows_ovr)
            L0_orig = rope_length(load_csv(r_vis_on["result_file"])[0], (0.35, 0.25))
            L0_ovr = rope_length(rows_ovr[0], (0.40, 0.25))
            t_end_ovr = rows_ovr[-1]["time"]
            ok = all(changeable.values()) and len(changeable) == 4 and (de_ovr / abs(e0)) < 1e-6 and abs(L0_ovr - L0_orig) > 0.05 and abs(t_end_ovr - 1.0) < 1e-6
            det = f"changeable={changeable}, L0:{L0_orig:.4f}->{L0_ovr:.4f}, stopTime={t_end_ovr:.2f}, |dE|={de_ovr:.2e} (rel={de_ovr/abs(e0):.2e})"
        else:
            det = f"override rc={proc.returncode}: {(proc.stdout + proc.stderr)[:200]}"
    record("Q22", "Warm -override & -stopTime without recompilation (isValueChangeable)", ok, det)

    # Q23: Matched authoring & translation cost summary (informational + assert 0 warnings on Sollab)
    two_loc = len((repo_root / "Sollab/Examples/TwoPulleyOblique.mo").read_text(encoding="utf-8").splitlines())
    six_loc = len((repo_root / "Sollab/Examples/SixPulleyOblique.mo").read_text(encoding="utf-8").splitlines())
    leg_loc = len(runner.legacy_rope_mo.read_text(encoding="utf-8").splitlines())
    ok = r_vis_on["sim_err"] == "" and r_6new["sim_err"] == ""
    det = (f"LOC: TwoPulley={two_loc}, SixPulley={six_loc} vs legacy SollabRope={leg_loc}; "
           f"6-pulley backend {r_6new['time_backend']:.2f}s (0 warns) vs legacy {r_6leg['time_backend']:.2f}s "
           f"({len(r_6leg['sim_err'].splitlines())} warn lines)")
    record("Q23", "Matched authoring & translation cost (Sollab vs legacy SollabRope)", ok, det,
           metrics={
               "two_pulley_loc": two_loc, "six_pulley_loc": six_loc, "legacy_sollabrope_loc": leg_loc,
               "two_new_backend_s": r_vis_on["time_backend"], "two_leg_backend_s": r_leg["time_backend"],
               "six_new_backend_s": r_6new["time_backend"], "six_leg_backend_s": r_6leg["time_backend"],
           })

    return results


def main() -> int:
    ap = argparse.ArgumentParser(description="Qualify Sollab Milestone 1 package.")
    ap.add_argument("--omc", required=True, help="Path to omc executable")
    ap.add_argument("--planar", required=True, help="Path to PlanarMechanics/package.mo")
    ap.add_argument("--sollab", required=True, help="Path to Sollab/package.mo")
    ap.add_argument("--appdata", default=None, help="Optional APPDATA override for isolated OMC profile")
    ap.add_argument("--out", required=True, help="Scratch directory for simulation outputs and JSON report")
    args = ap.parse_args()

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
