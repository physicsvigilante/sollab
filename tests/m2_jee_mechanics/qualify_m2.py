#!/usr/bin/env python3
"""Focused dual-runtime qualification suite for Sollab Milestone 2 Phase 2A.

Verifies the three Phase 2A JEE mechanics archetypes on OpenModelica 1.27.1 and 1.28-dev:
  - M2-01..M2-03: Sollab.Examples.CylinderOnMovingPlank (M01 / M04)
  - M2-04..M2-05: Sollab.Examples.FallingRodBaseComparison (M08)
  - M2-06..M2-07: Sollab.Examples.ElasticImpactSlipToRoll (M07)
"""

from __future__ import annotations

import argparse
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
    """Load OpenModelica v4 MAT result into list of per-sample dicts, resolving parameters and aliases."""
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


def validate_traj(rows: list[dict[str, float]], req: list[str], min_samples: int = 10) -> tuple[bool, str]:
    if len(rows) < min_samples:
        return False, f"too few rows ({len(rows)} < {min_samples})"
    prev_t = -math.inf
    for idx, r in enumerate(rows):
        t = r.get("time", math.nan)
        if not math.isfinite(t) or t < prev_t - 1e-12:
            return False, f"invalid time at row {idx}: {t}"
        prev_t = t
        for col in req:
            if col not in r:
                return False, f"missing column '{col}'"
            if not math.isfinite(r[col]):
                return False, f"non-finite '{col}' at row {idx}"
    if abs(rows[0]["time"]) > 1e-12:
        return False, f"t0={rows[0]['time']} != 0"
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


def get_init_real(init_xml: Path, name: str) -> float:
    root = ET.parse(init_xml).getroot()
    by_name = {sv.attrib.get("name", ""): sv for sv in root.findall(".//ScalarVariable")}
    sign = 1.0
    cur = name
    for _ in range(10):
        sv = by_name.get(cur)
        if sv is None:
            return math.nan
        real_el = sv.find("Real")
        if real_el is not None and "start" in real_el.attrib:
            return sign * float(real_el.attrib["start"])
        alias_kind = sv.attrib.get("alias", "noAlias")
        target = sv.attrib.get("aliasVariable", "")
        if alias_kind == "alias" and target:
            cur = target
        elif alias_kind == "negatedAlias" and target:
            sign = -sign
            cur = target
        else:
            return math.nan
    return math.nan


def col_or_init(rows: list[dict[str, float]], init_xml: Path, name: str) -> list[float]:
    if rows and name in rows[0]:
        return [r[name] for r in rows]
    v = get_init_real(init_xml, name)
    return [v] * len(rows)


def run_suite(runner: OMCRunner) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    use_visxml = "1.28" in runner.version

    def record(cid: str, title: str, ok: bool, detail: str, warn: str = ""):
        results.append({"id": cid, "title": title, "passed": bool(ok), "detail": detail, "warnings": warn})
        print(f"[{'PASS' if ok else 'FAIL'}] {cid}: {title} — {detail}")
        if warn:
            print(f"       warnings: {warn[:220]}")

    # ------------------------------------------------------------------
    # M2-01: CylinderOnMovingPlank nominal slip-to-roll + edge exit + 3D seating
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
        req = [
            "x_cyl", "x_plank", "v_cyl", "v_plank", "phi_cyl", "omega", "slipSpeed",
            "positionOnPlank", "frictionForce", "N_contact", "frictionReserve",
            "totalMomentum", "kineticEnergy", "dissipatedHeat", "energyBudget",
            "cylVis.disc.r[1]",
            "cylVis.spoke.lengthDirection[1]", "cylVis.spoke.lengthDirection[2]",
        ]
        v1, m1 = validate_traj(ro, ["x_cyl", "x_plank", "v_cyl", "v_plank", "omega"], 100)
        v2, m2 = validate_traj(rn, req, 100)
        if v1 and v2:
            # Analytical reference for nominal parameters (m=2, M=2, R=0.35, k=0.5, mu=0.20, g=9.81, V=-3, L=5, x0=0.6)
            m, M, R, k, mu, g, V0, L, x0 = 2.0, 2.0, 0.35, 0.5, 0.20, 9.81, -3.0, 5.0, 0.6
            a_slip = mu * g * (1.0 + m / M + 1.0 / k)
            t_roll_ref = abs(V0) / a_slip
            vc_roll = -mu * g * t_roll_ref
            vp_roll = V0 + (m / M) * mu * g * t_roll_ref
            w_roll = -(vc_roll - vp_roll) / R
            xrel_roll = x0 + (0.0 - V0) * t_roll_ref - 0.5 * mu * g * (1.0 + m / M) * t_roll_ref ** 2
            t_exit_ref = t_roll_ref + (L - xrel_roll) / (vc_roll - vp_roll)
            heat_ref = 0.5 * M * V0 ** 2 - (0.5 * m * vc_roll ** 2 + 0.5 * M * vp_roll ** 2 + 0.5 * (k * m * R ** 2) * w_roll ** 2)

            # Trajectory accuracy across both slip and pure-rolling phases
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

            last = rn[-1]
            p0 = rn[0]["totalMomentum"]
            e0 = rn[0]["energyBudget"]
            dp = finite_max(abs(r["totalMomentum"] - p0) for r in rn)
            de = finite_max(abs(r["energyBudget"] - e0) for r in rn)
            min_res = finite_min(r["frictionReserve"] for r in rn)
            # Check animate=true vs animate=false invariance at matched timestamps
            bo = {round(x["time"], 6): x for x in ro}
            bn = {round(x["time"], 6): x for x in rn}
            common_t = sorted(set(bo) & set(bn))
            anim_diff = finite_max(
                finite_max([abs(bo[t]["x_cyl"] - bn[t]["x_cyl"]), abs(bo[t]["omega"] - bn[t]["omega"])])
                for t in common_t
            )
            # Visual seating & spoke orientation: plank top face = plankVis.r[2] + 0.06 == 0 == cylVis.r[2] - R
            cyl_y = col_or_init(rn, r_c_on["init_xml"], "cylVis.disc.r[2]")
            plank_y = col_or_init(rn, r_c_on["init_xml"], "plankVis.boxShape.r[2]")
            seat_gap = finite_max(abs((cy - R) - (py + 0.06)) for cy, py in zip(cyl_y, plank_y))
            spoke_err = finite_max(
                finite_max([
                    abs(r["cylVis.spoke.lengthDirection[1]"] - math.cos(r["phi_cyl"])),
                    abs(r["cylVis.spoke.lengthDirection[2]"] - math.sin(r["phi_cyl"])),
                ])
                for r in rn
            )
            vxml_ok = (not use_visxml) or (r_c_on["vis_xml"].exists() and len(ET.parse(r_c_on["vis_xml"]).findall(".//shape")) == 5)
            ok = (
                check_bound(traj_err, 1e-6)
                and abs(last["time"] - t_exit_ref) < 1e-4
                and abs(last["positionOnPlank"] - L) < 1e-4
                and abs(last["slipSpeed"]) < 1e-8
                and abs(last["dissipatedHeat"] - heat_ref) < 1e-5
                and check_bound(dp, 1e-11)
                and check_bound(de, 1e-5)
                and min_res >= -1e-9
                and check_bound(anim_diff, 1e-11)
                and check_bound(seat_gap, 1e-12)
                and check_bound(spoke_err, 1e-12)
                and vxml_ok
                and r_c_on["sim_err"] == ""
            )
            det = (
                f"t_exit={last['time']:.5f}s (ref {t_exit_ref:.5f}s), traj_err={traj_err:.2e}, "
                f"heat={last['dissipatedHeat']:.4f}J (ref {heat_ref:.4f}J), dP={dp:.1e}, dE={de:.1e}, "
                f"anim={anim_diff:.1e}, seat={seat_gap:.1e}, spoke={spoke_err:.1e}"
            )
        else:
            det = f"{m1}; {m2}"
    record("M2-01", "CylinderOnMovingPlank nominal slip-to-roll, edge exit & DiskView seating", ok, det, r_c_on["sim_err"])

    # ------------------------------------------------------------------
    # M2-02: CylinderOnMovingPlank warm -override sweeps (M01 pure-spin, M04 V=10/L=40, sphere k=0.4)
    # ------------------------------------------------------------------
    ok = False
    det = "missing binary"
    if r_c_on["success"] and r_c_on["exe"] is not None:
        exe = r_c_on["exe"]
        sha0 = hashlib.sha256(exe.read_bytes()).hexdigest()
        wanted = ("mu", "m_cyl", "M_plank", "R", "inertiaFactor", "plankLength", "startOffset", "v_plank0", "omega0", "g")
        ch = get_changeable(r_c_on["init_xml"], wanted)
        # Sweep A: M01 pure spin on stationary plank (v_plank0=0, omega0=-14, startOffset=2.5)
        r_m01 = runner.run_override(exe, "m2_02_m01", "v_plank0=0,omega0=-14,startOffset=2.5", stop_time=1.0)
        # Sweep B: M04 textbook (V=-10, L=40, g=10, mu=0.1, R=1, startOffset=0 -> t_exit=6.75, vc=-2.5, vp=-7.5, Q=25)
        r_m04 = runner.run_override(exe, "m2_02_m04", "v_plank0=-10,plankLength=40,g=10,mu=0.1,R=1,startOffset=0", stop_time=8.0)
        # Sweep C: Solid sphere (inertiaFactor=0.4)
        r_sph = runner.run_override(exe, "m2_02_sph", "inertiaFactor=0.4", stop_time=2.5)
        sha1 = hashlib.sha256(exe.read_bytes()).hexdigest()
        if r_m01["success"] and r_m04["success"] and r_sph["success"]:
            rm1 = load_mat(r_m01["result_file"])[-1]
            rm4 = load_mat(r_m04["result_file"])[-1]
            rsp = load_mat(r_sph["result_file"])[-1]
            # M01 pure spin: m=2, M=2, R=0.35, k=0.5, omega0=-14 -> v_slip0 = -4.9;
            # a_c = +mu*g, a_p = -mu*g, alpha = +mu*g/(k*R) -> dv_slip/dt = 4*mu*g -> t_roll = 4.9/(4*0.2*9.81)
            t_r1 = 4.9 / (4.0 * 0.20 * 9.81)
            vc1_ref = 0.20 * 9.81 * t_r1  # = +1.225
            vp1_ref = -vc1_ref
            m01_err = finite_max([abs(rm1["v_cyl"] - vc1_ref), abs(rm1["v_plank"] - vp1_ref), abs(rm1["totalMomentum"]), abs(rm1["slipSpeed"])])
            m04_err = finite_max([
                abs(rm4["time"] - 6.75), abs(rm4["v_cyl"] + 2.5), abs(rm4["v_plank"] + 7.5),
                abs(rm4["omega"] + 5.0), abs(rm4["dissipatedHeat"] - 25.0),
            ])
            # Sphere k=0.4: 1 + 1 + 2.5 = 4.5 -> vc_roll = -3.0/4.5 = -2/3, vp_roll = -3.0 + 2/3 = -7/3
            sph_err = finite_max([abs(rsp["v_cyl"] + 2.0 / 3.0), abs(rsp["v_plank"] + 7.0 / 3.0), abs(rsp["slipSpeed"])])
            ok = (
                all(ch.values()) and len(ch) == len(wanted)
                and sha0 == sha1
                and check_bound(m01_err, 1e-6)
                and check_bound(m04_err, 1e-4)
                and check_bound(sph_err, 1e-6)
            )
            det = f"{sum(ch.values())}/{len(wanted)} changeable, sha_same={sha0==sha1}, M01_err={m01_err:.2e}, M04_err={m04_err:.2e}, sph_err={sph_err:.2e}"
        else:
            det = f"overrides failed: m01={r_m01['returncode']} m04={r_m04['returncode']} sph={r_sph['returncode']}"
    record("M2-02", "CylinderOnMovingPlank warm -override sweeps (M01 pure-spin, M04 textbook, sphere)", ok, det)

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
    # M2-04: FallingRodBaseComparison (M08) analytical dynamics, reactions & H_piv reversal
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
        v1, m1 = validate_traj(ro, ["theta_piv", "theta_slide", "H_piv", "N_slide"], 50)
        v2, m2 = validate_traj(rn, req, 50)
        if v1 and v2:
            m, L, g, th0, x_sl = 2.0, 2.0, 9.81, 0.40, 2.8
            c0 = math.cos(th0)
            w_piv_err = finite_max(abs(r["omega_piv"] ** 2 - (3.0 * g / L) * (c0 - math.cos(r["theta_piv"]))) for r in rn)
            h_piv_err = finite_max(abs(r["H_piv"] - 0.75 * m * g * math.sin(r["theta_piv"]) * (3.0 * math.cos(r["theta_piv"]) - 2.0 * c0)) for r in rn)
            n_piv_err = finite_max(abs(r["N_piv"] - 0.25 * m * g * (1.0 + 9.0 * math.cos(r["theta_piv"]) ** 2 - 6.0 * c0 * math.cos(r["theta_piv"]))) for r in rn)
            w_sl_err = finite_max(abs(r["omega_slide"] ** 2 - (12.0 * g * (c0 - math.cos(r["theta_slide"]))) / (L * (1.0 + 3.0 * math.sin(r["theta_slide"]) ** 2))) for r in rn)
            x_com_drift = finite_max(abs(r["x_slideCom"] - (x_sl + 0.5 * L * math.sin(th0))) for r in rn)
            h_sl_err = finite_max(abs(r["H_slide"]) for r in rn)
            de_piv = finite_max(abs(r["E_piv"] - rn[0]["E_piv"]) for r in rn)
            de_sl = finite_max(abs(r["E_slide"] - rn[0]["E_slide"]) for r in rn)
            min_n = finite_min([finite_min(r["N_piv"] for r in rn), finite_min(r["N_slide"] for r in rn)])
            # Verify H_piv sign reversal (positive -> negative across cos(theta) = 2/3*cos(theta0))
            h_reverses = (finite_max(r["H_piv"] for r in rn) > 1.0) and (finite_min(r["H_piv"] for r in rn) < -0.5)
            # Sliding rod reaches horizontal first while pivoted rod is still well above floor
            slide_wins = (rn[-1]["theta_slide"] > math.pi / 2.0 - 2e-3) and (rn[-1]["theta_piv"] < rn[-1]["theta_slide"] - 0.3)
            # Visual rod alignment matches physical angles (phi = pi/2 - theta)
            vis_err = finite_max(
                finite_max([
                    abs(r["pivRodVis.boxShape.lengthDirection[1]"] - math.sin(r["theta_piv"])),
                    abs(r["pivRodVis.boxShape.lengthDirection[2]"] - math.cos(r["theta_piv"])),
                    abs(r["slideRodVis.boxShape.lengthDirection[1]"] - math.sin(r["theta_slide"])),
                    abs(r["slideRodVis.boxShape.lengthDirection[2]"] - math.cos(r["theta_slide"])),
                ])
                for r in rn
            )
            bo = {round(x["time"], 6): x for x in ro}
            bn = {round(x["time"], 6): x for x in rn}
            ts = sorted(set(bo) & set(bn))
            anim_diff = finite_max(
                finite_max([abs(bo[t]["theta_piv"] - bn[t]["theta_piv"]), abs(bo[t]["theta_slide"] - bn[t]["theta_slide"])])
                for t in ts
            )
            vxml_ok = (not use_visxml) or (r_r_on["vis_xml"].exists() and len(ET.parse(r_r_on["vis_xml"]).findall(".//shape")) == 8)
            ok = (
                check_bound(w_piv_err, 1e-6)
                and check_bound(h_piv_err, 1e-6)
                and check_bound(n_piv_err, 1e-6)
                and check_bound(w_sl_err, 1e-5)
                and check_bound(x_com_drift, 1e-6)
                and check_bound(h_sl_err, 1e-12)
                and check_bound(de_piv, 1e-6)
                and check_bound(de_sl, 1e-5)
                and min_n > 0.1
                and h_reverses
                and slide_wins
                and check_bound(vis_err, 1e-12)
                and check_bound(anim_diff, 1e-11)
                and vxml_ok
                and r_r_on["sim_err"] == ""
            )
            det = (
                f"t_hit={rn[-1]['time']:.4f}s (th_sl={math.degrees(rn[-1]['theta_slide']):.1f}deg vs "
                f"th_piv={math.degrees(rn[-1]['theta_piv']):.1f}deg), H_rev={h_reverses}, "
                f"H_err={h_piv_err:.1e}, N_err={n_piv_err:.1e}, w_sl_err={w_sl_err:.1e}, "
                f"xCOM_drift={x_com_drift:.1e}, anim={anim_diff:.1e}"
            )
        else:
            det = f"{m1}; {m2}"
    record("M2-04", "FallingRodBaseComparison (M08) analytical reactions, vertical COM & H_piv reversal", ok, det, r_r_on["sim_err"])

    # ------------------------------------------------------------------
    # M2-05: FallingRodBaseComparison warm -override sweep & fail-closed refusals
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
            c0 = math.cos(0.55)
            sw_h_err = finite_max(abs(r["H_piv"] - 0.75 * 3.5 * 9.81 * math.sin(r["theta_piv"]) * (3.0 * math.cos(r["theta_piv"]) - 2.0 * c0)) for r in rsw)
            sw_x_drift = finite_max(abs(r["x_slideCom"] - (2.8 + 0.5 * 2.6 * math.sin(0.55))) for r in rsw)
            ok = (
                all(ch.values()) and len(ch) == len(wanted)
                and sha0 == sha1
                and check_bound(sw_h_err, 1e-5)
                and check_bound(sw_x_drift, 1e-5)
                and bad_refused and fl_refused
            )
            det = f"{sum(ch.values())}/{len(wanted)} changeable, sha_same={sha0==sha1}, sw_H_err={sw_h_err:.1e}, xCOM_drift={sw_x_drift:.1e}, bad_th0={bad_refused}, floor_assert={fl_refused}"
        else:
            det = f"sweep failed rc={r_sw['returncode']}"
    record("M2-05", "FallingRodBaseComparison warm -override sweep & fail-closed refusals", ok, det)

    # ------------------------------------------------------------------
    # M2-06: ElasticImpactSlipToRoll (M07) elastic impact + synchronized slip-to-roll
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
            "diskAVis.spoke.lengthDirection[1]", "diskBVis.spoke.lengthDirection[1]",
        ]
        v1, m1 = validate_traj(ro, ["xA", "xB", "vA", "vB", "omegaA", "omegaB"], 100)
        v2, m2 = validate_traj(rn, req, 100)
        if v1 and v2:
            m, R, k, mu, g, v0, xB0 = 2.0, 0.30, 0.5, 0.20, 9.81, 3.0, 1.8
            t_imp_ref = (xB0 - 2.0 * R) / v0
            t_roll_ref = t_imp_ref + (k / (1.0 + k)) * v0 / (mu * g)
            vA_ref = (k / (1.0 + k)) * v0
            vB_ref = (1.0 / (1.0 + k)) * v0
            last = rn[-1]
            de = finite_max(abs(r["energyBudget"] - rn[0]["energyBudget"]) for r in rn)
            min_gap = finite_min(r["gap"] for r in rn)
            # Post-impact angular momentum about floor contact line must be individually conserved for A and B
            post = [r for r in rn if r["time"] > t_imp_ref + 1e-3]
            dLA = finite_max(abs(r["LA_floor"] - post[0]["LA_floor"]) for r in post)
            dLB = finite_max(abs(r["LB_floor"] - post[0]["LB_floor"]) for r in post)
            # Visual seating (floor top face = floorVis.r[2] + 0.06 == 0 == disk.r[2] - R)
            yA = col_or_init(rn, r_i_on["init_xml"], "diskAVis.disc.r[2]")
            yB = col_or_init(rn, r_i_on["init_xml"], "diskBVis.disc.r[2]")
            yF = col_or_init(rn, r_i_on["init_xml"], "floorVis.boxShape.r[2]")
            seat_err = finite_max(
                finite_max([abs((a - R) - (f + 0.06)), abs((b - R) - (f + 0.06))])
                for a, b, f in zip(yA, yB, yF)
            )
            bo = {round(x["time"], 6): x for x in ro}
            bn = {round(x["time"], 6): x for x in rn}
            ts = sorted(set(bo) & set(bn))
            anim_diff = finite_max(
                finite_max([abs(bo[t]["xA"] - bn[t]["xA"]), abs(bo[t]["xB"] - bn[t]["xB"]), abs(bo[t]["omegaB"] - bn[t]["omegaB"])])
                for t in ts
            )
            vxml_ok = (not use_visxml) or (r_i_on["vis_xml"].exists() and len(ET.parse(r_i_on["vis_xml"]).findall(".//shape")) == 7)
            ok = (
                int(round(last["impactCount"])) == 1
                and abs(last["t_impact"] - t_imp_ref) < 1e-6
                and abs(last["t_rollA"] - t_roll_ref) < 1e-5
                and abs(last["t_rollB"] - t_roll_ref) < 1e-5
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
                and min_gap >= -1e-6
                and check_bound(seat_err, 1e-12)
                and check_bound(anim_diff, 1e-11)
                and vxml_ok
                and r_i_on["sim_err"] == ""
            )
            det = (
                f"t_imp={last['t_impact']:.5f}s, t_roll=(A:{last['t_rollA']:.5f}, B:{last['t_rollB']:.5f} vs {t_roll_ref:.5f}), "
                f"v=(A:{last['vA']:.4f}, B:{last['vB']:.4f}), heat=({last['heatA']:.3f}, {last['heatB']:.3f})J, "
                f"dE={de:.1e}, dL=({dLA:.1e},{dLB:.1e}), anim={anim_diff:.1e}"
            )
        else:
            det = f"{m1}; {m2}"
    record("M2-06", "ElasticImpactSlipToRoll (M07) elastic impact, synchronized slip-to-roll & DiskView", ok, det, r_i_on["sim_err"])

    # ------------------------------------------------------------------
    # M2-07: ElasticImpactSlipToRoll warm -override sweeps (inelastic e=0.5, sphere k=0.4, slipping striker) & refusal
    # ------------------------------------------------------------------
    ok = False
    det = "missing binary"
    if r_i_on["success"] and r_i_on["exe"] is not None:
        exe = r_i_on["exe"]
        sha0 = hashlib.sha256(exe.read_bytes()).hexdigest()
        wanted = ("mA", "mB", "R", "inertiaFactor", "e", "mu", "g", "xA0", "xB0", "vA0", "omegaA_slipOffset")
        ch = get_changeable(r_i_on["init_xml"], wanted)
        r_inel = runner.run_override(exe, "m2_07_inel", "e=0.5", stop_time=2.0)
        r_sph = runner.run_override(exe, "m2_07_sph", "inertiaFactor=0.4", stop_time=2.0)
        r_slip = runner.run_override(exe, "m2_07_slip", "omegaA_slipOffset=10.0,xB0=3.5", stop_time=2.5)
        r_bad = runner.run_override(exe, "m2_07_bad", "xB0=0.4", stop_time=0.1)
        sha1 = hashlib.sha256(exe.read_bytes()).hexdigest()
        bad_refused = (not r_bad["success"]) and check_refusal_text(
            r_bad["stdout"] + "\n" + r_bad["stderr"], "initial disk separation must satisfy", require_init=True
        )
        if r_inel["success"] and r_sph["success"] and r_slip["success"]:
            ri = load_mat(r_inel["result_file"])
            rs = load_mat(r_sph["result_file"])
            rl = load_mat(r_slip["result_file"])
            # Inelastic e=0.5, k=0.5: vA_inf = 1.5, vB_inf = 1.5, impactEnergyLoss = 3.375 J
            inel_err = finite_max([
                abs(ri[-1]["vA"] - 1.5), abs(ri[-1]["vB"] - 1.5),
                abs(ri[-1]["impactEnergyLoss"] - 3.375),
                finite_max(abs(r["energyBudget"] - ri[0]["energyBudget"]) for r in ri),
            ])
            # Sphere k=0.4, e=1.0: vA_inf = 2/7 * 3, vB_inf = 5/7 * 3, synchronized roll times
            sph_err = finite_max([
                abs(rs[-1]["vA"] - (2.0 / 7.0) * 3.0), abs(rs[-1]["vB"] - (5.0 / 7.0) * 3.0),
                abs(rs[-1]["t_rollA"] - rs[-1]["t_rollB"]),
                finite_max(abs(r["energyBudget"] - rs[0]["energyBudget"]) for r in rs),
            ])
            # Initially sliding striker (omegaA0=0, vA0=3): rolls at v=2.0 before hitting B at xB0=3.5 -> after elastic hit rolls at 2/3 & 4/3
            slip_de = finite_max(abs(r["energyBudget"] - rl[0]["energyBudget"]) for r in rl)
            slip_err = finite_max([
                abs(rl[-1]["vA"] - 2.0 / 3.0), abs(rl[-1]["vB"] - 4.0 / 3.0), slip_de,
            ])
            ok = (
                all(ch.values()) and len(ch) == len(wanted)
                and sha0 == sha1
                and check_bound(inel_err, 1e-5)
                and check_bound(sph_err, 1e-5)
                and check_bound(slip_err, 1e-5)
                and bad_refused
            )
            det = (
                f"{sum(ch.values())}/{len(wanted)} changeable, sha_same={sha0==sha1}, "
                f"inel_err={inel_err:.1e}, sph_err={sph_err:.1e}, slip_err={slip_err:.1e}, bad_gap={bad_refused}"
            )
        else:
            det = f"overrides failed: inel={r_inel['returncode']} sph={r_sph['returncode']} slip={r_slip['returncode']}"
    record("M2-07", "ElasticImpactSlipToRoll warm -override sweeps (inelastic, sphere, sliding striker) & refusal", ok, det)

    return results


def main() -> int:
    ap = argparse.ArgumentParser(description="Sollab Milestone 2 Phase 2A dual-runtime qualification suite")
    ap.add_argument("--omc", required=True, type=Path)
    ap.add_argument("--planar", required=True, type=Path)
    ap.add_argument("--sollab", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--appdata", type=Path, default=None)
    args = ap.parse_args()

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
