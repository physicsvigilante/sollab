"""Independent closed-form release oracle and energy-ledger check for HeldOutIncline."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
PROVENANCE = HERE.parent
REPO = PROVENANCE.parents[1]
sys.path.insert(0, str(REPO / "tools"))

from native_toolchain import OM, PM, environment
from sollab_analysis import OMCSessionLocal, energy_ledger, export_energy_instance

MODEL_FILE = HERE / "HeldOutIncline.mo"
CASES = ("Slide", "Stick")
ENERGY_TOL = 1e-6
ROPE_POWER_TOL = 1e-8
REL_TOL = 1e-7
ZERO_ATOL = 1e-9


def _load_channels(mat_path: Path):
    mat = loadmat(mat_path, chars_as_strings=False)
    names = {"".join(col).strip(" \0"): i for i, col in enumerate(mat["name"].T)}
    t = mat["data_2"][0].astype(float)

    def get(key: str) -> np.ndarray:
        table, row = mat["dataInfo"][:2, names[key]]
        series = np.sign(row) * mat[f"data_{table}"][abs(row) - 1].astype(float)
        return np.full(t.shape, series[0]) if table == 1 else series

    return t, get


def _rel_error(actual: float, predicted: float, scale: float) -> float:
    denom = abs(predicted) if abs(predicted) > 0.0 else scale
    return float(abs(actual - predicted) / denom)


def _tangent_unit(p_from: np.ndarray, p_to: np.ndarray, offset: float):
    """Exact algebraic tangent unit vector and straight span length for signed radius offset."""
    d = p_to - p_from
    d2 = float(d[0] * d[0] + d[1] * d[1])
    rad = d2 - offset * offset
    if rad <= 0.0:
        raise ValueError(f"Geometrically infeasible rope span: d2={d2}, offset={offset}")
    leg = float(np.sqrt(rad))
    u = np.array([(leg * d[0] + offset * d[1]) / d2, (leg * d[1] - offset * d[0]) / d2])
    return leg, u


def check_release_oracle(name: str, out_dir: Path) -> dict:
    """Compute release forces, branch, and acceleration from parameters and native positions only."""
    t, get = _load_channels(out_dir / f"{name}_res.mat")

    # Parameters only
    theta = float(get("theta")[0])
    g = float(get("g")[0])
    m1 = float(get("m1")[0])
    m2 = float(get("m2")[0])
    m3 = float(get("m3")[0])
    h_n = float(get("h_n")[0])
    mu_s = float(get("mu_s")[0])
    mu_k = float(get("mu_k")[0])
    k = float(get("k")[0])
    s_rel0 = float(get("s_rel0")[0])
    R = float(get("R")[0])
    s_wrap = -1.0  # clockwise pulley wrap

    e0 = np.array([np.cos(theta), np.sin(theta)])
    n0 = np.array([-np.sin(theta), np.cos(theta)])
    e2 = np.array([0.0, -1.0])  # vertical hanging guide axis (downward positive)

    # Native positions only (no native forces, tangents, or modes enter the prediction)
    s_pos = get("inclineGuide.s")
    p1_traj = np.vstack((get("blockBody.frame_a.x"), get("blockBody.frame_a.y")))
    pp_traj = np.vstack((get("pulleyMount.frame.x"), get("pulleyMount.frame.y")))
    p2_traj = np.vstack((get("hanging.frame_a.x"), get("hanging.frame_a.y")))
    p3_traj = np.vstack((get("payload.frame_a.x"), get("payload.frame_a.y")))

    # Release rope tangents from positions + R + wrap sense only
    L1_0, u1_0 = _tangent_unit(p1_traj[:, 0], pp_traj[:, 0], s_wrap * R)
    L2_0, u2_0 = _tangent_unit(pp_traj[:, 0], p2_traj[:, 0], -s_wrap * R)
    u_par = float(np.dot(u1_0, e0))
    u_perp = float(np.dot(u1_0, n0))
    q2 = float(np.dot(u2_0, e2))

    # Full-trajectory rope length reconstruction from positions only
    d1 = pp_traj - p1_traj
    d2 = p2_traj - pp_traj
    d1_sq = d1[0] ** 2 + d1[1] ** 2
    d2_sq = d2[0] ** 2 + d2[1] ** 2
    L1_all = np.sqrt(d1_sq - R * R)
    L2_all = np.sqrt(d2_sq - R * R)
    u1_all = np.vstack(((L1_all * d1[0] - R * d1[1]) / d1_sq, (L1_all * d1[1] + R * d1[0]) / d1_sq))
    u2_all = np.vstack(((L2_all * d2[0] + R * d2[1]) / d2_sq, (L2_all * d2[1] - R * d2[0]) / d2_sq))
    cos_w = u1_all[0] * u2_all[0] + u1_all[1] * u2_all[1]
    sin_w = s_wrap * (u1_all[0] * u2_all[1] - u1_all[1] * u2_all[0])
    wrap_all = np.pi + np.arctan2(-sin_w, -cos_w)
    L_recon = L1_all + L2_all + R * wrap_all
    length_rel_err = float(np.max(np.abs(L_recon - float(get("rope.L0")[0]))) / float(get("rope.L0")[0]))

    # Rigid offset check from positions only
    r_off_0 = p3_traj[:, 0] - p1_traj[:, 0]
    offset_err = float(np.linalg.norm(r_off_0 - h_n * n0))

    # Release Newton-Euler balance of {block + payload} cluster and hanging mass
    M_cluster = m1 + m3
    F_spring_0 = -k * (float(s_pos[0]) - s_rel0)

    # Trial static equilibrium (a1 = a2 = 0)
    T_stick = m2 * g / q2
    N_stick = M_cluster * g * np.cos(theta) - T_stick * u_perp
    F_drive_stick = T_stick * u_par + F_spring_0 - M_cluster * g * np.sin(theta)
    f_req = -F_drive_stick
    static_reserve = mu_s * N_stick - abs(f_req)

    if static_reserve >= 0.0:
        branch = "stick"
        a1_pred = 0.0
        a2_pred = 0.0
        T_pred = T_stick
        N_pred = N_stick
        f_fric_pred = f_req
    else:
        branch = "slip"
        sigma = float(np.sign(F_drive_stick))
        c_T = u_par + sigma * mu_k * u_perp
        M_eff = M_cluster + m2 * (u_par / (q2 * q2)) * c_T
        F_slip = (m2 * g / q2) * c_T + F_spring_0 - M_cluster * g * (np.sin(theta) + sigma * mu_k * np.cos(theta))
        a1_pred = F_slip / M_eff
        a2_pred = (u_par / q2) * a1_pred
        T_pred = (m2 / q2) * (g - a2_pred)
        N_pred = M_cluster * g * np.cos(theta) - T_pred * u_perp
        f_fric_pred = -sigma * mu_k * N_pred

    # Constraint couple exerted BY guide ON blockBody.frame_a (-inclineGuide.frame_b.t)
    # Balances payload gravity + inertial moment about blockBody.frame_a (alpha = 0).
    tau_guide_on_block_pred = -m3 * h_n * (a1_pred + g * np.sin(theta))
    guide_frame_b_t_pred = -tau_guide_on_block_pred

    # Compare against native channels at release
    native = {
        "N": float(get("inclineGuide.N")[0]),
        "T": float(get("rope.T")[0]),
        "f_friction": float(get("inclineGuide.f_friction")[0]),
        "a1": float(get("inclineGuide.a")[0]),
        "a2": float(get("hangingGuide.a")[0]),
        "guide_frame_b_t": float(get("inclineGuide.frame_b.t")[0]),
        "mode_release": int(round(float(get("inclineGuide.mode")[0]))),
    }
    predicted = {
        "N": float(N_pred),
        "T": float(T_pred),
        "f_friction": float(f_fric_pred),
        "a1": float(a1_pred),
        "a2": float(a2_pred),
        "guide_frame_b_t": float(guide_frame_b_t_pred),
    }
    scales = {
        "N": M_cluster * g,
        "T": m2 * g,
        "f_friction": mu_s * M_cluster * g,
        "a1": g,
        "a2": g,
        "guide_frame_b_t": M_cluster * g * h_n,
    }
    rel_errors = {key: _rel_error(native[key], predicted[key], scales[key]) for key in predicted}
    abs_errors = {key: float(abs(native[key] - predicted[key])) for key in predicted}

    # Check tolerances
    for key in predicted:
        if abs(predicted[key]) > 0.0:
            assert rel_errors[key] <= REL_TOL, f"{name}.{key} rel_err={rel_errors[key]} > {REL_TOL}"
        else:
            assert abs_errors[key] <= ZERO_ATOL, f"{name}.{key} abs_err={abs_errors[key]} > {ZERO_ATOL}"
    assert length_rel_err <= REL_TOL, f"{name} rope length rel_err={length_rel_err}"
    assert offset_err <= ZERO_ATOL, f"{name} payload offset err={offset_err}"

    # Verify stick stays stuck over the whole trace and slide moves positively
    s_span = float(np.ptp(s_pos))
    if branch == "stick":
        assert s_span <= ZERO_ATOL, f"{name} expected stick but s moved by {s_span}"
    else:
        assert s_span > 0.1, f"{name} expected slide but s moved only {s_span}"

    return {
        "branch": branch,
        "rope_parallel_at_release": {"u_par": u_par, "u_perp": u_perp, "L1_0": L1_0, "L2_0": L2_0},
        "static_reserve_N": float(static_reserve),
        "predicted": predicted,
        "native": native,
        "rel_errors": rel_errors,
        "abs_errors": abs_errors,
        "max_rel_error": float(max(rel_errors.values())),
        "rope_length_rel_error": length_rel_err,
        "payload_offset_error_m": offset_err,
        "s_excursion_m": s_span,
        "pass": True,
    }


def export_energy_instances(out_dir: Path, cases=CASES) -> dict[str, Path]:
    """Export energy-ledger instance JSONs via sollab_analysis.export_energy_instance."""
    out_dir = Path(out_dir).resolve()
    prior = {k: os.environ.get(k) for k in ("APPDATA", "PATH", "OPENMODELICALIBRARY", "OPENMODELICAHOME")}
    env = environment()
    os.environ.update({k: env[k] for k in ("APPDATA", "PATH", "OPENMODELICALIBRARY")})
    os.environ["OPENMODELICAHOME"] = str(OM)
    paths = {}
    session = OMCSessionLocal(omhome=str(OM))
    try:
        for cmd in (
            'loadModel(Modelica, {"4.1.0"})',
            f'loadFile("{PM.as_posix()}")',
            f'loadFile("{(REPO / "Sollab/package.mo").as_posix()}")',
            f'loadFile("{MODEL_FILE.as_posix()}")',
        ):
            if not session.sendExpression(cmd):
                raise RuntimeError(f"{cmd}: {session.sendExpression('getErrorString()')}")
        for name in cases:
            dst = out_dir / f"{name}.energy_instance.json"
            export_energy_instance(session, f"HeldOutIncline.{name}", dst)
            paths[name] = dst
    finally:
        session.sendExpression("quit()")
        for key, value in prior.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
    return paths


def check_energy_ledger(name: str, out_dir: Path, instance_path: Path) -> dict:
    """Run Sollab's frozen energy_ledger on one simulated run."""
    ledger = energy_ledger(
        out_dir / f"{name}_res.mat",
        instance_path,
        energy_tol=ENERGY_TOL,
        rope_power_tol=ROPE_POWER_TOL,
        audited_equations=(),
    )
    return {
        "pass": True,
        "energy_tol_J": ENERGY_TOL,
        "rope_power_tol_W": ROPE_POWER_TOL,
        "max_abs_residual_J": float(np.max(np.abs(ledger.residual))),
        "final_kinetic_J": float(ledger.kinetic[-1]),
        "peak_kinetic_J": float(np.max(ledger.kinetic)),
        "delta_gravity_J": float(ledger.gravity[-1] - ledger.gravity[0]),
        "delta_elastic_J": float(ledger.elastic[-1] - ledger.elastic[0]),
        "dissipated_heat_J": float(ledger.heat[-1]),
        "rope_peak_power_W": {k: float(v) for k, v in ledger.rope_peak_power.items()},
        "audited_equations": list(ledger.audited_equations),
    }


def run_all(out_dir: Path, cases=CASES) -> dict:
    out_dir = Path(out_dir).resolve()
    inst_paths = export_energy_instances(out_dir, cases=cases)
    results = {}
    for name in cases:
        results[name] = {
            "oracle": check_release_oracle(name, out_dir),
            "energy_ledger": check_energy_ledger(name, out_dir, inst_paths[name]),
        }
    return results


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: heldout_oracle.py <evidence_cuts_dir>")
    report = run_all(Path(sys.argv[1]))
    print(json.dumps(report, indent=2))
