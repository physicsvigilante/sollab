"""Contrasting transfer test: Sollab.Examples.RopePulledCylinderOnPlank (CS2).

Uses ONLY the frozen native_query_core.py (verified by SHA-256 against FREEZE.txt)
plus existing read-only event_balance.composite_body and small transient calculations.
Zero edits to the physical model or frozen core.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

CORE_DIR = Path(__file__).resolve().parent
NATIVE_DIR = CORE_DIR / "transfer_native"
REPO_TOOLS = CORE_DIR.parents[1] / "sollab-main/tools"

sys.path.insert(0, str(CORE_DIR))
sys.path.insert(0, str(REPO_TOOLS))

import native_query_core as nqc
from event_balance import Body, composite_body


def verify_freeze() -> str:
    freeze_lines = dict(
        line.split("=", 1)
        for line in (CORE_DIR / "FREEZE.txt").read_text(encoding="utf-8").splitlines()
        if "=" in line
    )
    actual = hashlib.sha256((CORE_DIR / "native_query_core.py").read_bytes()).hexdigest().upper()
    assert actual == freeze_lines["sha256"].strip().upper(), (actual, freeze_lines["sha256"])
    return actual


# --- Part A: Query driver using frozen native_query_core (caller selections & references) ---
def run_cs2_queries() -> tuple[dict, nqc.TrajectoryView, dict]:
    topo = nqc.extract_connection_sets(NATIVE_DIR / "CS2.instance.json")
    traj = nqc.TrajectoryView(NATIVE_DIR / "CS2_res.mat")
    nodes_ok = nqc.check_node_conservation(topo, traj)
    ev = nqc.event_rows(traj.time)

    # Pick one interior slip snapshot (t=0.1s), the slip-to-roll event pair, and one pure-roll snapshot (t=0.5s)
    snap_slip = nqc.snapshot_index(traj.time, 0.1)
    snap_roll = nqc.snapshot_index(traj.time, 0.5)
    roll_ev = ev["event_pairs"][1]  # slip -> pure roll transition
    i_slip, i_roll = snap_slip["index"], snap_roll["index"]

    r_c = traj.vec2("cylBody", ("r[1]", "r[2]"))
    r_p = traj.vec2("plankBody", ("r[1]", "r[2]"))
    R_val = float(traj.read("R")[0])
    r_contact = np.vstack((r_c[0], r_c[1] - R_val))  # moving instantaneous cylinder-plank contact point
    e_x = np.broadcast_to(np.array([[1.0], [0.0]]), (2, traj.n))
    e_y = np.broadcast_to(np.array([[0.0], [1.0]]), (2, traj.n))

    # Q1a & Q1b: Cylinder alone vs {cylBody, cylSpin} (exposes 1-D rotational flange torque!)
    c_cyl = nqc.subsystem_cut(topo, traj, {"cylBody"}, reference_point=r_c, reference_label="cylBody_COM")
    c_cyl_spin = nqc.subsystem_cut(topo, traj, {"cylBody", "cylSpin"}, reference_point=r_c, reference_label="cylBody_COM")
    # Inspect 1-D rotational flange torque on cylSpin vs 2-D reaction couple from cylRail.frame_b:
    # In PlanarMechanics.Joints.Revolute, flange_a drives frame_b against frame_a (frame_a.t = flange_a.tau = -frame_b.t),
    # so cylRail.frame_b ALREADY carries that reaction couple into {cylBody, cylSpin}; naively adding flange_a.tau would double-count!
    rot_cut = c_cyl_spin["non_planar_cuts"][0]
    tau_rot_on_cylspin = rot_cut["net_scalar_flow_into_subsystem"]
    cylrail_couple_on_cylspin = next(
        el["couple"] for el in c_cyl_spin["planar_cuts"][0]["exterior_port_loads"] if el["port"] == "cylRail.frame_b"
    )
    revolute_flange_eq_frame_a_couple_err = float(np.max(np.abs(tau_rot_on_cylspin - cylrail_couple_on_cylspin)))

    # Q2a & Q2b: Plank alone vs full {plank + cylinder + contact mechanism} cluster
    c_plank = nqc.subsystem_cut(topo, traj, {"plankBody"}, reference_point=r_p, reference_label="plankBody_COM")
    plank_cyl_mech = {"plankRail", "plankBody", "axleElevation", "cylRail", "cylSpin", "cylBody", "contactMap", "contact"}
    M_p, m_c = float(traj.read("M_p")[0]), float(traj.read("m_c")[0])
    r_pc_cm = (M_p * r_p + m_c * r_c) / (M_p + m_c)
    c_pc = nqc.subsystem_cut(topo, traj, plank_cyl_mech, reference_point=r_pc_cm, reference_label="plank_cyl_COM")
    pc_proj = nqc.project_vector(c_pc["planar_resultant_force"], e_x, e_y)
    # Reuse existing event_balance.composite_body at both snapshots
    comp_pc = {}
    for lbl, j in (("slip_0.1s", i_slip), ("roll_0.5s", i_roll)):
        cb = composite_body((
            Body(M_p, r_p[:, j], traj.vec2("plankBody", ("v[1]", "v[2]"))[:, j], float(traj.read("plankBody.I")[0]), float(traj.read("plankBody.w")[j])),
            Body(m_c, r_c[:, j], traj.vec2("cylBody", ("v[1]", "v[2]"))[:, j], float(traj.read("cylBody.I")[0]), float(traj.read("cylBody.w")[j])),
        ))
        comp_pc[lbl] = {"mass": cb.mass, "cm": list(cb.position), "vel_cm": list(cb.velocity), "I_cm": cb.inertia}

    # Q3: Moment of cylBody about 3 references (moving COM, moving contact point, fixed origin) via reduce_planar_loads
    q3_cyl_moments = {}
    for lbl, j in (("slip_0.1s", i_slip), ("roll_0.5s", i_roll)):
        m_cm = nqc.reduce_planar_loads(c_cyl["unsummed_planar_records"], r_c, idx=j)
        m_ct = nqc.reduce_planar_loads(c_cyl["unsummed_planar_records"], r_contact, idx=j)
        m_or = nqc.reduce_planar_loads(c_cyl["unsummed_planar_records"], np.zeros(2), idx=j)
        F_net = m_cm["total_force"]
        # Verify moving-contact-point wrench shift identity: M_contact - M_COM = (r_c - r_contact) x F_net = (0, R) x (m_c*a_c, 0) = -R*m_c*a_c
        shift_ct_err = float((m_ct["total_moment"] - m_cm["total_moment"]) - nqc.cross2(r_c[:, j] - r_contact[:, j], F_net))
        # Verify physical relation at contact point: M_contact == -R * T (friction has zero arm!)
        contact_rope_err = float(m_ct["total_moment"] - (-R_val * float(traj.read("T")[j])))
        q3_cyl_moments[lbl] = {
            "t": float(traj.time[j]),
            "M_about_COM_Nm": float(m_cm["total_moment"]),
            "M_about_contact_Nm": float(m_ct["total_moment"]),
            "M_about_origin_Nm": float(m_or["total_moment"]),
            "I_c_alpha_c_Nm": float(traj.read("cylBody.I")[0] * traj.read("cylBody.z")[j]),
            "minus_R_T_Nm": float(-R_val * traj.read("T")[j]),
            "shift_contact_err_Nm": shift_ct_err,
            "contact_eq_minus_R_T_err_Nm": contact_rope_err,
        }

    # Q4: Whole moving mechanical assembly (excluding fixed bases + thermal calorimeter)
    whole_mech = plank_cyl_mech | {"rope", "hangRail", "hangMass"}
    c_whole = nqc.subsystem_cut(topo, traj, whole_mech, reference_label="world_origin")

    # Q5a: Kinematic constraint checks split strictly by native event-row segments
    seg_slip = slice(ev["segments"][1]["start"], ev["segments"][1]["end"] + 1)
    seg_roll = slice(ev["segments"][2]["start"], ev["segments"][2]["end"] + 1)
    a_p = traj.read("plankBody.a[1]")
    a_c = traj.read("cylBody.a[1]")
    z_c = traj.read("cylBody.z")
    a_h = traj.read("hangMass.a[2]")
    u_slip = traj.read("u")
    q5_kin = {
        "rope_accel_coupling_max_err_mps2": float(np.max(np.abs(a_h + a_c))),
        "rope_length_drift_max_m": float(np.max(np.abs(traj.read("L_rope_drift")))),
        "slip_segment_rows": [ev["segments"][1]["start"], ev["segments"][1]["end"]],
        "roll_segment_rows": [ev["segments"][2]["start"], ev["segments"][2]["end"]],
        "roll_segment_max_abs_u_mps": float(np.max(np.abs(u_slip[seg_roll]))),
        "roll_segment_max_no_slip_accel_err_mps2": float(np.max(np.abs((a_c - a_p + R_val * z_c)[seg_roll]))),
        "slip_to_roll_event": {
            side: {
                "row": roll_ev[side], "t": float(traj.time[roll_ev[side]]),
                "s": float(traj.read("s")[roll_ev[side]]), "u": float(u_slip[roll_ev[side]]),
                "mode": int(round(float(traj.read("frictionMode")[roll_ev[side]]))),
                "locked": bool(round(float(traj.read("isLocked")[roll_ev[side]]))),
                "f_friction": float(traj.read("f_friction")[roll_ev[side]]),
                "T": float(traj.read("T")[roll_ev[side]]),
                "a_p": float(a_p[roll_ev[side]]), "a_c": float(a_c[roll_ev[side]]), "z_c": float(z_c[roll_ev[side]]),
            }
            for side in ("left", "right")
        },
        "domain_margins": {
            "min_N_N": float(np.min(traj.read("N"))),
            "min_N_floor_N": float(np.min(traj.read("N_floor"))),
            "min_T_N": float(np.min(traj.read("T"))),
            "s_range_m": [float(np.min(traj.read("s"))), float(np.max(traj.read("s")))],
            "refusedEdge": bool(round(float(traj.read("refusedEdge")[-1]))),
            "refusedNormal": bool(round(float(traj.read("refusedNormal")[-1]))),
            "refusedSlack": bool(round(float(traj.read("refusedSlack")[-1]))),
        },
    }

    def snap_cut_summary(cut: dict, j: int) -> dict:
        return {
            "t": float(traj.time[j]),
            "selected_bodies": cut["selected_planar_bodies"],
            "non_body_members": cut["non_body_members"],
            "has_non_planar_boundary": cut["has_non_planar_boundary"],
            "planar_boundary_ports": [
                {
                    "inside": pc["inside_ports"], "outside": pc["outside_ports"],
                    "ownership": pc["node_ownership"],
                    "exterior_loads": [
                        {"port": el["port"], "force": el["force"][:, j].tolist(), "couple": float(el["couple"][j]), "moment": float(el["moment_about_ref"][j])}
                        for el in pc["exterior_port_loads"]
                    ],
                }
                for pc in cut["planar_cuts"]
            ],
            "non_planar_boundary": [
                {k: (float(v[j]) if isinstance(v, np.ndarray) else v) for k, v in nc.items() if k != "exterior_port_loads"}
                for nc in cut["non_planar_cuts"]
            ],
            "resultant_force": cut["planar_resultant_force"][:, j].tolist(),
            "resultant_moment": float(cut["planar_resultant_moment"][j]),
            "same_solve_max_force_diff_N": cut["same_solve_body_inertia"]["max_force_diff_N"],
            "same_solve_max_moment_diff_Nm": cut["same_solve_body_inertia"]["max_moment_diff_Nm"],
        }

    queries = {
        "topology": {"components": len(topo["components"]), "nodes": len(topo["nodes"]), "node_domains": [n["domain"] for n in topo["nodes"]]},
        "node_conservation": nodes_ok,
        "event_summary": ev,
        "q1_cyl_alone_slip": snap_cut_summary(c_cyl, i_slip),
        "q1_cyl_alone_roll": snap_cut_summary(c_cyl, i_roll),
        "q1_cyl_plus_spin_slip": snap_cut_summary(c_cyl_spin, i_slip),
        "q1_revolute_flange_eq_frame_a_couple_max_err_Nm": revolute_flange_eq_frame_a_couple_err,
        "q2_plank_alone_slip": snap_cut_summary(c_plank, i_slip),
        "q2_plank_alone_roll": snap_cut_summary(c_plank, i_roll),
        "q2_plank_cyl_cluster_slip": snap_cut_summary(c_pc, i_slip),
        "q2_plank_cyl_cluster_roll": snap_cut_summary(c_pc, i_roll),
        "q2_plank_cyl_horiz_force_eq_T_max_err_N": float(np.max(np.abs(pc_proj["along_axis"] - traj.read("T")))),
        "q2_composite_body_helper": comp_pc,
        "q3_cyl_three_references": q3_cyl_moments,
        "q4_whole_moving_mech_roll": snap_cut_summary(c_whole, i_roll),
        "q5_kinematics_and_events": q5_kin,
    }
    return queries, traj, ev


# --- Part B: Independent closed-form analytical oracle (parameters only!) ---
def independent_cs2_oracle(traj: nqc.TrajectoryView, ev: dict) -> dict:
    M_p = float(traj.read("M_p")[0])
    m_c = float(traj.read("m_c")[0])
    m_h = float(traj.read("m_h")[0])
    R = float(traj.read("R")[0])
    k_I = float(traj.read("inertiaFactor")[0])
    mu_s = float(traj.read("mu_s")[0])
    mu_k = float(traj.read("mu_k")[0])
    g = float(traj.read("g")[0])
    L_p = float(traj.read("L_p")[0])
    v_p0 = float(traj.read("v_p0")[0])
    v_c0 = float(traj.read("v_c0")[0])
    w0 = float(traj.read("omega0")[0])
    s0 = float(traj.read("s0")[0])

    # Phase 1: Initial forward slip (u0 = v_c0 - v_p0 + R*w0 = +1.0 m/s > 0)
    u0 = v_c0 - v_p0 + R * w0
    assert u0 > 0.0
    f_slip = -mu_k * m_c * g
    a_p_slip = -f_slip / M_p
    a_c_slip = (m_h * g + f_slip) / (m_c + m_h)
    alpha_slip = f_slip / (k_I * m_c * R)
    T_slip = m_h * (g - a_c_slip)
    du_dt = a_c_slip - a_p_slip + R * alpha_slip
    t_roll = -u0 / du_dt
    s_roll = s0 + (v_c0 - v_p0) * t_roll + 0.5 * (a_c_slip - a_p_slip) * t_roll**2
    v_rel_roll = (v_c0 - v_p0) + (a_c_slip - a_p_slip) * t_roll

    # Phase 2: Pure rolling (a_c - a_p + R*alpha = 0, f = k_I*m_c*R*alpha = -M_p*a_p, (m_c+m_h)*a_c = m_h*g + f)
    A = np.array([
        [M_p, 0.0, 0.0, 1.0],
        [0.0, m_c + m_h, 0.0, -1.0],
        [0.0, 0.0, k_I * m_c * R, -1.0],
        [-1.0, 1.0, R, 0.0],
    ])
    b = np.array([0.0, m_h * g, 0.0, 0.0])
    a_p_roll, a_c_roll, alpha_roll, f_roll = map(float, np.linalg.solve(A, b))
    T_roll = m_h * (g - a_c_roll)
    roll_reserve = mu_s * m_c * g - abs(f_roll)
    a_rel_roll = a_c_roll - a_p_roll
    dt_edge = (-v_rel_roll + math.sqrt(v_rel_roll**2 + 2.0 * a_rel_roll * (L_p / 2.0 - s_roll))) / a_rel_roll
    t_edge = t_roll + dt_edge

    # Compare against native segments strictly by row index
    seg1 = slice(ev["segments"][1]["start"], ev["segments"][1]["end"] + 1)
    seg2 = slice(ev["segments"][2]["start"], ev["segments"][2]["end"] + 1)
    t_roll_native = ev["event_pairs"][1]["time"]
    t_edge_native = ev["event_pairs"][2]["time"]
    return {
        "phase1_slip_pred": {"a_p": a_p_slip, "a_c": a_c_slip, "alpha_c": alpha_slip, "f_fric": f_slip, "T": T_slip, "t_roll_s": t_roll},
        "phase2_roll_pred": {"a_p": a_p_roll, "a_c": a_c_roll, "alpha_c": alpha_roll, "f_fric": f_roll, "T": T_roll, "static_reserve_N": roll_reserve, "t_edge_s": t_edge},
        "native_vs_independent_errors": {
            "t_roll_err_s": abs(t_roll - t_roll_native),
            "t_edge_err_s": abs(t_edge - t_edge_native),
            "slip_a_p_max_err": float(np.max(np.abs(traj.read("plankBody.a[1]")[seg1] - a_p_slip))),
            "slip_a_c_max_err": float(np.max(np.abs(traj.read("cylBody.a[1]")[seg1] - a_c_slip))),
            "slip_alpha_max_err": float(np.max(np.abs(traj.read("cylBody.z")[seg1] - alpha_slip))),
            "slip_T_max_err": float(np.max(np.abs(traj.read("T")[seg1] - T_slip))),
            "roll_a_p_max_err": float(np.max(np.abs(traj.read("plankBody.a[1]")[seg2] - a_p_roll))),
            "roll_a_c_max_err": float(np.max(np.abs(traj.read("cylBody.a[1]")[seg2] - a_c_roll))),
            "roll_alpha_max_err": float(np.max(np.abs(traj.read("cylBody.z")[seg2] - alpha_roll))),
            "roll_f_fric_max_err": float(np.max(np.abs(traj.read("f_friction")[seg2] - f_roll))),
            "roll_T_max_err": float(np.max(np.abs(traj.read("T")[seg2] - T_roll))),
        },
    }


def main() -> None:
    sha = verify_freeze()
    queries, traj, ev = run_cs2_queries()
    oracle = independent_cs2_oracle(traj, ev)
    report = {"frozen_core_sha256": sha, "queries": queries, "independent_oracle": oracle}
    (CORE_DIR / "transfer_cs2_results.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(f"Frozen core SHA-256 verified: {sha}")
    print("Topology:", queries["topology"])
    print("Q1a cylBody alone (slip): M_COM=", queries["q1_cyl_alone_slip"]["resultant_moment"],
          "same_solve_M_diff=", queries["q1_cyl_alone_slip"]["same_solve_max_moment_diff_Nm"])
    print("Q1b {cylBody,cylSpin} (slip): non_planar=", queries["q1_cyl_plus_spin_slip"]["non_planar_boundary"],
          "planar_only_M_diff=", queries["q1_cyl_plus_spin_slip"]["same_solve_max_moment_diff_Nm"],
          "revolute_flange_eq_frame_a_err=", queries["q1_revolute_flange_eq_frame_a_couple_max_err_Nm"])
    print("Q2b {plank+cyl+contact} horiz_F == T err:", queries["q2_plank_cyl_horiz_force_eq_T_max_err_N"],
          "non_planar=", queries["q2_plank_cyl_cluster_roll"]["non_planar_boundary"])
    print("Q3 cyl moments:", json.dumps(queries["q3_cyl_three_references"], indent=2))
    print("Q4 whole moving mech: planar_cuts=", len(queries["q4_whole_moving_mech_roll"]["planar_boundary_ports"]),
          "non_planar=", queries["q4_whole_moving_mech_roll"]["non_planar_boundary"],
          "F_diff=", queries["q4_whole_moving_mech_roll"]["same_solve_max_force_diff_N"],
          "M_diff=", queries["q4_whole_moving_mech_roll"]["same_solve_max_moment_diff_Nm"])
    print("Q5 kinematics:", json.dumps(queries["q5_kinematics_and_events"], indent=2))
    print("Independent oracle:", json.dumps(oracle, indent=2))


if __name__ == "__main__":
    main()
