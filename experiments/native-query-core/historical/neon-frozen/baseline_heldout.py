"""Baseline reproduction on HeldOutIncline (fefa1a2) using native_query_core.py.

Reuses the existing native exports in experiments/llm-native-query-study/native/
(zero new OMC simulations) and checks exact agreement with results.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

CORE_DIR = Path(__file__).resolve().parent
STUDY_DIR = CORE_DIR.parent / "llm-native-query-study"
NATIVE_DIR = STUDY_DIR / "native"

sys.path.insert(0, str(CORE_DIR))
import native_query_core as nqc


def main() -> None:
    prior = json.loads((STUDY_DIR / "results.json").read_bytes())
    summary = {}
    for name in ("Slide", "Stick"):
        topo = nqc.extract_connection_sets(NATIVE_DIR / f"{name}.instance.json")
        traj = nqc.TrajectoryView(NATIVE_DIR / f"{name}_res.mat")
        node_cons = nqc.check_node_conservation(topo, traj)
        ev = nqc.event_rows(traj.time)

        e0 = traj.vec2("inclineGuide", ("e0[1]", "e0[2]"))
        n0 = traj.vec2("inclineGuide", ("n0[1]", "n0[2]"))
        r1 = traj.vec2("blockBody", ("r[1]", "r[2]"))
        r3 = traj.vec2("payload", ("r[1]", "r[2]"))
        m1, m3 = float(traj.read("blockBody.m")[0]), float(traj.read("payload.m")[0])
        r_cm = (m1 * r1 + m3 * r3) / (m1 + m3)
        p_pulley = traj.vec2("pulleyMount.frame", ("x", "y"))

        # 1. Payload alone
        c_pay = nqc.subsystem_cut(topo, traj, {"payload"}, reference_point=r3, reference_label="payload_COM")
        pay_proj = nqc.project_vector(c_pay["planar_resultant_force"], e0, n0)

        # 2. Rigid cluster about 4 reference points via reduce_planar_loads (reusing single cut!)
        cluster = {"blockBody", "payload", "payloadOffset"}
        c_cl = nqc.subsystem_cut(topo, traj, cluster, reference_point=r_cm, reference_label="cluster_COM")
        cl_proj = nqc.project_vector(c_cl["planar_resultant_force"], e0, n0)
        red_a = nqc.reduce_planar_loads(c_cl["unsummed_planar_records"], r1, idx=0)
        red_o = nqc.reduce_planar_loads(c_cl["unsummed_planar_records"], np.zeros(2), idx=0)
        red_p = nqc.reduce_planar_loads(c_cl["unsummed_planar_records"], p_pulley, idx=0)

        # 3. Whole moving assembly (including indexed pulley cut & internal spring/rope/guides)
        whole = cluster | {"hanging", "inclineGuide", "hangingGuide", "rope", "inclineSpring"}
        c_whole = nqc.subsystem_cut(topo, traj, whole, reference_label="world_origin")

        # 4. Mixed frame + 1-D flange boundary (excluding guides)
        mixed = cluster | {"hanging", "rope", "inclineSpring"}
        c_mixed = nqc.subsystem_cut(topo, traj, mixed, reference_label="world_origin")

        # Verify exact agreement with prior results.json
        pcase = prior["cases"][name]
        assert abs(float(pay_proj["along_axis"][0]) - pcase["q1_payload_alone"]["release"]["total_f_along_e0"]) <= 1e-14
        assert abs(float(cl_proj["along_axis"][0]) - pcase["q1_cluster_rigid"]["release"]["total_f_along_e0"]) <= 1e-14
        assert abs(float(c_cl["planar_resultant_moment"][0]) - pcase["q2_moments_three_refs"]["release"]["about_cluster_COM"]["total_moment_about_ref"]) <= 1e-14
        assert abs(float(red_a["total_moment"]) - pcase["q2_moments_three_refs"]["release"]["about_block_frame_a"]["total_moment_about_ref"]) <= 1e-14
        assert abs(float(red_o["total_moment"]) - pcase["q2_moments_three_refs"]["release"]["about_world_origin"]["total_moment_about_ref"]) <= 1e-14
        assert abs(float(red_p["total_moment"]) - pcase["q2_moments_three_refs"]["release"]["about_pulley_mount"]["total_moment_about_ref"]) <= 5e-14
        assert abs(c_whole["same_solve_body_inertia"]["max_force_diff_N"] - pcase["q3_expanding_subsystems"]["whole_moving_with_guides_release"]["full_traj_max_force_residual_N"]) <= 1e-14
        assert len(c_mixed["planar_cuts"]) == 3 and len(c_mixed["non_planar_cuts"]) == 2 and c_mixed["has_non_planar_boundary"]
        assert len(ev["event_pairs"]) == len(pcase["q5_stick_slip_and_events"]["event_pairs"])

        # Verify fail-closed refusals on bad inputs
        refusals = {}
        for label, fn in (
            ("unknown_component", lambda: nqc.subsystem_cut(topo, traj, {"noSuchBody"})),
            ("non_unit_axis", lambda: nqc.project_vector(c_cl["planar_resultant_force"], np.array([2.0, 0.0]))),
            ("missing_channel", lambda: traj.read("noSuchComponent.x")),
        ):
            try:
                fn()
                raise AssertionError(f"Expected refusal for {label}")
            except (ValueError, KeyError) as exc:
                refusals[label] = f"{type(exc).__name__}: {exc}"

        summary[name] = {
            "nodes": len(topo["nodes"]),
            "max_node_flow_err": max(x.get("flow_f_err", x.get("flow_err", 0.0)) for x in node_cons),
            "event_pairs": ev["event_pairs"],
            "payload_release_F_e0": float(pay_proj["along_axis"][0]),
            "cluster_release_F_e0": float(cl_proj["along_axis"][0]),
            "cluster_release_moments": {
                "COM": float(c_cl["planar_resultant_moment"][0]),
                "block_a": float(red_a["total_moment"]),
                "origin": float(red_o["total_moment"]),
                "pulley": float(red_p["total_moment"]),
            },
            "whole_moving_same_solve_diff": {
                "force_N": c_whole["same_solve_body_inertia"]["max_force_diff_N"],
                "moment_Nm": c_whole["same_solve_body_inertia"]["max_moment_diff_Nm"],
            },
            "mixed_non_planar_domains": [x["domain"] for x in c_mixed["non_planar_cuts"]],
            "refusals_verified": refusals,
        }

    out = CORE_DIR / "baseline_heldout.json"
    out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
