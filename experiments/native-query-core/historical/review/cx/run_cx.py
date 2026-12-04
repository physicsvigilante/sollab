import json, sys, traceback
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))            # review copy of the frozen core (hash-checked)
import native_query_core as nqc
out = {}
def attempt(label, fn):
    try:
        out[label] = fn()
    except Exception as e:
        out[label] = {"exception": type(e).__name__, "message": str(e)[:300]}
    print(label, json.dumps(out[label], default=lambda x: f"array{np.shape(x)}")[:900]); print()

# C1 disabled conditional component with a connection
attempt("C1_cond_inactive_topology", lambda: {"nodes": nqc.extract_connection_sets("CondInactive.instance.json")["nodes"]})

# C2 for-loop connections
def c2():
    topo = nqc.extract_connection_sets("ForChain.instance.json")
    traj = nqc.TrajectoryView("ForChain_res.mat")
    conn = [n["ports"] for n in topo["nodes"]]
    cut = nqc.subsystem_cut(topo, traj, {"mass[2]"})
    return {"components": sorted(topo["components"]), "nodes": conn,
            "mass2_planar_cuts": len(cut["planar_cuts"]),
            "mass2_same_solve_force_diff": cut["same_solve_body_inertia"]["max_force_diff_N"]}
attempt("C2_for_loop", c2)

# C3 hidden mass in nested component + Body gravity disabled by modifier
def c3():
    topo = nqc.extract_connection_sets("HiddenMass.instance.json")
    traj = nqc.TrajectoryView("HiddenMass_res.mat")
    sel = {"arm", "tip"}
    cut = nqc.subsystem_cut(topo, traj, sel)
    # independent reference: pivot reaction + total gravity + total m*a over all real masses
    m_arm, m_tip = traj.read("arm.body.m")[0], traj.read("tip.m")[0]
    g = traj.vec2("planarWorld", ("g[1]", "g[2]"))
    a_arm, a_tip = traj.vec2("arm.body", ("a[1]", "a[2]")), traj.vec2("tip", ("a[1]", "a[2]"))
    true_ma = m_arm * a_arm + m_tip * a_tip
    return {"tip_enable_gravity_read_by_core": topo["planar_bodies"]["tip"]["enable_gravity"],
            "tip_enableGravity_native": float(traj.read("tip.enableGravity")[0]) if traj.has("tip.enableGravity") else "n/a",
            "selected_planar_bodies": cut["selected_planar_bodies"], "non_body_members": cut["non_body_members"],
            "gravity_records": [r["body"] for r in cut["gravity_records"]],
            "planar_resultant_vs_true_ma_max_N": float(np.max(np.abs(cut["planar_resultant_force"] - true_ma))),
            "same_solve_force_diff_N": cut["same_solve_body_inertia"]["max_force_diff_N"],
            "any_completeness_flag_keys": [k for k in cut if "complete" in k.lower() or "status" in k.lower()]}
attempt("C3_hidden_mass_and_gravity_modifier", c3)

# C4 joint drive flange inside the selection
def c4():
    topo = nqc.extract_connection_sets("FlangeInside.instance.json")
    traj = nqc.TrajectoryView("FlangeInside_res.mat")
    cut = nqc.subsystem_cut(topo, traj, {"rail", "cart"})
    return {"has_non_planar_boundary": cut["has_non_planar_boundary"],
            "non_planar_domains": [c["domain"] for c in cut["non_planar_cuts"]],
            "planar_resultant_x_max": float(np.max(np.abs(cut["planar_resultant_force"][0]))),
            "spring_force_max": float(np.max(np.abs(traj.read("spring.f")))),
            "same_solve_force_diff_N": cut["same_solve_body_inertia"]["max_force_diff_N"]}
attempt("C4_flange_inside", c4)
(HERE / "cx_results.json").write_text(json.dumps(out, indent=2, default=lambda x: f"array{np.shape(x)}") + "\n")
