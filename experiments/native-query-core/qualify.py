"""Qualify the corrected native_query_core against the review counterexamples and historical evidence.

Usage:
  python experiments/native-query-core/export_fixtures.py <exports>
  python experiments/native-query-core/qualify.py <exports> <work>

Historical drivers (historical/neon-frozen/*.py, historical/review/repeated_queries.py) are executed
UNCHANGED from temporary copies, with the corrected module supplied as `native_query_core`.
Their outputs are compared field by field with the historical JSON.
Same-solve consistency and independent physics are reported separately.
"""
from __future__ import annotations

import contextlib
import io
import json
import os
import runpy
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import native_query_core as nqc  # noqa: E402

NEON = HERE / "historical/neon-frozen"
REVIEW = HERE / "historical/review"


def numeric_compare(a, b, path=""):
    same, diffs = 0, []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                diffs.append((path + "." + k, "key only in one side"))
                continue
            s, d = numeric_compare(a[k], b[k], path + "." + k)
            same, diffs = same + s, diffs + d
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            diffs.append((path, f"length {len(a)} vs {len(b)}"))
        for i, (u, v) in enumerate(zip(a, b)):
            s, d = numeric_compare(u, v, f"{path}[{i}]")
            same, diffs = same + s, diffs + d
    elif isinstance(a, (int, float)) and not isinstance(a, bool) and isinstance(b, (int, float)) and not isinstance(b, bool):
        if a == b:
            same += 1
        else:
            diffs.append((path, a, b))
    elif a != b:
        diffs.append((path, str(a)[:80], str(b)[:80]))
    return same, diffs


def expect_refusal(fn, needle):
    try:
        fn()
    except (ValueError, KeyError, RuntimeError) as exc:
        msg = f"{type(exc).__name__}: {exc}"
        assert needle in msg, (needle, msg)
        return msg
    raise AssertionError(f"expected refusal containing {needle!r}")


def run_historical(script: Path, workdir: Path) -> str:
    sys.modules["native_query_core"] = nqc
    buf = io.StringIO()
    cwd = os.getcwd()
    try:
        os.chdir(workdir)
        with contextlib.redirect_stdout(buf):
            runpy.run_path(str(script), run_name="__main__")
    finally:
        os.chdir(cwd)
    assert sys.modules["native_query_core"] is nqc and hasattr(nqc, "HELPER_PINS")
    return buf.getvalue()


def pins(results):
    results["helper_pins"] = nqc.verify_helper_pins()
    with tempfile.TemporaryDirectory() as tmp:
        tools = Path(tmp)
        for name in nqc.HELPER_PINS:
            shutil.copy(nqc._TOOLS / name, tools / name)
        with open(tools / "native_run.py", "a", encoding="utf-8") as fh:
            fh.write("\n# drift\n")
        results["pin_drift_refusal"] = expect_refusal(lambda: nqc.verify_helper_pins(tools), "differs from its pin")


def counterexamples(ex: Path, results):
    out = {}
    # C1: legal connect() to a disabled conditional component
    topo = nqc.extract_connection_sets(ex / "CondInactive.instance.json")
    traj = nqc.TrajectoryView(ex / "CondInactive_res.mat")
    cut = nqc.subsystem_cut(topo, traj, {"cart"})
    assert any(d["lhs"].startswith("push.") or d["rhs"].startswith("push.") for d in topo["dropped_connections"])
    assert cut["completeness"]["status"] == "complete_same_solve_closed"
    data = json.loads((ex / "CondInactive.instance.json").read_bytes())
    for el in data["elements"]:
        if el.get("name") == "push":
            el["name"] = "pushRenamed"
    out["C1"] = {"dropped_connections": topo["dropped_connections"], "cart_status": cut["completeness"]["status"],
                 "unknown_component_still_refused": expect_refusal(lambda: nqc.extract_connection_sets(data), "unknown component")}
    # C2: for-loop connections, resolved with the existing sollab_analysis helpers
    topo = nqc.extract_connection_sets(ex / "ForChain.instance.json")
    traj = nqc.TrajectoryView(ex / "ForChain_res.mat")
    ports = sorted(p for n in topo["nodes"] for p in n["ports"])
    whole = {"pivot", "link[1]", "link[2]", "link[3]", "mass[1]", "mass[2]", "mass[3]"}
    c_m2 = nqc.subsystem_cut(topo, traj, {"mass[2]"})
    c_all = nqc.subsystem_cut(topo, traj, whole)
    assert topo["loop_connections_resolved"] and "mass[3].frame_a" in ports
    assert c_m2["completeness"]["status"] == c_all["completeness"]["status"] == "complete_same_solve_closed"
    raw = json.loads((ex / "ForChain.instance.json").read_bytes())
    raw.pop("connectEquations", None)
    out["C2"] = {"nodes": [n["ports"] for n in topo["nodes"]],
                 "mass2_status": c_m2["completeness"]["status"], "mass2_closure_N": c_m2["same_solve_body_inertia"]["max_force_diff_N"],
                 "chain_status": c_all["completeness"]["status"], "chain_closure_N": c_all["same_solve_body_inertia"]["max_force_diff_N"],
                 "without_connectEquations": expect_refusal(lambda: nqc.extract_connection_sets(raw), "Unresolved loop-generated connection")}
    # C3: nested mass and a Body whose gravity is disabled by a modifier
    topo = nqc.extract_connection_sets(ex / "HiddenMass.instance.json")
    traj = nqc.TrajectoryView(ex / "HiddenMass_res.mat")
    cut = nqc.subsystem_cut(topo, traj, {"arm", "tip"})
    g = traj.vec2("planarWorld", ("g[1]", "g[2]"))
    true_ma = traj.read("arm.body.m")[0] * traj.vec2("arm.body", ("a[1]", "a[2]")) + traj.read("tip.m")[0] * traj.vec2("tip", ("a[1]", "a[2]"))
    true_ext = true_ma  # Newton: all external loads (ports + all gravity) = sum m a
    missing = float(np.max(np.abs(cut["accounted_planar_force"] - true_ext)))
    assert cut["completeness"]["status"] == "incomplete" and cut["planar_resultant_force"] is None
    tip = nqc.subsystem_cut(topo, traj, {"tip"})
    assert topo["planar_bodies"]["tip"]["enable_gravity"] is False and not tip["gravity_records"]
    out["C3"] = {"status": cut["completeness"]["status"], "reasons": cut["completeness"]["reasons"],
                 "planar_resultant_force": cut["planar_resultant_force"], "accounted_minus_true_external_max_N": missing,
                 "arm_weight_N": float(traj.read("arm.body.m")[0] * np.max(np.abs(g[1]))),
                 "tip_alone_status": tip["completeness"]["status"], "tip_gravity_records": len(tip["gravity_records"])}
    # C4: joint drive flange inside the selection (no double count)
    topo = nqc.extract_connection_sets(ex / "FlangeInside.instance.json")
    traj = nqc.TrajectoryView(ex / "FlangeInside_res.mat")
    cut = nqc.subsystem_cut(topo, traj, {"rail", "cart"})
    assert cut["completeness"]["status"] == "complete_same_solve_closed" and cut["has_non_planar_boundary"]
    out["C4"] = {"status": cut["completeness"]["status"], "non_planar_domains": [c["domain"] for c in cut["non_planar_cuts"]],
                 "closure_N": cut["same_solve_body_inertia"]["max_force_diff_N"]}
    # Uniform record fields (the review's KeyError)
    topo = nqc.extract_connection_sets(ex / "CS2.instance.json")
    traj = nqc.TrajectoryView(ex / "CS2_res.mat")
    recs = nqc.subsystem_cut(topo, traj, {"plankBody"})["unsummed_planar_records"]
    base = {"kind", "port", "owner", "owner_class", "node_ownership", "point", "force", "couple", "moment_about_ref", "source_note"}
    assert all(base <= set(r) for r in recs) and [r["port"] for r in recs]
    out["record_fields"] = {"kinds": sorted({r["kind"] for r in recs}), "ports": [r["port"] for r in recs], "base_fields": sorted(base)}
    # Original refusal paths
    out["refusals"] = {
        "unknown_selection": expect_refusal(lambda: nqc.subsystem_cut(topo, traj, {"noSuchBody"}), "Unknown component"),
        "non_unit_axis": expect_refusal(lambda: nqc.project_vector(np.zeros((2, 3)), np.array([2.0, 0.0])), "not unit length"),
        "missing_channel": expect_refusal(lambda: traj.read("noSuchComponent.x"), "Missing or unexported MAT channel"),
    }
    results["counterexamples"] = out


def inventory_and_event_sides(ex: Path, results):
    """Native qualification of the 2026-12-04 corrections (independent review of 92d530a).

    Inertia inventory: free fall of an exact Body, a Body subclass and a wrapped subclass.
    Event sides: every duplicate-timestamp friction transition of the native CS2 result.
    """
    out = {}
    topo = nqc.extract_connection_sets(ex / "FreeFall.instance.json")
    traj = nqc.TrajectoryView(ex / "FreeFall_res.mat")
    g = 9.81  # PlanarWorld default gravity magnitude; parameters only
    for name, prefix, mass in (("plain", "plain", 1.0), ("faller", "faller", 1.0), ("holder", "holder.body", 0.5)):
        cut = nqc.subsystem_cut(topo, traj, {name})
        native_ma = traj.read(f"{prefix}.m") * traj.vec2(prefix, ("a[1]", "a[2]"))
        oracle = np.array([[0.0], [-mass * g]])  # independent: free fall, parameters only
        out[name] = {"class": topo["components"][name], "status": cut["completeness"]["status"],
                     "reasons": [r["reason"] for r in cut["completeness"]["reasons"]],
                     "resultant_reported": cut["planar_resultant_force"] is not None,
                     "native_m_a_minus_oracle_max_N": float(np.max(np.abs(native_ma - oracle))),
                     "accounted_force_max_abs_N": float(np.max(np.abs(cut["accounted_planar_force"])))}
        assert out[name]["native_m_a_minus_oracle_max_N"] < 1e-9
    assert out["plain"]["status"] == "complete_same_solve_closed"
    assert float(np.max(np.abs(nqc.subsystem_cut(topo, traj, {"plain"})["planar_resultant_force"]
                               - np.array([[0.0], [-g]])))) < 1e-9
    for name in ("faller", "holder"):
        assert out[name]["status"] == "incomplete" and not out[name]["resultant_reported"], out[name]
        assert "member_inertia_not_accounted" in out[name]["reasons"]
    assert topo["unaccounted_inertia"]["faller"]["planar_body_subclass"]
    assert topo["nested_planar_bodies"]["holder"]["planar_bodies"] == ["body"]
    out["non_finite_reference"] = expect_refusal(
        lambda: nqc.subsystem_cut(topo, traj, {"plain"}, reference_point=np.array([np.nan, 0.0])), "finite")
    # Event sides on native duplicate-timestamp rows (CS2 friction transitions)
    traj = nqc.TrajectoryView(ex / "CS2_res.mat")
    mode = traj.read("frictionMode")
    pairs = [i for i in np.flatnonzero(np.diff(traj.time) == 0) if mode[i] != mode[i + 1]]
    assert pairs
    sides = []
    for i in pairs:
        t = float(traj.time[i])
        for offset in (0.0, 2e-12, -2e-12, 1e-9):
            for side, row in (("left", i), ("right", i + 1)):
                snap = nqc.snapshot_index(traj.time, t + offset, side=side)
                assert snap["index"] == row and snap["at_event"] and snap["side_used"] == side, (t, offset, side, snap)
                assert mode[snap["index"]] == mode[row]
        sides.append({"time": t, "left_mode": float(mode[i]), "right_mode": float(mode[i + 1])})
    out["event_sides"] = {"transitions": sides, "offsets_checked_s": [0.0, 2e-12, -2e-12, 1e-9]}
    results["inventory_and_event_sides"] = out


def baseline(ex: Path, work: Path, results):
    hist = json.loads((NEON / "baseline_heldout.json").read_bytes())
    core = work / "baseline/core"
    native = work / "baseline/llm-native-query-study/native"
    core.mkdir(parents=True)
    native.mkdir(parents=True)
    shutil.copy(NEON / "baseline_heldout.py", core / "baseline_heldout.py")
    for name in ("Slide", "Stick"):
        for suffix in (".instance.json", "_res.mat"):
            shutil.copy(ex / f"{name}{suffix}", native / f"{name}{suffix}")
    # The historical script asserts against the prior study's results.json; supply exactly the
    # historical frozen-core values it checks, so its asserts compare corrected vs frozen outputs.
    prior = {"cases": {n: {
        "q1_payload_alone": {"release": {"total_f_along_e0": h["payload_release_F_e0"]}},
        "q1_cluster_rigid": {"release": {"total_f_along_e0": h["cluster_release_F_e0"]}},
        "q2_moments_three_refs": {"release": {
            "about_cluster_COM": {"total_moment_about_ref": h["cluster_release_moments"]["COM"]},
            "about_block_frame_a": {"total_moment_about_ref": h["cluster_release_moments"]["block_a"]},
            "about_world_origin": {"total_moment_about_ref": h["cluster_release_moments"]["origin"]},
            "about_pulley_mount": {"total_moment_about_ref": h["cluster_release_moments"]["pulley"]}}},
        "q3_expanding_subsystems": {"whole_moving_with_guides_release": {"full_traj_max_force_residual_N": h["whole_moving_same_solve_diff"]["force_N"]}},
        "q5_stick_slip_and_events": {"event_pairs": h["event_pairs"]}} for n, h in hist.items()}}
    (work / "baseline/llm-native-query-study/results.json").write_text(json.dumps(prior), encoding="utf-8")
    run_historical(core / "baseline_heldout.py", core)
    new = json.loads((core / "baseline_heldout.json").read_bytes())
    same, diffs = numeric_compare(new, hist)
    results["baseline_heldout"] = {"identical_numeric": same, "differences": diffs}


def cs2(ex: Path, work: Path, results):
    d = work / "cs2"
    (d / "transfer_native").mkdir(parents=True)
    for f in ("transfer_cs2.py", "FREEZE.txt", "native_query_core.py"):
        shutil.copy(NEON / f, d / f)  # the historical core is present only so verify_freeze() can check the freeze record
    for suffix in (".instance.json", "_res.mat"):
        shutil.copy(ex / f"CS2{suffix}", d / "transfer_native" / f"CS2{suffix}")
    run_historical(d / "transfer_cs2.py", d)
    import event_balance
    assert Path(event_balance.__file__).resolve().parent == nqc._TOOLS.resolve()
    new = json.loads((d / "transfer_cs2_results.json").read_bytes())
    hist = json.loads((NEON / "transfer_cs2_results.json").read_bytes())
    same, diffs = numeric_compare(new, hist)
    oracle = new["independent_oracle"]
    results["cs2"] = {"identical_numeric": same, "differences": diffs, "independent_oracle": oracle}
    # three follow-up questions from the review, executed unchanged against the corrected core
    text = run_historical(REVIEW / "repeated_queries.py", d)
    expected = [
        "Q-a 0.3 [('axleElevation.frame_a', [1.962, -19.62]), ('plankRail.frame_b', [0.0, 49.05])]",
        "Q-b 0.20387359836901342 {'left': 49.05, 'right': 49.05}",
        "Q-c 0.6 -0.8502000000000001 [5.232, 0.0]",
    ]
    lines = [ln.strip() for ln in text.splitlines() if ln.startswith("Q-")]
    results["follow_up_questions"] = {"output": lines, "identical_to_review": lines == expected}


def main(ex: Path, work: Path) -> dict:
    work.mkdir(parents=True, exist_ok=True)
    results = {"core_sha256": __import__("hashlib").sha256((HERE / "native_query_core.py").read_bytes().replace(b"\r\n", b"\n")).hexdigest()}
    pins(results)
    counterexamples(ex, results)
    inventory_and_event_sides(ex, results)
    baseline(ex, work, results)
    cs2(ex, work, results)
    prov = ex / "export-provenance.json"
    results["export_provenance"] = json.loads(prov.read_bytes()) if prov.is_file() else None
    (work / "qualification.json").write_text(json.dumps(results, indent=2, default=lambda x: None if x is None else f"array{np.shape(x)}") + "\n", encoding="utf-8")
    return results


if __name__ == "__main__":
    r = main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
    print(json.dumps({k: (v if k in ("baseline_heldout", "follow_up_questions") else "see qualification.json") for k, v in r.items()}, indent=2, default=str))
    print("cs2 identical", r["cs2"]["identical_numeric"], "diffs", len(r["cs2"]["differences"]), r["cs2"]["differences"][:5])
