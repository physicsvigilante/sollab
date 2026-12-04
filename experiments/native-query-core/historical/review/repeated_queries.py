"""Three fresh natural questions on the existing CS2 simulation, using only the frozen core API."""
import sys; from pathlib import Path; import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); import native_query_core as nqc
topo = nqc.extract_connection_sets("transfer_native/CS2.instance.json"); traj = nqc.TrajectoryView("transfer_native/CS2_res.mat")

# Q-a: What horizontal force does the cylinder mechanism exert on the plank at t = 0.30 s, and which way?
j = nqc.snapshot_index(traj.time, 0.30)["index"]
cut = nqc.subsystem_cut(topo, traj, {"plankBody"})
qa = [(r["port"], r["force"][:, j].round(6).tolist()) for r in cut["unsummed_planar_records"] if r["kind"] == "exterior_planar_port"]
print("Q-a", traj.time[j], qa)

# Q-b: At the slip-to-roll event, how does the floor normal on the plank change across the left/right rows?
ev = nqc.event_rows(traj.time)["event_pairs"][1]
nf = {s: r["force"][1, ev[s]] for s in ("left", "right") for r in cut["unsummed_planar_records"] if r.get("port") == "plankRail.frame_b"}  # gravity records have no "port" key
print("Q-b", ev["time"], {k: round(float(v), 9) for k, v in nf.items()})

# Q-c: Moment about the plank's COM of all loads on the cylinder alone at t = 0.60 s (a moving, non-COM origin for the cylinder)
k = nqc.snapshot_index(traj.time, 0.60)["index"]
red = nqc.reduce_planar_loads(nqc.subsystem_cut(topo, traj, {"cylBody"})["unsummed_planar_records"], traj.vec2("plankBody", ("r[1]", "r[2]")), idx=k)
print("Q-c", traj.time[k], float(red["total_moment"]), red["total_force"].round(6).tolist())
