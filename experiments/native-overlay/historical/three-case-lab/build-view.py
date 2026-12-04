"""Add force-vector and energy display channels to the existing comparison result."""
from pathlib import Path
import sys
from copy import deepcopy
from xml.etree import ElementTree as ET

import numpy as np
from scipy.io import loadmat, savemat

out = Path(__file__).resolve().parent
study = out.parent
sys.path.insert(0, str(study.parent / "sollab-viewer/sollab-query-core/experiments/native-query-core"))
from native_query_core import TrajectoryView, extract_connection_sets, subsystem_cut

original = study / "ThreeCasePlayback_res.mat"
playback = TrajectoryView(original)
cases = ("CompareOne", "CompareTwo", "CompareThree")
scene = ET.parse(study / "ThreeCasePlayback_visual.xml")
template = ET.parse(out / "ArrowTemplate_visual.xml").getroot().find("vector")
plots = {}
arrows = {}
scale = 0.075  # model metres per newton, common to every overlay arrow
for j, name in enumerate(cases, 1):
    v = TrajectoryView(study / f"{name}_res.mat")
    sample = np.r_[np.diff(v.time) > 0, True]
    active = playback.read("caseNumber") == j
    np.testing.assert_array_equal(v.time[sample], playback.read("caseLocalTime")[active])
    def put(name, values):
        plots.setdefault(name, np.zeros(playback.n))[active] = values[sample]
    def arrow(name, point, force, color):
        arrows.setdefault(name, color)
        for index in range(2):
            put(f"arrow.{name}.r[{index+1}]", point[index])
            put(f"arrow.{name}.coordinates[{index+1}]", scale*force[index])
    def force(port):
        return -v.vec2(port, ("fx","fy"))
    def energy(body, datum):
        vel = v.vec2(body, ("v[1]","v[2]"))
        return v.read(f"{body}.m")*(.5*np.sum(vel*vel,axis=0)-v.read("planarWorld.g[2]")*datum)
    put("motion.cartTravel_m", v.read("rail.s")-1)
    put("motion.longAngle_rad", v.read("hinge.phi"))
    put("motion.shortAngle_rad", v.read("hinge2.phi") if j > 1 else np.zeros(v.n))
    terms = {
        "cartKinetic": energy("cart", np.zeros(v.n)),
        "cartSpring": .5*v.read("spring.c_x")*(v.read("spring.s_relx")-v.read("spring.s_relx0"))**2,
        "bobSpring": .5*v.read("bobLink.k")*(v.read("bobLink.line.length")-v.read("bobLink.L0"))**2 if j == 3 else np.zeros(v.n),
        "shortPendulum": np.zeros(v.n),
    }
    arrow("cartSpring", v.vec2("cart.frame_a"), force("spring.frame_b"), (24,105,215))
    top = extract_connection_sets(study / f"{name}.instance.json")
    for idx, (body, rod, label, length, link) in enumerate([
            ("bob","rod","long",.8,"frame_a"), ("bob2","rod2","short",.53,"frame_b")]):
        if idx and j == 1:
            continue
        point = v.vec2(f"{body}.frame_a")
        weight = v.read(f"{body}.m")*v.vec2("planarWorld", ("g[1]","g[2]"))
        rod_force = force(f"{rod}.frame_b")
        central = force(f"bobLink.{link}") if j == 3 else np.zeros_like(weight)
        arrow(f"{label}Weight", point, weight, (222,51,48))
        arrow(f"{label}Rod", point, rod_force, (18,144,75))
        if j == 3:
            arrow(f"{label}BobSpring", point, central, (184,50,193))
        cut = subsystem_cut(top,v,[body])
        np.testing.assert_allclose(weight+rod_force+central, cut["planar_resultant_force"], atol=1e-11)
        terms[f"{label}Pendulum"] = energy(body, point[1]+length)
    for term, values in terms.items():
        put(f"energy.{term}_J", values)
    total = sum(terms.values())
    put("energy.total_J", total)
    print(name, "energy drift J", np.ptp(total), "release total J", total[0])

for name, color in arrows.items():
    vector = deepcopy(template)
    vector.find("ident").text = f"arrow.{name}"
    for field in ("r", "coordinates"):
        for char in vector.findall(f"{field}/cref"):
            char.text = char.text.replace("arrow.", f"arrow.{name}.")
    for item, value in zip(vector.findall("color/exp"), color):
        item.text = str(value)
    scene.getroot().append(vector)
scene.write(out/"ForceEnergyPlayback_visual.xml", encoding="utf-8", xml_declaration=True)

mat = loadmat(original, chars_as_strings=False)
names = ["".join(row).strip() for row in mat["name"].T]
def strings_by_column(strings):
    width = max(map(len, strings))
    return np.array(["".join(row) for row in zip(*(s.ljust(width) for s in strings))], dtype=f"U{len(strings)}")
desc = ["Existing native scene sample"]*len(names) + ["Derived display observable"]*len(plots)
new_rows = np.arange(len(mat["data_2"])+1, len(mat["data_2"])+1+len(plots), dtype=np.int32)
info = np.array([np.full_like(new_rows,2), new_rows, np.zeros_like(new_rows), np.full_like(new_rows,-1)])
path = out/"ForceEnergyPlayback_res.mat"
savemat(path, {"Aclass": np.array(["Atrajectory","1.1","","binTrans"], dtype="U11"),
              "name": strings_by_column(names+list(plots)), "description": strings_by_column(desc),
              "dataInfo": np.hstack((mat["dataInfo"],info)), "data_1": mat["data_1"],
              "data_2": np.vstack((mat["data_2"], *plots.values()))}, format="4")
with original.open("rb") as old, path.open("r+b") as new:
    new.write(old.read(71))
readback = TrajectoryView(path)
np.testing.assert_array_equal(playback.time, readback.time)
for name in names[1:]:
    np.testing.assert_array_equal(playback.read(name),readback.read(name))
for name, values in plots.items():
    np.testing.assert_array_equal(readback.read(name),values)
print(f"Preserved {len(names)} existing channels; added {len(arrows)} native vectors and {len(plots)} display channels.")
