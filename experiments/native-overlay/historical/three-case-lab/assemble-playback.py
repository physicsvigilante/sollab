"""Assemble three native visual export pairs into one OMEdit playback, without simulating."""
from copy import deepcopy
from pathlib import Path
import sys
from xml.etree import ElementTree as ET

import numpy as np
from scipy.io import savemat

out = Path(__file__).resolve().parent
sys.path.insert(0, str(out.parent / "sollab-viewer/sollab-query-core/experiments/native-query-core"))
from native_query_core import TrajectoryView

cases = ("CompareOne", "CompareTwo", "CompareThree")
views = [TrajectoryView(out / f"{case}_res.mat") for case in cases]
scenes = [{s.findtext("ident"): s for s in ET.parse(out / f"{case}_visual.xml").getroot()} for case in cases]
rows = [np.r_[np.diff(v.time) > 0, True] for v in views]
local = [v.time[r] for v, r in zip(views, rows)]
for grid in local:
    assert grid[0] == 0 and grid[-1] == 10
timeline = [grid + 10*j for j, grid in enumerate(local)]
for grid in timeline[:-1]:
    grid[-1] -= 1e-7  # hold both sides of each editorial cut, with a monotone clock
channels = {"time": np.concatenate(timeline), "caseNumber": np.repeat([1,2,3], [len(x) for x in local]),
            "caseLocalTime": np.concatenate(local)}
assert np.all(np.diff(channels["time"]) > 0)
for name in ("rail.s", "hinge.phi", "hinge2.phi"):
    channels[name] = np.concatenate([v.read(name)[r] if v.has(name) else np.zeros(np.sum(r))
                                    for v, r in zip(views, rows)])

root = ET.Element("visualization")
for ident in dict.fromkeys(k for scene in scenes for k in scene):
    sources = [s.get(ident) for s in scenes]
    shape = deepcopy(next(s for s in sources if s is not None))
    root.append(shape)
    for field in shape:
        if not len(field):
            continue
        for j, element in enumerate(field):
            pieces = []
            for src, v, r in zip(sources, views, rows):
                native = src.find(field.tag)[j] if src is not None else element
                if src is None:
                    # Geometry absent in this case is collapsed at the world origin.
                    value = float(j in (0,4,8)) if field.tag == "T" else (
                        float(j == 0) if field.tag == "lengthDir" else
                        float(j == 1) if field.tag == "widthDir" else 0.0)
                elif native.tag == "exp":
                    value = float(native.text)
                else:
                    assert native.tag == "cref"
                    all_rows = v.read(native.text)
                    assert np.allclose(np.diff(all_rows)[np.diff(v.time) == 0], 0, atol=1e-10)
                    value = all_rows[r]
                pieces.append(np.broadcast_to(value, (int(r.sum()),)))
            values = np.concatenate(pieces)
            if np.all(values == values[0]):
                element.tag, element.text = "exp", str(values[0])
            else:
                key = f"scene.{ident}.{field.tag}[{j+1}]"
                element.tag, element.text = "cref", key
                channels[key] = values

# One, two, or three blue bars at a fixed world position label the active case.
for j in range(3):
    shape = ET.SubElement(root, "shape")
    fields = {"ident": f"caseMarker{j+1}", "type": "box", "T": [1,0,0,0,1,0,0,0,1],
              "r": [.3+.075*j,.3,.06], "r_shape": [0,0,0], "lengthDir": [0,1,0],
              "widthDir": [1,0,0], "length": [.11], "width": [.032], "height": [.035],
              "extra": [0], "color": [45,120,235], "specCoeff": [0]}
    for tag, value in fields.items():
        field = ET.SubElement(shape, tag)
        if isinstance(value, str):
            field.text = value
        elif tag in {"length","width","height"} and j > 0:
            key = f"scene.caseMarker{j+1}.{tag}"
            ET.SubElement(field, "cref").text = key
            channels[key] = value[0]*(channels["caseNumber"] > j)
        else:
            for x in value:
                ET.SubElement(field, "exp").text = str(x)

names = list(channels)
def char_columns(strings):
    return np.array(["".join(row) for row in zip(*(s.ljust(max(map(len, strings))) for s in strings))], dtype=f"U{len(strings)}")

count = len(names)
info = np.array([[0]+[2]*(count-1), range(1,count+1), [0]*count, [-1]*count], dtype=np.int32)
path = out / "ThreeCasePlayback_res.mat"
savemat(path, {"Aclass": np.array(["Atrajectory","1.1","","binTrans"], dtype="U11"),
              "name": char_columns(names), "description": char_columns(["Playback sample"]*count),
              "dataInfo": info, "data_1": np.array([[0.,30.]]),
              "data_2": np.vstack(list(channels.values()))}, format="4")
# Keep the compiler's exact Atrajectory signature, including NUL padding.
with (out / "CompareOne_res.mat").open("rb") as native, path.open("r+b") as combined:
    combined.write(native.read(71))
ET.indent(root)
ET.ElementTree(root).write(out / "ThreeCasePlayback_visual.xml", encoding="utf-8", xml_declaration=True)
check = TrajectoryView(path)
for key, values in channels.items():
    np.testing.assert_array_equal(check.time if key == "time" else check.read(key), values)
for j, (case, v, r) in enumerate(zip(cases, views, rows)):
    active = check.read("caseNumber") == j+1
    np.testing.assert_array_equal(check.read("caseLocalTime")[active], v.time[r])
    for key in ("rail.s","hinge.phi","hinge2.phi"):
        if v.has(key):
            np.testing.assert_array_equal(check.read(key)[active], v.read(key)[r])
    print(case, int(active.sum()), "source sample times", v.time[r][[0,-1]],
          "playback times", [f"{x:.7f}" for x in check.time[active][[0,-1]]])
print(f"{len(root)} native scene shapes including markers, {count} playback channels, all round-trip exact.")
