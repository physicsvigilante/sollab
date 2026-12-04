"""Assemble three native visual export pairs into one OMEdit playback, without simulating.

Corrected copy of historical/three-case-lab/assemble-playback.py. The data logic is unchanged. Changes:
  - explicit input and output directories (no sibling-folder assumptions);
  - writes through native_shapes.write_mat (the folder's single MAT writer);
  - native channels keep their native descriptions; derived and display channels say so, with units;
  - a provenance sidecar records input, output and code hashes.

Usage: python assemble_playback.py <inputs_dir> <out_dir> <query_core_dir>
"""
from copy import deepcopy
from pathlib import Path
import sys
from xml.etree import ElementTree as ET

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from native_shapes import UNVERIFIED_PAIRING, _FIELD_UNITS, mat_table, verify_pairing, write_mat, write_provenance  # noqa: E402

CASES = ("CompareOne", "CompareTwo", "CompareThree")
NATIVE = ("rail.s", "hinge.phi", "hinge2.phi")
UNITS = {**_FIELD_UNITS, "T": "1", "extra": "1"}


def assemble(inputs, out, TrajectoryView, code=(), pairing_record=None):
    """pairing_record: the export record of simulate_inputs.py; each input pair is checked against it."""
    pairing = {case: UNVERIFIED_PAIRING if pairing_record is None else
               verify_pairing(pairing_record, inputs / f"{case}_res.mat", inputs / f"{case}_visual.xml", case)
               for case in CASES}
    views = [TrajectoryView(inputs / f"{case}_res.mat") for case in CASES]
    native_desc = [dict(zip(*mat_table(inputs / f"{case}_res.mat")[1:])) for case in CASES]
    scenes = [{s.findtext("ident"): s for s in ET.parse(inputs / f"{case}_visual.xml").getroot()} for case in CASES]
    rows = [np.r_[np.diff(v.time) > 0, True] for v in views]
    local = [v.time[r] for v, r in zip(views, rows)]
    for grid in local:
        assert grid[0] == 0 and grid[-1] == 10
    timeline = [grid + 10*j for j, grid in enumerate(local)]
    for grid in timeline[:-1]:
        grid[-1] -= 1e-7  # hold both sides of each editorial cut, with a monotone clock
    channels = {"time": np.concatenate(timeline), "caseNumber": np.repeat([1,2,3], [len(x) for x in local]),
                "caseLocalTime": np.concatenate(local)}
    describe = {
        "time": "Derived playback clock, not native time: case k local time + 10*(k-1) s; the last sample of "
                "cases 1-2 is moved 1e-7 s earlier [s]",
        "caseNumber": "Derived playback case index (1, 2, 3) [1]",
        "caseLocalTime": f"Native simulation time within the active case ({native_desc[0]['time'] or 'native time'})",
    }
    assert np.all(np.diff(channels["time"]) > 0)
    for name in NATIVE:
        channels[name] = np.concatenate([v.read(name)[r] if v.has(name) else np.zeros(np.sum(r))
                                        for v, r in zip(views, rows)])
        present = [j+1 for j, v in enumerate(views) if v.has(name)]
        absent = [j+1 for j, v in enumerate(views) if not v.has(name)]
        texts = {native_desc[j-1][name] for j in present}
        if len(texts) != 1:
            raise ValueError(f"Native description of {name} differs between cases: {texts}")
        text = texts.pop() or "native variable (no description in the source result)"
        describe[name] = text + (f"; zero-filled where the variable does not exist (cases {absent})" if absent else "")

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
                    missing = [k+1 for k, s in enumerate(sources) if s is None]
                    describe[key] = (f"Display only: native scene shape {ident} {field.tag}[{j+1}] stitched across cases"
                                     + (f", collapsed at the world origin in cases {missing}" if missing else "")
                                     + f" [{UNITS.get(field.tag, '1')}]")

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
                describe[key] = f"Display only: case-marker box {j+1} {tag}, nonzero from case {j+1} on [m]"
            else:
                for x in value:
                    ET.SubElement(field, "exp").text = str(x)

    names = list(channels)
    count = len(names)
    info = np.array([[0]+[2]*(count-1), range(1,count+1), [0]*count, [-1]*count], dtype=np.int32)
    path = out / "ThreeCasePlayback_res.mat"
    scene_path = out / "ThreeCasePlayback_visual.xml"
    if path.exists() or scene_path.exists():
        raise FileExistsError(f"Output pair already exists in {out}")
    write_mat(path, names, [describe[n] for n in names], info, np.array([[0.,30.]]),
              np.vstack(list(channels.values())), inputs / "CompareOne_res.mat")
    ET.indent(root)
    ET.ElementTree(root).write(scene_path, encoding="utf-8", xml_declaration=True)
    check = TrajectoryView(path)
    for key, values in channels.items():
        np.testing.assert_array_equal(check.time if key == "time" else check.read(key), values)
    for j, (case, v, r) in enumerate(zip(CASES, views, rows)):
        active = check.read("caseNumber") == j+1
        np.testing.assert_array_equal(check.read("caseLocalTime")[active], v.time[r])
        for key in NATIVE:
            if v.has(key):
                np.testing.assert_array_equal(check.read(key)[active], v.read(key)[r])
    if mat_table(path)[2] != [describe[n] for n in names]:
        raise AssertionError("Playback descriptions did not round-trip")
    inputs_map = {f"{c}_{kind}": inputs / f"{c}{suffix}" for c in CASES
                  for kind, suffix in (("result", "_res.mat"), ("scene", "_visual.xml"))}
    write_provenance(out / "ThreeCasePlayback", inputs_map, {"result": path, "scene": scene_path},
                     [Path(__file__).resolve(), *code], {n: describe[n] for n in names if n not in NATIVE},
                     {"channel_compatibility": {"status": "every native scene cref read from its own case result"},
                      "input_pairing": pairing})
    print(f"{len(root)} native scene shapes including markers, {count} playback channels and descriptions, round-trip exact.")
    return path, scene_path


if __name__ == "__main__":
    from examples import load_query_core
    nqc = load_query_core(Path(sys.argv[3]))
    inputs = Path(sys.argv[1]).resolve()
    assemble(inputs, Path(sys.argv[2]).resolve(), nqc.TrajectoryView, [HERE / "native_shapes.py"],
             inputs / "inputs-provenance.json")
