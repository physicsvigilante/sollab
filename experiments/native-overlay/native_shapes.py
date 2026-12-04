"""Native shaft/head/sphere glyphs appended to an OMC result pair; the single MAT writer of this folder.

Corrected from historical/consolidation/native_shapes.py (79 lines) for the two consequential review
findings: native variable descriptions (including OMC [unit|displayUnit] text) are now preserved, new
channels carry explicit descriptions, and every output pair gets a provenance sidecar with hashes.
"""
import hashlib
import json
from copy import deepcopy
from xml.etree import ElementTree as ET

import numpy as np
from scipy.io import loadmat, savemat

ARROW_TEMPLATE_IDS = ("planarWorld.gravityArrow.arrowLine", "planarWorld.gravityArrow.arrowHead")
_FIELD_UNITS = {"r": "m", "r_shape": "m", "lengthDir": "1", "widthDir": "1", "length": "m",
                "width": "m", "height": "m", "color": "1", "specCoeff": "1"}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def code_sha256(path):
    """Source hash independent of a Windows checkout's CRLF conversion (git stores LF)."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def mat_table(path):
    """Names, descriptions and arrays of an OMC v4 result, exactly as stored."""
    mat = loadmat(path, chars_as_strings=False)
    strings = lambda key: ["".join(row).rstrip() for row in mat[key].T]
    return mat, strings("name"), strings("description")


def write_mat(target, names, descriptions, data_info, data_1, data_2, header_source):
    """Write an OMC v4 'binTrans' result. Shared by the overlay and the playback assembler."""
    if len(names) != len(descriptions) or len(set(names)) != len(names):
        raise ValueError("Every channel needs a unique name and a description entry (native text may be empty)")
    def columns(strings):
        width = max(map(len, strings))
        return np.array(["".join(r) for r in zip(*(s.ljust(width) for s in strings))], dtype=f"U{len(strings)}")
    savemat(target, {"Aclass": np.array(["Atrajectory", "1.1", "", "binTrans"], dtype="U11"),
                     "name": columns(names), "description": columns(descriptions),
                     "dataInfo": data_info, "data_1": data_1, "data_2": data_2}, format="4")
    with header_source.open("rb") as native, target.open("r+b") as output:
        reference, written = native.read(71), output.read(71)
        # Same Aclass matrix header (type, rows, columns, name length); only the payload text may differ.
        if reference[:20] != written[:20] or reference[20:27] != written[20:27]:
            raise ValueError("Native Aclass header layout differs; refusing to patch the signature")
        output.seek(0)
        output.write(reference)  # the compiler's exact Aclass text, including its NUL padding


def pair_record(result, scene):
    """The result/scene association to capture when a native export or an assembly writes the pair."""
    return {"result": {"file": result.name, "sha256": sha256(result)},
            "scene": {"file": scene.name, "sha256": sha256(scene)}}


def verify_pairing(record_path, result, scene, case=None):
    """Check a result/scene pair against the association recorded when the pair was written.

    record_path is an export record whose cases[case]["pair"] holds pair_record(...) (simulate_inputs.py),
    or, with case=None, a provenance sidecar whose outputs were written together by this folder's code.
    Channel compatibility alone cannot show that two files came from the same build; this can.
    """
    record = json.loads(record_path.read_bytes())
    pair = record["outputs"] if case is None else record["cases"][case]["pair"]
    for role, path in (("result", result), ("scene", scene)):
        if pair[role]["file"] != path.name or pair[role]["sha256"] != sha256(path):
            raise ValueError(f"{path.name} is not the {role} recorded with this pair in {record_path.name}")
    return {"status": "verified_recorded_pair", "record": record_path.name, "record_sha256": sha256(record_path),
            "case": case, "result_sha256": pair["result"]["sha256"], "scene_sha256": pair["scene"]["sha256"]}


UNVERIFIED_PAIRING = {"status": "caller_supplied_unverified",
                      "note": "No recorded export association was checked; only channel compatibility is established."}


class NativeOverlay:
    def __init__(self, result, scene, templates, view, *, pairing=None):
        """pairing: None, or (record_path, case) for verify_pairing; checked before any augmentation."""
        self.result = result
        self.scene_path = scene
        self.template_path = templates
        self.view = view
        self.pairing = UNVERIFIED_PAIRING if pairing is None else verify_pairing(pairing[0], result, scene, pairing[1])
        self.scene = ET.parse(scene)
        found = {s.findtext("ident"): s for s in ET.parse(templates).getroot()}
        missing = [i for i in ARROW_TEMPLATE_IDS if i not in found]
        if missing:
            raise ValueError(f"Native arrow template shapes not found: {missing}")
        self.templates = [found[i] for i in ARROW_TEMPLATE_IDS]
        assert [s.findtext("type") for s in self.templates] == ["cylinder", "cone"]
        refs = [ref.text for ref in self.scene.iter("cref")]
        for ref in refs:
            view.read(ref)  # channel compatibility: every scene channel must exist in this result
        self.channel_compatibility = {"status": "all_scene_channels_present", "scene_channels": len(set(refs)),
                                      "note": "Names only; does not show that result and scene come from one export."}
        self.data = {}
        self.descriptions = {}

    def shape(self, base, ident, point, axis, size, color, z):
        glyph = deepcopy(base)
        glyph.find("ident").text = ident
        fields = {"r": [*point, z], "r_shape": [0, 0, 0], "lengthDir": [*axis, 0],
                  "widthDir": [0, 0, 1], "length": [size[0]], "width": [size[1]],
                  "height": [size[1]], "color": color, "specCoeff": [0]}
        for field, values in fields.items():
            for i, (element, value) in enumerate(zip(glyph.find(field), values, strict=True)):
                if np.isscalar(value):
                    element.tag, element.text = "exp", str(value)
                else:
                    assert value.shape == (self.view.n,) and np.all(np.isfinite(value))
                    key = f"{ident}.{field}[{i+1}]"
                    element.tag, element.text = "cref", key
                    self.data[key] = value
                    self.descriptions[key] = (f"Display only, not a physical quantity: overlay glyph {ident} "
                                              f"{field}[{i+1}] [{_FIELD_UNITS.get(field, '1')}]")
        self.scene.getroot().append(glyph)

    def arrow(self, ident, point, vector, scale, color, *, z=.12, valid=True):
        delta = vector * scale
        length = np.linalg.norm(delta, axis=0)
        active = np.broadcast_to(valid, length.shape) & (length > 1e-12)
        axis = np.divide(delta, length, out=np.zeros_like(delta), where=active)
        axis[0,~active] = 1
        shown = np.where(active, length, 0)
        head = np.minimum(.052, shown*.35)
        shaft = shown-head
        self.shape(self.templates[0], ident+".shaft", point, axis, (shaft,.013*active), color,z)
        self.shape(self.templates[1], ident+".head", point+axis*shaft, axis, (head,.042*active), color,z)
        np.testing.assert_allclose(axis*shown,np.where(active,delta,0), atol=1e-12)

    def dot(self, ident, point, diameter, color, *, z=.13, valid=True):
        sphere = deepcopy(self.templates[0])
        sphere.find("type").text = "sphere"
        size = diameter*np.broadcast_to(valid, (self.view.n,))
        self.shape(sphere, ident, point, [1,0], (size,size), color,z)

    def write(self, prefix, reader, *, code=(), extra_inputs=None):
        mat, names, descriptions = mat_table(self.result)
        added = self.data
        assert not set(names) & added.keys() and added.keys() == self.descriptions.keys()
        if not all(self.descriptions.values()):
            raise ValueError("Every added channel needs a non-empty description")
        rows = np.arange(len(mat["data_2"])+1,len(mat["data_2"])+1+len(added),dtype=np.int32)
        info = np.array([np.full_like(rows,2),rows,np.zeros_like(rows),np.full_like(rows,-1)])
        target = prefix.with_name(prefix.name+"_res.mat")
        scene_out = prefix.with_name(prefix.name+"_visual.xml")
        write_mat(target, names+list(added), descriptions+[self.descriptions[k] for k in added],
                  np.hstack((mat["dataInfo"],info)), mat["data_1"], np.vstack((mat["data_2"],*added.values())),
                  self.result)
        self.scene.write(scene_out,encoding="utf-8",xml_declaration=True)
        output = reader(target)
        np.testing.assert_array_equal(output.time,self.view.time)
        for name in names[1:]:
            np.testing.assert_array_equal(output.read(name),self.view.read(name))
        for name, values in added.items():
            np.testing.assert_array_equal(output.read(name),values)
        out_mat, out_names, out_desc = mat_table(target)
        if out_names[:len(names)] != names or out_desc[:len(names)] != descriptions:
            raise AssertionError("Native names or descriptions did not round-trip")
        if out_desc[len(names):] != [self.descriptions[k] for k in added]:
            raise AssertionError("New channel descriptions did not round-trip")
        np.testing.assert_array_equal(out_mat["dataInfo"][:, :mat["dataInfo"].shape[1]], mat["dataInfo"])
        np.testing.assert_array_equal(out_mat["data_1"], mat["data_1"])
        inputs = {"result": self.result, "scene": self.scene_path, "template": self.template_path, **(extra_inputs or {})}
        record = write_provenance(prefix, inputs, {"result": target, "scene": scene_out}, code,
                                  {k: self.descriptions[k] for k in added},
                                  {"channel_compatibility": self.channel_compatibility, "input_pairing": self.pairing})
        print(prefix.name, len(names), "native channels and descriptions exact;", len(added), "new channels exact")
        return record


def write_provenance(prefix, inputs, outputs, code, added, pairing=None):
    """Sidecar <prefix>_provenance.json: file names and SHA-256 only (no machine paths).

    The outputs are written together by this code, so the sidecar is also their pair record.
    pairing reports channel compatibility and the input pairing status separately.
    """
    record = {"inputs": {role: {"file": p.name, "sha256": sha256(p)} for role, p in inputs.items()},
              "outputs": {role: {"file": p.name, "sha256": sha256(p)} for role, p in outputs.items()},
              "code": {p.name: code_sha256(p) for p in code},
              "added_channels": added,
              "pairing": pairing or {}}
    path = prefix.with_name(prefix.name+"_provenance.json")
    path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return record


def verify_provenance(sidecar, files, *, complete=True):
    """Refuse when any named input, output or code file no longer matches its recorded hash.

    With complete=True (the default) every recorded file must also be supplied, so an empty or
    partial list cannot pass as verification of the whole record.
    """
    record = json.loads(sidecar.read_bytes())
    data = {v["file"]: v["sha256"] for group in ("inputs", "outputs") for v in record[group].values()}
    for path in files:
        if path.name not in data and path.name not in record["code"]:
            raise ValueError(f"{path.name} is not recorded in {sidecar.name}")
        actual = sha256(path) if path.name in data else code_sha256(path)
        if actual != data.get(path.name, record["code"].get(path.name)):
            raise ValueError(f"Provenance mismatch for {path.name}: file differs from {sidecar.name}")
    missing = (set(data) | set(record["code"])) - {path.name for path in files}
    if complete and missing:
        raise ValueError(f"Recorded files not supplied for verification: {sorted(missing)}")
    return record
