"""Scratch-only reuse of the native shaft/head glyph and MAT append operation."""
from copy import deepcopy
from xml.etree import ElementTree as ET
import numpy as np
from scipy.io import loadmat, savemat


class NativeOverlay:
    def __init__(self, result, scene, templates, view):
        self.result = result
        self.view = view
        self.scene = ET.parse(scene)
        self.templates = list(ET.parse(templates).getroot())[:2]
        assert [s.findtext("type") for s in self.templates] == ["cylinder", "cone"]
        for ref in self.scene.iter("cref"):
            view.read(ref.text)
        self.data = {}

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

    def write(self, prefix, reader):
        mat = loadmat(self.result, chars_as_strings=False)
        names = ["".join(row).strip() for row in mat["name"].T]
        added = self.data
        assert not set(names) & added.keys()
        def columns(strings):
            width = max(map(len, strings))
            return np.array(["".join(r) for r in zip(*(s.ljust(width) for s in strings))],dtype=f"U{len(strings)}")
        rows = np.arange(len(mat["data_2"])+1,len(mat["data_2"])+1+len(added),dtype=np.int32)
        info = np.array([np.full_like(rows,2),rows,np.zeros_like(rows),np.full_like(rows,-1)])
        target = prefix.with_name(prefix.name+"_res.mat")
        savemat(target, {"Aclass":np.array(["Atrajectory","1.1","","binTrans"],dtype="U11"),
                         "name":columns(names+list(added)),"description":columns(["Native or display sample"]*(len(names)+len(added))),
                         "dataInfo":np.hstack((mat["dataInfo"],info)),"data_1":mat["data_1"],
                         "data_2":np.vstack((mat["data_2"],*added.values()))},format="4")
        with self.result.open("rb") as native, target.open("r+b") as output:
            output.write(native.read(71))  # current OMC v4 Aclass header and NUL-padded signature
        self.scene.write(prefix.with_name(prefix.name+"_visual.xml"),encoding="utf-8",xml_declaration=True)
        output = reader(target)
        np.testing.assert_array_equal(output.time,self.view.time)
        for name in names[1:]:
            np.testing.assert_array_equal(output.read(name),self.view.read(name))
        for name, values in added.items():
            np.testing.assert_array_equal(output.read(name),values)
        print(prefix.name, len(names), "original channels exact;", len(added), "new channels exact")
