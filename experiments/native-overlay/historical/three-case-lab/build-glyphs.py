"""Use native shaft/head shapes when the Qt Quick Vector glyph renders edge-on."""
from copy import deepcopy
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
from scipy.io import loadmat, savemat

out = Path(__file__).resolve().parent
source = out/"ForceEnergyPlayback_res.mat"
mat = loadmat(source, chars_as_strings=False)
names = ["".join(row).strip() for row in mat["name"].T]
samples = dict(zip(names, mat["data_2"][mat["dataInfo"][1]-1], strict=True))
scene = ET.parse(out/"ForceEnergyPlayback_visual.xml")
root = scene.getroot()
native = list(root)[:2]
assert [s.findtext("type") for s in native] == ["cylinder","cone"]
data = {}
for vector in root.findall("vector"):
    ident = vector.findtext("ident")
    point = np.stack([samples[x.text] for x in vector.findall("r/cref")])
    direction = np.stack([samples[x.text] for x in vector.findall("coordinates/cref")])
    length = np.linalg.norm(direction, axis=0)
    active = length > 1e-12
    axis = np.divide(direction, length, out=np.zeros_like(direction), where=active)
    axis[0,~active] = 1
    head = np.minimum(.06, .35*length)
    shaft = length-head
    end = point+axis*shaft
    for j, (base, pos, L, diameter) in enumerate(zip(native, (point,end), (shaft,head), (.017,.05))):
        glyph = deepcopy(base)
        glyph_id = f"{ident}.glyph{j}"
        glyph.find("ident").text = glyph_id
        color = [int(c.text) for c in vector.findall("color/exp")]
        for tag, values in {"r":[*pos,.10], "r_shape":[0,0,0], "lengthDir":[*axis,0],
                            "widthDir":[0,0,1], "length":[L], "width":[diameter*active],
                            "height":[diameter*active], "color":color, "specCoeff":[0]}.items():
            for k, (element,value) in enumerate(zip(glyph.find(tag),values,strict=True)):
                key = f"{glyph_id}.{tag}[{k+1}]"
                if np.isscalar(value):
                    element.tag,element.text = "exp",str(value)
                else:
                    element.tag,element.text = "cref",key
                    data[key] = value
        root.append(glyph)
    root.remove(vector)
    np.testing.assert_allclose(axis*length,direction,atol=1e-12)
    print(ident, "maximum arrow length m", np.max(length))

def columns(strings):
    width = max(map(len, strings))
    return np.array(["".join(r) for r in zip(*(s.ljust(width) for s in strings))],dtype=f"U{len(strings)}")
new_rows = np.arange(len(mat["data_2"])+1, len(mat["data_2"])+1+len(data), dtype=np.int32)
info = np.array([np.full_like(new_rows,2),new_rows,np.zeros_like(new_rows),np.full_like(new_rows,-1)])
dest = out/"ForceEnergyArrows_res.mat"
savemat(dest, {"Aclass":np.array(["Atrajectory","1.1","","binTrans"],dtype="U11"),
              "name":columns(names+list(data)),"description":columns(["Playback and display channel"]*(len(names)+len(data))),
              "dataInfo":np.hstack((mat["dataInfo"],info)),"data_1":mat["data_1"],
              "data_2":np.vstack((mat["data_2"],*data.values()))},format="4")
with source.open("rb") as old, dest.open("r+b") as new:
    new.write(old.read(71))
scene.write(out/"ForceEnergyArrows_visual.xml",encoding="utf-8",xml_declaration=True)
copy = loadmat(dest,chars_as_strings=False)
np.testing.assert_array_equal(copy["data_2"][:len(mat["data_2"])],mat["data_2"])
np.testing.assert_array_equal(copy["data_2"][len(mat["data_2"]):],list(data.values()))
