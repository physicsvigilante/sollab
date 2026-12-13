"""Run and independently check native double-precision result samples, retaining event rows."""

import json
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy.io import loadmat

from buildrig import env, here, repo, sources

sys.path.insert(0, str(repo / "tools"))
from native_toolchain import require_effective_overrides, require_overrides_applied

assert __debug__ and len(sys.argv) in (3, 4) and all(x.isalnum() for x in sys.argv[1:3])
build_dir = here / "results" / sys.argv[1]
out = build_dir / sys.argv[2]
out.mkdir()

assert json.loads((build_dir / "sources.json").read_text()) == sources()
metrics = {}


def run(name, tag, end, step, refuse="", **params):
    xml = ET.parse(build_dir / (name + "_init.xml"))
    xml.find("DefaultExperiment").attrib.update(
        outputFormat="mat",
        stopTime=str(end),
        stepSize=str(step),
        tolerance=sys.argv[3] if len(sys.argv) == 4 else "1e-10",
    )
    init = out / (tag + ".xml")
    xml.write(init, encoding="utf-8", xml_declaration=True)
    mat = out / (tag + ".mat")
    cmd = [build_dir / (name + ".exe"), "-s=dassl", "-f=" + str(init), "-r=" + str(mat)]
    if params:
        cmd.append("-override=" + ",".join(f"{k}={v}" for k, v in params.items()))
    r = subprocess.run(
        cmd,
        check=False,
        cwd=build_dir,
        env=env(build_dir),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=60,
    )
    (out / (tag + ".log")).write_text(r.stdout)
    require_overrides_applied(r.stdout)
    fatal = any(
        "LOG_ASSERT" in line and "| error" in line for line in r.stdout.splitlines()
    )
    if refuse:
        assert fatal and refuse in r.stdout and "simulation finished successfully" not in r.stdout, (tag, r.stdout[-600:])
        metrics[tag] = {"refused": refuse}
        return
    assert (
        not r.returncode and not fatal and "violating min constraint" not in r.stdout
    ), (
        tag,
        r.stdout[-600:],
    )
    require_effective_overrides(mat, params)
    data = loadmat(mat, chars_as_strings=False)
    names = ["".join(row).strip() for row in data["name"].T]
    t = data["data_2"][0]
    assert (
        t.dtype.itemsize == 8
        and np.all(np.diff(t) >= 0)
        and t[0] == 0
        and abs(t[-1] - end) < 1e-9
    )
    assert np.isfinite(data["data_2"]).all()

    def y(key):
        table, i = data["dataInfo"][:2, names.index(key)]
        return (
            np.sign(i) * data["data_" + str(table)][abs(i) - 1]
            if table == 2
            else np.full_like(t, np.sign(i) * data["data_1"][abs(i) - 1, 0])
        )

    metrics[tag] = {"rows": len(t)}
    return t, y, metrics[tag]
