import base64
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from build_b3 import sources

assert __debug__ and len(sys.argv) == 2 and sys.argv[1].isalnum()
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[2] / "live-pilot"))
import mcp_client as c


def call(op, **kw):
    return c.mcp_call("viewer_" + op, kw, port=18970)[0]


s = call("status")
assert (
    s["connectedClients"] == 1
    and Path(s["libraryRoots"]["Sollab"]) == here.parents[1] / "Sollab"
)
out = here / "results" / sys.argv[1] / "browser"
assert sources() == json.loads((out.parent / "sources.json").read_text())
out.mkdir()


def see(name, params, end, step, when, channels, tag, load=True):
    if load:
        r = call(
            "load",
            className=name,
            overrides=params,
            stopTime=end,
            stepSize=step,
            tolerance=1e-11,
        )
        call("camera", frame="stationary", view="side", zoom=1.4)
    else:
        r = call("set_params", variables=params)
        assert r["browserAck"]["incremental"]
    assert (
        r["verifiedOverrides"] == params
        and r["precision"] == "float64"
        and not r["browserAck"]["incompleteScene"]
        and not r["terminatedEarly"]
    )
    q = call("query", variables=channels, times=when)
    assert q["runId"] == r["runId"] == r["browserAck"]["runId"]
    d = loadmat(
        here / "results" / sys.argv[1] / "tight" / (tag + ".mat"),
        chars_as_strings=False,
    )
    names = ["".join(i).strip() for i in d["name"].T]
    errors = {}
    for key in channels:
        k, j = d["dataInfo"][:2, names.index(key)]
        assert k == 2
        ref = np.interp(when, d["data_2"][0], np.sign(j) * d["data_2"][abs(j) - 1])
        errors[key] = max(
            abs(ref - [v["value"] for v in q["results"][key]["atTimesList"]])
        )
        assert errors[key] < 1e-8, errors
    for t in when:
        call("control", play=False, time=t)
        time.sleep(0.4)
        shot = c.mcp_call_raw("viewer_snapshot", {}, port=18970)[0]
        img = next(item for item in shot["content"] if item["type"] == "image")
        (out / f"{tag}_{t}.png").write_bytes(base64.b64decode(img["data"]))
    (out / (tag + ".json")).write_text(
        json.dumps({"query": q, "errors": errors}, indent=2)
    )
    print(tag, errors, flush=True)


for dose in [0.9, 0.7]:
    see(
        "Sollab.Examples.Reservoir.Ballast",
        {"dose": dose, "footprint": 0.01},
        160,
        0.05,
        [0, 70, 140],
        [
            "inside.level",
            "outside.level",
            "inside.support",
            "outside.support",
            "inside.z",
            "outside.z",
        ],
        "b" + str(dose),
        dose == 0.9,
    )
see(
    "Sollab.Examples.Reservoir.Drain",
    {"orifice": 0.00002, "cutoff": 0.06},
    320,
    0.05,
    [0, 198, 270],
    ["floatBody.level", "floatBody.z", "floatBody.support"],
    "d0",
)
