import base64
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from build_b5 import sources

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[2] / "viewer-b5/live-pilot"))
import mcp_client as c


def call(op, **kw):
    return c.mcp_call("viewer_" + op, kw, port=18970)[0]


s = call("status")
assert (
    s["connectedClients"] == 1
    and Path(s["libraryRoots"]["Sollab"]) == here.parents[1] / "Sollab"
)
out = here / "results" / sys.argv[1] / "browser"
assert sys.argv[1].isalnum() and sources() == json.loads(
    (out.parent / "sources.json").read_text()
)
out.mkdir()


def see(name, params, end, step, when, channels, folder, tag, load=True):
    if load:
        r = call(
            "load",
            className=name,
            overrides=params,
            stopTime=end,
            stepSize=step,
            tolerance=1e-12,
        )
        call("camera", frame="stationary", view="side", zoom=1.5)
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
        here / "results" / folder / "tight" / (tag + ".mat"), chars_as_strings=False
    )
    names = ["".join(i).strip() for i in d["name"].T]
    errors = {}
    for key in channels:
        k, j = d["dataInfo"][:2, names.index(key)]
        assert k in (1, 2)
        ref = (
            np.interp(when, d["data_2"][0], np.sign(j) * d["data_2"][abs(j) - 1])
            if k == 2
            else np.full(len(when), np.sign(j) * d["data_1"][abs(j) - 1, 0])
        )
        errors[key] = max(
            abs(ref - [v["value"] for v in q["results"][key]["atTimesList"]])
        )
        assert errors[key] < 1e-5, errors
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


for i, g in enumerate([5, 50]):
    see(
        "Sollab.Examples.Wash",
        {"G": g},
        150,
        0.05,
        [0, 70, 100, 150],
        ["ice[1]", "ice[2]", "ice[3]", "dT", "carry", "screened.T", "slurry.T"],
        sys.argv[1],
        "w" + str(i),
        i == 0,
    )
