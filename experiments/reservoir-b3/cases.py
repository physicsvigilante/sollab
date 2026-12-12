"""Run and independently check native double-precision result samples, retaining event rows."""

import json
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy.io import loadmat

from build_b3 import env, here, repo, sources

sys.path.insert(0, str(repo / "tools"))
from native_toolchain import require_effective_overrides, require_overrides_applied

assert __debug__ and len(sys.argv) in (3, 4) and all(x.isalnum() for x in sys.argv[1:3])
w = here / "results" / sys.argv[1]
out = w / sys.argv[2]
out.mkdir()

assert json.loads((w / "sources.json").read_text()) == sources()
metrics = {}


def run(name, tag, end, step, refuse="", **params):
    xml = ET.parse(w / (name + "_init.xml"))
    xml.find("DefaultExperiment").attrib.update(
        outputFormat="mat",
        stopTime=str(end),
        stepSize=str(step),
        tolerance=sys.argv[3] if len(sys.argv) == 4 else "1e-10",
    )
    init = out / (tag + ".xml")
    xml.write(init, encoding="utf-8", xml_declaration=True)
    mat = out / (tag + ".mat")
    cmd = [w / (name + ".exe"), "-f=" + str(init), "-r=" + str(mat)]
    if params:
        cmd.append("-override=" + ",".join(f"{k}={v}" for k, v in params.items()))
    r = subprocess.run(
        cmd,
        check=False,
        cwd=w,
        env=env(w),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=60,
    )
    (out / (tag + ".log")).write_text(r.stdout)
    require_overrides_applied(r.stdout)
    if refuse:
        assert r.returncode and refuse in r.stdout, (tag, r.stdout[-600:])
        metrics[tag] = {"refused": refuse}
        return
    assert not r.returncode and "violating min constraint" not in r.stdout, (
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


def err(x):
    return float(np.max(np.abs(x)))


for j, f in enumerate([0, 0.25, 0.85, 0.99999]):
    for k, D in enumerate([0.12, 0.2 - 1e-8, 0.2, 0.2 + 1e-8, 0.32]):
        t, y, m = run("Sweep", f"s{j}{k}", 1, 0.001, fraction=f, demand=D)
        h, d, n = map(y, ["level", "draft", "deficit"])
        assert (
            err(h - f * d - 0.32 * t) < 1e-14 and err(d + n - D) < 1e-14 and min(n) >= 0
        )
        for z in [y("zMin"), y("zMax")]:
            assert (
                min(z) >= 0
                and err(z * n) < 1e-14
                and err(np.clip(h - z, 0, 0.2) - d) < 1e-14
            )
        assert (
            err(y("zMax") - y("zMin") - (np.maximum(h - 0.2, 0) if D == 0.2 else 0))
            < 1e-14
        )
        m.update(finalRange=[y("zMin")[-1], y("zMax")[-1]], finalHead=h[-1])
for j, D in enumerate([0.12, 0.2, 0.32]):
    f = 0.99999
    t, y, m = run("Sweep", "tight" + str(j), 1e-5, 1e-8, fraction=f, demand=D)
    h, d, n = map(y, ["level", "draft", "deficit"])
    grounded = (n > 0) & (d < 0.2) & (d > 0)
    assert grounded.sum() > 300 and err(h - f * d - 0.32 * t) < 1e-15
    assert err(d + n - D) < 1e-14 and min(n) >= 0
    for z in [y("zMin"), y("zMax")]:
        assert (
            min(z) >= 0
            and err(z * n) < 1e-14
            and err(np.clip(h - z, 0, 0.2) - d) < 1e-14
        )
    m.update(partialBedRows=int(grounded.sum()))
for j, p in enumerate([{"fraction": 1}, {"fraction": -0.1}, {"H": 0}, {"demand": 0}]):
    run(
        "Sweep",
        f"bad{j}",
        1,
        0.01,
        "Downward load" if j == 3 else "Invalid vertical section",
        **p,
    )

# External and internally transferred loads, including exact threshold dwells.
for dose, B in [(v, 0.01) for v in [0.9, 0.6, 0.7, 0.8, 1.15]] + [
    (0.9, 0.012),
    (1.35, 0.012),
]:
    tag = "b" + str(dose) + ("wide" if B > 0.01 else "")
    t, y, m = run("Ballast", tag, 160, 0.05, dose=dose, footprint=B)
    load = dose * np.clip(np.minimum(t, 140 - t) / 60, 0, 1)
    assert err(y("added") - load) < 1e-7
    for a, b, limit in [
        ("outside", 0, 4.8 * B / (0.04 - B) - 0.8),
        ("inside", 1, 140 * B - 0.8),
    ]:
        h, z, n = [y(a + "." + i) for i in ["level", "z", "support"]]
        # total weight per unit tank area or bed-limited water volume
        ref = np.minimum(
            (5.6 + (1 - b) * load) / 40, (4.8 - b * load) / (40 - 1000 * B)
        )
        assert (
            err(h - ref) < 1e-8
            and err(n - 9.80665 * (5.6 + (1 - b) * load - 40 * h)) < 1e-6
        )
        assert err(z * n) < 1e-12 and err(y(a + ".residual")) < 1e-13
        flag = y(a + ".bedLoaded")
        assert np.all(((flag == 1) == (n > 0)) | (np.abs(y(a + ".margin")) < 1e-9))
        use = t[n > 1e-6]
        if dose > limit + 1e-10:
            assert (
                abs(use[0] - 60 * limit / dose) < 0.051
                and abs(use[-1] - 140 + 60 * limit / dose) < 0.051
            )
        else:
            assert not len(use)
        m[a] = {
            "peak": h.max(),
            "hold": h[np.searchsorted(t, 70)],
            "reaction": n.max(),
            "loaded": [use[0], use[-1]] if len(use) else [],
        }


# Integrate the ideal head law on each side of grounding.
for j, (a, c) in enumerate([(2e-5, 0.06), (3e-5, 0.03)]):
    t, y, m = run("Drain", "d" + str(j), 320, 0.05, orifice=a, cutoff=c)
    h = y("floatBody.level")
    C = a * np.sqrt(2 * 9.80665)
    t1 = 2 * 0.04 * (np.sqrt(0.24) - np.sqrt(0.12)) / C
    t2 = t1 + 2 * 0.03 * (np.sqrt(0.12) - np.sqrt(c)) / (C)
    t3 = t2 + (0.12 - c) * 0.03 / 0.00004
    ref = np.where(
        t < t1,
        (np.sqrt(0.24) - C * t / 0.08) ** 2,
        np.where(
            t < t2,
            (np.sqrt(0.12) - C * (t - t1) / 0.06) ** 2,
            np.where(t < t3, c + (t - t2) * 0.00004 / 0.03, 0.12 + (t - t3) * 0.001),
        ),
    )
    m.update(
        ground=t1,
        turn=t2,
        release=t3,
        turnNative=t[y("filling") > 0][0],
        error=err(h - ref),
    )
    edges = t[1:][np.diff(y("floatBody.bedLoaded")) != 0]
    m["switches"] = edges.tolist()

    assert len(edges) == 2 and err(edges - [t1, t3]) < 0.001
    assert m["error"] < 2e-6 and abs(m["turnNative"] - t2) < 0.001
    assert err(y("floatBody.support") - 98.0665 * np.maximum(0.12 - ref, 0)) < 0.0002

# Independently invert the volume integral by bisection, without using a draft formula.
for j, f in enumerate([0, 0.25, 0.65, 0.99999]):
    t, y, m = run("Section", "section" + str(j), 1, 0.0005, fraction=f)
    for key, u in [("wet", 0.12), ("total", 0.18)]:
        lo, hi = np.zeros_like(t), np.ones_like(t)
        for _ in range(60):
            h = (lo + hi) / 2
            volume = h - f * np.clip(h - y("z"), 0, 0.2)
            lo, hi = np.where(volume < u, h, lo), np.where(volume < u, hi, h)
        m[key] = err(y(key) - np.clip(h - y("z"), 0, 0.2))
        assert m[key] < 1e-10
    assert min(y("total") - y("wet")) >= 0

run("Section", "negativeZ", 1, 0.01, "Invalid vertical section", startZ=-0.01)
run("Section", "negativeVolume", 1, 0.01, "Invalid vertical section", base=-0.01)
run("Ballast", "overload", 1, 0.01, "Stay below full immersion", dose=1.3)
run("Drain", "dry", 1, 0.01, "Invalid drain", cutoff=0)
(out / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False))
print(
    len(metrics),
    "cases passed",
    sum(m.get("rows", 0) for m in metrics.values()),
    "rows",
)
