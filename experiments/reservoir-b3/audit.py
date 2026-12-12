"""Pressure, energy and transition review. Run python -B audit.py BUILD UNIQUE_NAME."""

import json
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.io import loadmat

from build_b3 import sources

here = Path(__file__).resolve().parent
repo = here.parents[1]
sys.path.insert(0, str(repo / "tools"))
from native_toolchain import (
    environment,
    require_effective_overrides,
    require_overrides_applied,
)

assert __debug__ and len(sys.argv) == 3 and all(x.isalnum() for x in sys.argv[1:])
build = here / "results" / sys.argv[1]
r = build / sys.argv[2]
r.mkdir()

for aux in build.glob("*.bin"):
    shutil.copyfile(aux, r / aux.name)
e = environment()
e.update(
    {k: str(r) for k in ["TMP", "TEMP", "TMPDIR", "APPDATA", "LOCALAPPDATA", "HOME"]}
)
results = {}
hashes = json.loads((build / "sources.json").read_text())
assert hashes == sources()


def save():
    (r / "summary.json").write_text(json.dumps(results, indent=2))


def run(cls, tag, end, step, bad="", **kw):
    exe = build / (cls + ".exe")
    x = ET.parse(build / (cls + "_init.xml"))
    x.find("DefaultExperiment").attrib.update(
        outputFormat="mat", stopTime=str(end), stepSize=str(step), tolerance="1e-11"
    )
    init = r / (tag + ".xml")
    x.write(init)
    mat = r / (tag + ".mat")
    args = [
        exe,
        "-f=" + str(init),
        "-r=" + str(mat),
        "-override=" + ",".join(str(k) + "=" + str(v) for k, v in kw.items()),
    ]
    proc = subprocess.run(
        args,
        check=False,
        cwd=r,
        env=e,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=30,
    )
    (r / (tag + ".log")).write_text(proc.stdout)
    require_overrides_applied(proc.stdout)
    if bad:
        assert proc.returncode and bad in proc.stdout, (tag, proc.stdout)
        results[tag] = {"refused": bad}
        save()
        return
    assert not proc.returncode, (tag, proc.stdout)
    require_effective_overrides(mat, kw)
    data = loadmat(mat, chars_as_strings=False)
    tables = {
        "".join(s).strip(): v[:2] for s, v in zip(data["name"].T, data["dataInfo"].T)
    }
    time = data["data_2"][0]
    assert (
        np.isfinite(data["data_2"]).all()
        and np.all(np.diff(time) >= 0)
        and abs(time[-1] - end) < 1e-10
    )

    def y(key):
        table, index = tables[key]
        a = data["data_" + str(table)][abs(index) - 1] * np.sign(index)
        return a if table == 2 else np.full_like(time, a[0])

    m = results[tag] = {"rows": len(time)}
    print(tag, flush=True)
    return time, y, m


def check(m, key, x, tol=1e-10):
    err = float(np.max(np.abs(x)))
    m[key] = err
    assert err < tol, (key, err)


def pressure(h, z, H):
    return np.maximum(h - z, 0) - np.maximum(h - z - H, 0)


for i, (B, dose) in enumerate(
    [
        (0.006, 0.333),
        (0.011, 1.24),
        (0.015, 2.11),
        (0.01, 0.6),
        (0.01, 0.8),
        (0.03, 4.7),
    ]
):
    g = 10.0
    T = 37.5
    t, y, m = run(
        "Ballast",
        "payload" + str(i),
        110,
        0.0275,
        footprint=B,
        dose=dose,
        duration=T,
        **{"system.g": g},
    )
    load = dose * np.clip(np.minimum(t, 2 * T + 20 - t) / T, 0, 1)
    for a, k in [("inside.", 1), ("outside.", 0)]:
        h, z, N = y(a + "level"), y(a + "z"), y(a + "support")
        check(
            m,
            a + "pressure_N",
            1000 * g * B * pressure(h, z, 0.2) + N - (0.8 + load) * g,
            1e-7,
        )
        check(
            m,
            a + "volume_m3",
            0.04 * h - B * pressure(h, z, 0.2) - (0.0048 - k * load / 1000),
        )
        check(m, a + "complementarity", N * z)
        edge = t[1:][np.diff(y(a + "bedLoaded")) != 0]
        m[a + "switches"] = edge.tolist()
        # Water mass outside the grounded footprint plus body mass equals total inventory
        l = (5.6 * B / 0.04 - 0.8) / (1 - (1 - k) * B / 0.04)
        if 0 < l < dose - 1e-10:
            assert len(edge) == 2
            check(
                m, a + "time_s", edge - [T * l / dose, 2 * T + 20 - T * l / dose], 1e-6
            )
        if abs(l - dose) < 1e-10:
            check(m, a + "touch", z[(t > T) & (t < T + 20)], 1e-9)
        assert min(N) >= -1e-12 and min(z) >= -1e-12
    save()

for i, (fraction, H, stop) in enumerate(
    [(0.003, 0.18, 1), (0.327, 0.13, 1), (0.999999, 0.2, 1.2e-6)]
):
    for j, factor in enumerate([0.999999999, 1, 1.000000001]):
        D = H * factor
        t, y, m = run(
            "Sweep",
            f"neutral{i}{j}",
            stop,
            stop / 2000,
            fraction=fraction,
            H=H,
            demand=D,
        )
        h, N = y("level"), y("deficit")
        a, b = y("zMin"), y("zMax")
        for k, z in enumerate([a, (a + b) / 2, b]):
            d = pressure(h, z, H)
            check(m, "force_" + str(k), d + N - D)
            check(m, "volume_" + str(k), h - fraction * d - 0.32 * t)
            check(m, "contact_" + str(k), z * N)
        assert min(a) >= 0 and min(b - a) >= 0 and min(N) >= 0
        check(m, "interval", b - a - (np.maximum(h - H, 0) if j == 1 else 0))
        assert (b[-1] > 0) == (factor <= 1)
        assert (a[-1] > 0) == (factor < 1)
        save()
# Work-energy identity for arbitrary prescribed z: integrate measured lift, check
# decrease of PE of stratified liquid. Water 1000 kg/m3 oil 740, tank area .04.
for i, f in enumerate([0.125, 0.375, 0.75, 0.975]):
    A = 0.04
    B = f * A
    t, y, m = run(
        "Section", "oil" + str(i), 1, 0.000125, fraction=f, base=0.21, oil=0.08
    )
    z = y("z")
    U = np.zeros_like(t)
    lift = U.copy()
    for u, rho, key in [(0.21, 260, "wet"), (0.29, 740, "total")]:
        h = u + f * y(key)
        d = pressure(h, z, 0.2)
        check(m, "vol_" + key, A * h - B * d - A * u)
        # Integrate first moments of full-area slabs below and above body, annular area alongside.
        U += (
            9.81
            * rho
            * 0.5
            * (
                A * np.minimum(h, z) ** 2
                + (A - B) * ((z + d) ** 2 - z**2)
                + A * np.maximum(h * h - (z + 0.2) ** 2, 0)
            )
        )
        lift += 9.81 * rho * B * d
    check(m, "work_J", U - U[0] + cumulative_trapezoid(lift, z, initial=0), 1e-9)
    save()
for i, (a, c, Q, g) in enumerate(
    [(1.86e-5, 0.014, 0.000055, 9.8), (3.74e-5, 0.115, 0.000039, 10.0)]
):
    t, y, m = run(
        "Drain",
        "drain" + str(i),
        390,
        0.037,
        orifice=a,
        cutoff=c,
        refill=Q,
        **{"system.g": g},
    )
    h, z, N = [y("floatBody." + key) for key in ["level", "z", "support"]]
    d = pressure(h, z, 0.2)
    V = 0.04 * h - 0.01 * d
    check(m, "V_m3", V - y("tank.V"))
    check(m, "N_N", N + 10 * g * d - 1.2 * g)
    # Control volume work by force at moving surface plus body energy.
    U = 1000 * g * (0.04 * h * h / 2 - 0.01 * d * (z + d / 2)) + 1.2 * g * z
    check(m, "work_J", U - U[0] - 1000 * g * cumulative_trapezoid(h, V, initial=0))
    switch = t[1:][np.diff(y("floatBody.bedLoaded")) != 0]
    reverse = t[1:][np.diff(y("filling")) != 0]
    assert len(switch) == 2 and len(reverse) == 1
    factor = 2 / a / np.sqrt(2 * g)
    first = factor * 0.04 * (np.sqrt(0.24) - np.sqrt(0.12))
    change = first + factor * 0.03 * (np.sqrt(0.12) - np.sqrt(c))
    check(
        m,
        "time_s",
        np.r_[switch, reverse] - [first, change + (0.12 - c) * 0.03 / Q, change],
        1e-5,
    )
    save()
for k, (cls, p, bad) in enumerate(
    [
        ("Section", {"startZ": -0.005}, "Invalid vertical section"),
        ("Section", {"base": -0.09}, "Invalid vertical section"),
        ("Section", {"fraction": 1.01}, "Invalid vertical section"),
        ("Sweep", {"fraction": 1}, "Invalid vertical section"),
        ("Sweep", {"H": 0}, "Invalid vertical section"),
        ("Sweep", {"demand": 0}, "Downward load"),
        ("Ballast", {"dose": 4.81, "footprint": 0.033}, "Stay below"),
        ("Drain", {"refill": 0.001}, "Stop before overflow"),
    ]
):
    run(cls, "refuse" + str(k), 320, 0.1, bad, **p)
print("PASS", len(results))
