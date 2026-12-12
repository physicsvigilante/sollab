"""Run and independently check native double-precision result samples, retaining event rows."""

import json
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy.integrate import solve_ivp
from scipy.io import loadmat

from audit import audit
from build_b5 import env, here, repo, sources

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
    cmd = [build_dir / (name + ".exe"), "-f=" + str(init), "-r=" + str(mat)]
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
        assert (r.returncode or fatal) and refuse in r.stdout, (tag, r.stdout[-600:])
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


L = 334960.0
for i, (G, q, w) in enumerate(
    [
        (5, 0.002, 40),
        (50, 0.002, 40),
        (500, 0.002, 40),
        (5000, 0.002, 40),
        (5, 0.003, 30),
    ]
):
    t, y, m = run("Wash", "w" + str(i), 150, 0.05, G=G, flowRate=q, warm=w)
    a = 4200 * w / L
    ts = 0.1 / (q * a)
    tm = 0.2 / q * np.log1p(0.5 / a)
    Is = np.maximum(0, 0.1 - q * a * t)
    Im = np.maximum(0, (0.1 + 0.2 * a) * np.exp(-q * t / 0.2) - 0.2 * a)
    carry = 0.1 - Im - q * a * np.minimum(t, tm)

    def temp(s, w=w, q=q, t=t):
        return w * (-np.expm1(-q * np.maximum(t - s, 0) / 0.2))

    # Independent liquid temperature and mass ODE until the last solid disappears.
    def rhs(t, z, G=G, q=q, w=w):
        M, T = z
        r = G * T / L
        return [r, (q * (w - T) - r * (L / 4200 + T)) / M]

    def gone(t, z):
        return z[0] - 0.2

    gone.terminal = True
    sol = solve_ivp(
        rhs,
        (0, 150),
        [0.1, 0],
        events=gone,
        method="Radau",
        dense_output=True,
        rtol=1e-11,
        atol=1e-13,
    )
    assert sol.success
    tf = sol.t[-1]
    M, T = sol.sol(np.minimum(tf, t))
    T = w + (T - w) * np.exp(-q * np.maximum(0, t - tf) / 0.2)
    errors = {
        key: float(max(abs(y(key) - ref)))
        for key, ref in [
            ("ice[1]", Is),
            ("ice[2]", Im),
            ("ice[3]", 0.2 - M),
            ("carry", carry),
            ("water[3]", M),
            ("dT", T),
            ("slurry.T", 273.15 + temp(tm)),
            ("screened.T", 273.15 + temp(ts)),
            ("residual", 0),
        ]
    }
    m.update(
        G=G,
        q=q,
        warm=w,
        screened=ts,
        slurry=tm,
        finite=tf if sol.status else None,
        carry=y("carry")[-1],
        ice=y("ice[3]")[-1],
        temp=y("dT")[-1],
        errors=errors,
    )
    if sol.status:
        idx = np.flatnonzero(y("film.Gc") == 0)[0]
        m.update(nativeMelt=t[idx])
        assert abs(tf - t[idx]) < 1e-5
    print(i, m["finite"], m["errors"]["residual"], flush=True)
    assert (
        max(errors.values()) < 1e-4
        and max(errors[k] for k in errors if k.startswith("ice")) < 1e-7
    )
for i, k in enumerate([0, 4, 12]):
    for j, tau in enumerate([300, 600], 1):
        t, y, m = run("Copper", f"cup{i}x{j}", 630, 0.5, duration=tau, loss=k)
        q = 0.025 / tau
        tm = 0.05 * 336000 / (q * 2680000)
        C0 = 70.2 + 4200 * (0.5 + q * tm)
        C = 70.2 + 4200 * (0.5 + q * np.minimum(tau, np.maximum(tm, t)))
        T = (
            q
            * 2680000
            / (k + 4200 * q)
            * (1 - (C0 / C) ** (1 + k / (4200 * q)))
            * np.exp(-k * np.maximum(0, t - tau) / C)
        )
        temp = y("dT")
        I = np.maximum(0, 0.05 - q * 2680000 * t / 336000)
        assert np.sum(abs(t - tm) < 1e-6) >= 2
        m.update(
            duration=tau,
            loss=k,
            melting=tm,
            peak=max(temp),
            end=temp[-1],
            exactK=max(abs(temp - T)),
            iceError=max(abs(I - y("bath.solid"))),
            balance=max(
                abs(
                    y("bath.H")
                    + 70.2 * temp
                    + y("leak")
                    - 0.45 * 336000
                    - 3016000 * q * np.minimum(tau, t)
                )
            ),
        )

        assert m["exactK"] < 1e-5 and m["iceError"] < 1e-7 and m["balance"] < 0.001
for i, (rate, leak) in enumerate(
    [(0.0001, 0), (0.0001, 50), (0.00005, 50), (0.0001, 220)]
):
    L = 80 * 4184
    a = (rate * 540 * 4184 - leak) / L
    end = 0.1 / (rate + a)
    t, y, m = run("Freeze", "f" + str(i), 1100, 0.2, rate=rate, leak=leak)
    z = np.minimum(t, end)
    stop = t[np.flatnonzero(y("running") < 0.5)[0]]
    m.update(
        rate=rate,
        leak=leak,
        stop=stop,
        ice=y("bath.solid")[-1],
        iceErr=max(abs(y("bath.solid") - a * z)),
        massErr=max(abs(y("bath.M") - 0.1 + rate * z)),
        Hmin=min(y("bath.H")),
    )

    assert abs(stop - end) < 1e-5 and max(m["iceErr"], m["massErr"]) < 1e-8
run("Freeze", "excess", 1, 0.01, "Outside evaporative freezing", leak=226)

run("Copper", "negative", 1, 0.1, "Invalid cup", loss=-1)
run("Wash", "blocked", 1, 0.1, "Invalid wash", G=0)
for key in ("L", "c_s", "c_l"):
    run(
        "Audit",
        "zero" + key.replace("_", ""),
        1,
        0.05,
        "Positive fusion heat",
        **{key: 0},
    )
run("Audit", "badLimit", 1, 0.05, "Invalid temperature limits", T_min=280)
audit(run)
(out / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False))
print(
    "PASS",
    len(metrics),
    sum(v.get("rows", 0) for v in metrics.values()),
    sum("refused" in v for v in metrics.values()),
)
