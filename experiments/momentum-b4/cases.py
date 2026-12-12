"""Run and independently check native double-precision result samples, retaining event rows."""

import json
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy.io import loadmat

from audit import audit
from build_b4 import env, here, repo, sources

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


pi = np.pi
A = pi * 0.01**2


def err(x):
    return float(np.max(np.abs(x)))


def test(
    tag, angle=90, yaw=0, p=(0.03, -0.04), q=0.8, back=20000, ambient=100000, loss=0.3
):
    a, b = np.deg2rad([angle, yaw])
    _t, y, m = run(
        "Mount",
        tag,
        0.1,
        0.01,
        rate=q,
        back=back,
        ambient=ambient,
        lossFactor=loss,
        turn=a,
        yaw=b,
        **{"pivot[1]": p[0], "pivot[2]": p[1]},
    )
    assert err(y("turn") - a) < 1e-12 and err(y("pipe.m_flow") - q) < 1e-12
    assert err(y("pipe.port_b.p") - ambient - back) < 1e-8
    drop = y("pipe.port_a.p")[0] - ambient - back
    assert abs(drop - loss * q**2 / (2000 * A**2)) < 1e-7
    # Independently locate the exit plane from the integrated downstream tangent.
    end = (
        0.08
        * np.sign(a)
        * np.array([np.sin(a + b) - np.sin(b), np.cos(b) - np.cos(a + b)])
    )
    pivot = np.array([[np.cos(b), -np.sin(b)], [np.sin(b), np.cos(b)]]) @ p
    assert (
        err(
            [
                y(f"exitPoint[{i + 1}]")[0] - expected
                for i, expected in enumerate(end - pivot)
            ]
        )
        < 1e-10
    )

    # The two face forces intersect at the tangent apex. Use angular momentum about the centre for U turns.
    def e(theta):
        return np.array([np.cos(theta), np.sin(theta)])

    f = q * q / (1000 * A) + A * back
    F = (f + A * drop) * e(b) - f * e(a + b)
    if abs(angle) < 180:
        arm = 0.08 * np.tan(abs(a) / 2) * e(b) - p[0] * e(b) - p[1] * e(b + pi / 2)
        M = arm[0] * F[1] - arm[1] * F[0]
    else:
        M = p[1] * (2 * f + A * drop) - np.sign(a) * 0.16 * f
    errors = []
    for k in ["root", "checkRoot"]:
        for v, ref in zip(["fx", "fy", "t"], [*F, M]):
            errors.append(err(y(k + ".frame." + v) - ref))
    assert max(errors) < 1e-8, (tag, errors)
    m.update(
        yaw=b,
        angle=a,
        rate=q,
        back=back,
        ambient=ambient,
        drop=drop,
        force=F.tolist(),
        moment=M,
        maxError=max(errors),
    )
    return drop


dp = test("default")
test("vented", back=0)
test("lossChange", loss=0.7)
run("Bend", "vacuum", 0.1, 0.01, "Positive ambient required", ambient=0)
test("common", ambient=180000)
for j, a in enumerate([30, 45, 90, 135, 180, -45, -90, -135, -180]):
    for i, rate in enumerate([0.4, 1.2]):
        test(f"turn{j}q{i}", angle=a, yaw=36, p=(-0.04, 0.07), q=rate)
threshold = 39 * dp - 0.8**2 / (1000 * A**2)
for j, P in enumerate([0, threshold, 60000]):
    test("switch" + str(j), p=(0.04, 0.039), back=P)

assert (
    metrics["switch0"]["moment"] > 0 > metrics["switch2"]["moment"]
    and abs(metrics["switch1"]["moment"]) < 1e-12
)
assert abs(metrics["common"]["drop"] - dp) < 1e-8
for j, (alpha, k, mass, v0, head) in enumerate(
    [
        (90, 1, 0.8, 0, 8000),
        (-90, 1, 0.8, 0, 8000),
        (160, 1, 0.8, 0, 8000),
        (60, 0.65, 0.8, 0, 8000),
        (120, 0.65, 0.4, -0.5, 4500),
        (90, 1, 0.8, 2, 8000),
        (0, 1, 0.8, 1, 8000),
        (90, 1, 0.8, 3.99, 8000),
    ]
):
    a = np.deg2rad(alpha)
    t, y, m = run(
        "Vane",
        "cart" + str(j),
        0.8,
        0.002,
        angle=a,
        retention=k,
        mass=mass,
        initialSpeed=v0,
        head=head,
    )
    U = np.sqrt(head / 500)
    coeff = 0.1 * (1 - k * np.cos(a)) / mass
    w0 = U - v0
    v = U - w0 / (1 + coeff * w0 * t)
    x = U * t - np.log1p(coeff * w0 * t) / coeff if coeff else v0 * t
    KE = 0.5 * mass * (v * v - v0 * v0)
    stored = 0.05 * x * U**2
    residual = y("incoming") - stored - KE - y("heat") - y("outgoing")
    lateral = -0.1 * k * (U - v) ** 2 * np.sin(a)
    checks = [
        y("residual"),
        y("stored") - stored,
        y("v") - v,
        y("x") - x,
        y("work") - KE,
        y("impulse") - mass * (v - v0),
        residual,
        y("origin.frame.fy") - lateral,
        y("origin.frame.t") - x * lateral,
        y("origin.frame.fx"),
        y("U") - U,
    ]
    assert max(map(err, checks)) < 1e-6, (j, list(map(err, checks)))
    m.update(
        v=v[-1],
        x=x[-1],
        power=y("power")[-1],
        work=y("work")[-1],
        stored=stored[-1],
        loss=y("heat")[-1],
        outlet=y("outgoing")[-1],
        energyError=err(residual),
        errors=list(map(err, checks)),
    )
run("Vane", "outrun", 0.1, 0.01, "Jet must reach vane", initialSpeed=5)
run("Vane", "active", 0.1, 0.01, "Invalid vane", retention=1.1)
run("Bend", "reverse", 0.1, 0.01, "Positive rate", rate=0)

# Verify the same hydraulic state both as a whole and at a split section.
for j, (rate, back) in enumerate([(0.4, 0), (0.8, 20000), (0.8, 60000), (1.2, 50000)]):
    t, y, m = run("Reducer", "reducer" + str(j), 0.1, 0.01, rate=rate, back=back)
    p = y("p")[0]
    assert p > y("intermediate")[0] > back and err(y("exitGauge") - back) < 1e-8
    # Independent componentwise pressure and momentum balance about the pivot.
    Fx = A * p + rate**2 / (1000 * A)
    Fy = -A * back / 4 - 4 * rate**2 / (1000 * A)
    for i, ref in zip(["[1]", "[2]"], [Fx, Fy]):
        assert err(y("whole" + i) - ref) < 1e-8
        assert err(y("first" + i) + y("second" + i) - ref) < 1e-8
    M = 0.05 * Fy - 0.04 * Fx
    assert (
        err(y("totalMoment") - M) < 1e-8
        and err(y("firstMoment") + y("secondMoment") - M) < 1e-8
    )
    m.update(p=p, back=back, Fx=Fx, Fy=Fy, M=M)

for j, args in enumerate(
    [
        {"rate": 0},
        {"rate": -1},
        {"A1": 0},
        {"A2": -1},
        {"rho": 0},
        {"scale1": 0},
        {"scale2": 1.01},
    ]
):
    run(
        "Probe",
        "refuse" + str(j),
        0.1,
        0.01,
        "Positive rate" if j < 5 else "unit vectors",
        **args,
    )
run("Vane", "retentionZero", 0.1, 0.01, "Invalid vane", retention=0)
run("Vane", "returnJet", 0.1, 0.01, "Invalid vane", angle=np.pi)
t, y, m = run("Bend", "library", 0.1, 0.01)
assert err(y("root.frame.t") - metrics["default"]["moment"]) < 1e-9
# Original atmospheric nozzle with ideal, upstream and internal losses.
for j, (p, v2) in enumerate(
    [
        (9.81 * 4600 * 8 / 9, 2 * 9.81 * 4.6),
        (9.81 * 4600 * 4 / 9, 9.81 * 4.6),
        (9.81 * 4600 * 17 / 18, 9.81 * 4.6),
    ]
):
    t, y, m = run(
        "Probe",
        "nozzle" + str(j),
        0.1,
        0.01,
        p1=p,
        p2=0,
        beta=0,
        rate=0.1 * np.sqrt(v2),
        y1=0,
        y2=0,
    )
    assert err(y("Fx") - [6.0168, 3.0084, 9.7773][j]) < 1e-8 and err(y("M")) < 1e-9
    m.update(force=y("Fx")[0])

# Horizontal S bend. Equal thrusts offset by 0.1 m form a pure couple.
for i, dy in enumerate([0, 7]):
    t, y, m = run(
        "Probe",
        "couple" + str(i),
        0.1,
        0.01,
        rate=2,
        A1=0.001,
        A2=0.001,
        p1=20000,
        p2=20000,
        beta=0,
        y1=dy,
        y2=dy + 0.1,
    )
    assert err(y("Fx")) < 1e-12 and err(y("Fy")) < 1e-12 and err(y("M") - 2.4) < 1e-12
    m.update(moment=y("M")[0])

# Ideal diffuser at force cancellation and equal gauge shifts of +/-10 Pa.
for i, delta in enumerate([-10, 0, 10]):
    t, y, m = run(
        "Probe",
        "diffuser" + str(i),
        0.1,
        0.01,
        rate=2,
        A1=0.0005,
        A2=0.001,
        p1=-4000 + delta,
        p2=2000 + delta,
        beta=0,
        y1=0,
        y2=0,
    )
    assert err(y("Fx") + 0.0005 * delta) < 1e-12
    m.update(force=y("Fx")[0])

# Shift launch and initial cart velocities together. The force history is invariant,
# while the work change is the velocity shift times impulse.
for i, shift in enumerate([0, 0.5]):
    t, y, m = run(
        "Vane",
        "boost" + str(i),
        0.4,
        0.002,
        angle=0.95,
        retention=0.6,
        initialSpeed=shift,
        head=500 * (4 + shift) ** 2,
    )
    trace = np.array(
        [y(k) for k in ("reaction[1]", "reaction[2]", "heat", "impulse", "work")]
    )
    if i == 0:
        reference = trace
    else:
        difference = trace - reference
        m.update(
            invariantError=err(difference[:4]),
            workError=err(difference[4] - 0.5 * reference[3]),
        )
        assert max(m["invariantError"], m["workError"]) < 1e-7

t, y, m = run("Vane", "stillExit", 0.01, 0.001, angle=0, retention=0.5, initialSpeed=-4)
assert abs(y("exitVelocity[1]")[0]) < 1e-10
assert np.all(y("tip[1]") > y("x"))
audit(run)
(out / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False))
print("Passed", len(metrics), "cases")
