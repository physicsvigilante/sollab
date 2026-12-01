"""Resimulate a Sollab model through MCP with one changed parameter and check it against analytics.

Usage: python -I verify_resim.py MODEL PARAM NEWVALUE [--port 3001]

Checks: (1) the executable's SHA-256 is unchanged (no recompilation), (2) the result holds the new value,
(3) measured oscillation periods before/after match the small-amplitude analytic periods,
(4) exactly one animation window shows <MODEL>_res.mat before and after (window reuse).
"""
import hashlib
import json
import os
import subprocess
import sys
import urllib.request

import numpy as np
from scipy.io import loadmat

HERE = os.path.dirname(os.path.abspath(__file__))
args = sys.argv[1:]
port = 3001
if "--port" in args:
    i = args.index("--port")
    port = int(args[i + 1])
    del args[i:i + 2]
model, param, new_value = args[0], args[1], float(args[2])
url = f"http://127.0.0.1:{port}/mcp"
G = 9.81


def call(tool, **arguments):
    body = json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call",
                       "params": {"name": tool, "arguments": arguments}}).encode()
    reply = json.load(urllib.request.urlopen(urllib.request.Request(url, body, {"Content-Type": "application/json"}), timeout=600))
    text = "\n".join(c.get("text", "") for c in reply.get("result", {}).get("content", []))
    if "error" in reply or reply["result"].get("isError"):
        sys.exit(f"{tool} failed: {text}")
    return text


def load(path):
    r = loadmat(path, chars_as_strings=False)
    names = ["".join(n).rstrip(" \0") for n in r["name"].T]
    cols = {n: i for i, n in enumerate(names)}

    def v(n):
        if n == "time":
            return r["data_2"][0]
        ds, row = map(int, r["dataInfo"][:2, cols[n]])
        d = r[f"data_{ds}"][abs(row) - 1] * np.sign(row)
        return d[0] if ds == 1 else d
    return v


def period(t, y):
    """Mean spacing of downward zero crossings."""
    i = np.where((y[:-1] > 0) & (y[1:] <= 0))[0]
    tc = t[i] - y[i] * (t[i + 1] - t[i]) / (y[i + 1] - y[i])
    return float(np.mean(np.diff(tc))), len(tc)


def analytic(v):
    """Returns {label: (signal, analytic period)} using the parameter values stored in the result."""
    if model == "SollabSlider":
        k, d, m = v("spring.c_x"), v("spring.d_x"), v("cart.m")
        return {"slider.s": (lambda: v("slider.s"), 2 * np.pi / np.sqrt(k / m - (d / (2 * m)) ** 2))}
    if model == "SollabCartPendulum":
        M, m, L = v("cart.m"), v("bob.m"), -v("rod.r[2]")
        return {"hinge.phi": (lambda: v("hinge.phi"), 2 * np.pi / np.sqrt(G * (M + m) / (M * L)))}
    if model == "SollabCoupledPendulums":
        L, m, k = -v("rod1.r[2]"), v("bob1.m"), v("spring.c_x")
        return {"in-phase (phi1+phi2)": (lambda: v("hinge1.phi") + v("hinge2.phi"), 2 * np.pi / np.sqrt(G / L)),
                "anti-phase (phi1-phi2)": (lambda: v("hinge1.phi") - v("hinge2.phi"), 2 * np.pi / np.sqrt(G / L + 2 * k / m))}
    sys.exit(f"no analytic model for {model}")


def windows():
    out = subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", os.path.join(HERE, "omedit_ui.ps1"),
                          "-ProcessId", str(omedit_pid), "-List", "Window", "-NameFilter", f"{model}_res.mat"],
                         capture_output=True, text=True, timeout=60).stdout
    return out.count(f"{model}_res.mat")


def report(tag, v):
    rows = []
    for label, (sig, expected) in analytic(v).items():
        measured, n = period(v("time"), sig())
        rows.append((label, measured, expected))
        print(f"  {tag} {label}: measured {measured:.5f} s  analytic {expected:.5f} s  err {abs(measured - expected) / expected * 100:.3f}%  ({n} crossings)")
    return rows


res = call("getSimulationResultPath", className=model).strip()
work = os.path.dirname(res)
exe = os.path.join(work, model + ".exe")
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
pid = subprocess.run(["powershell", "-NoProfile", "-Command",
                      f"(Get-NetTCPConnection -State Listen -LocalPort {port}).OwningProcess"], capture_output=True, text=True).stdout.strip()
omedit_pid = int(pid)

before = os.path.join(work, "before_res.mat")
open(before, "wb").write(open(res, "rb").read())
v1 = load(before)
old_value = float(v1(param))
exe_hash, exe_time = sha(exe), os.path.getmtime(exe)
win_before = windows()
print(f"{model}: {param} {old_value:g} -> {new_value:g}")
rows1 = report("before", v1)

stamp = os.path.getmtime(res)
call("resimulate", className=model, variables={param: new_value})
v2 = load(res)
assert os.path.getmtime(res) > stamp, "result file was not rewritten"
rows2 = report("after ", v2)
win_after = windows()

checks = {
    "executable unchanged (no recompile)": sha(exe) == exe_hash and os.path.getmtime(exe) == exe_time,
    "result holds new value": abs(float(v2(param)) - new_value) < 1e-12,
    "one animation window before": win_before == 1,
    "one animation window after (reused)": win_after == 1,
}
for (lab, m1, a1), (_, m2, a2) in zip(rows1, rows2):
    checks[f"{lab}: period within 1% before"] = abs(m1 - a1) / a1 < 0.01
    checks[f"{lab}: period within 1% after"] = abs(m2 - a2) / a2 < 0.01
    print(f"  {lab}: ratio after/before measured {m2 / m1:.5f}  analytic {a2 / a1:.5f}")
for k, ok in checks.items():
    print(("PASS " if ok else "FAIL ") + k)
os.remove(before)
sys.exit(0 if all(checks.values()) else 1)
