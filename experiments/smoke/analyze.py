"""Independent analytical and SciPy checks of the MSL RC experiment."""
import csv
import json
import shutil
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp

source = Path("rc_res.csv")
with source.open(newline="") as f:
    rows = list(csv.DictReader(f))
assert rows, "Empty simulation"
t = np.array([float(r["time"]) for r in rows])
name = "v" if "v" in rows[0] else "capacitor.v"
v = np.array([float(r[name]) for r in rows])
assert len(t) >= 201 and np.isfinite(t).all() and np.isfinite(v).all()
assert abs(t[0]) < 1e-12 and abs(t[-1]-5) < 1e-10
assert (np.diff(t) >= 0).all()
assert abs(v[0]) < 1e-8
exact = -np.expm1(-t)
sol = solve_ivp(lambda time, y: [1-y[0]], (0, 5), [0.0],
                dense_output=True, rtol=1e-11, atol=1e-13)
assert sol.success
ref = sol.sol(t)[0]
s = sp.symbols("t", real=True)
analytic = 1-sp.exp(-s)
assert sp.simplify(sp.diff(analytic, s)-(1-analytic)) == 0
assert analytic.subs(s, 0) == 0
err = float(np.max(np.abs(v-exact)))
err_scipy = float(np.max(np.abs(v-ref)))
assert err <= 1e-6 and err_scipy <= 1e-6, (err, err_scipy)
assert Path("results/flattened.mo").stat().st_size > 100
shutil.copyfile(source, "results/trajectory.csv")
result = {
    "test": "MSL RC charging",
    "status": "PASS",
    "samples": len(t),
    "tau_s": 1.0,
    "final_voltage_V": float(v[-1]),
    "exact_final_voltage_V": float(exact[-1]),
    "max_abs_error_vs_analytic_V": err,
    "max_abs_error_vs_scipy_V": err_scipy,
    "max_allowed_error_V": 1e-6,
    "sympy_ode_check": True,
}
Path("results/result.json").write_text(json.dumps(result, indent=2)+"\n")
print(json.dumps(result, indent=2))
