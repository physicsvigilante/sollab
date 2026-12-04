"""Verification of SpringPulleyLiftoff against oracle.py (SymPy + SciPy ODE) and closed forms.  python verify.py -> results.json"""
import json, sys, math, random
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools")); sys.path.insert(0, str(HERE))
from native_run import build_models
import oracle
b = build_models("SpringPulleyLiftoff", [HERE / "SpringPulleyLiftoff.mo"], out=HERE / ".build", stop=2.0, intervals=2000)
OBS = ["x", "v", "N_table", "dL", "cosTheta", "T_line", "E_tot"]
BASE = dict(m_A=0.40, m_B=0.35, k=45.0, L=0.45, g=9.81)
res, fails = {}, []
def check(name, ok, detail=""):
    res[name] = dict(ok=bool(ok), detail=detail); print(("PASS " if ok else "FAIL ") + name, detail)
    if not ok: fails.append(name)
def run(label, ov=None, event="lifted off"):
    p = {**BASE, **(ov or {})}
    return p, b.run(label, params=ov or None, observables=OBS, event=event)

# 1. base case against the closed form (oracle.closed_form, parameters only)
p, r = run("base"); d = r.data; cf0 = oracle.closed_form(**BASE)
check("closed_form_base_case", abs(d["x"][-1] - cf0["x"]) < 1e-9 and abs(d["dL"][-1] - cf0["dL"]) < 1e-9 and abs(d["cosTheta"][-1] - cf0["cos"]) < 1e-9 and abs(d["v"][-1] - math.sqrt(cf0["v2"])) < 1e-6,
      f"x*={d['x'][-1]:.9f} m, dL*={d['dL'][-1]:.9f} m, cos={d['cosTheta'][-1]:.9f}, v*={d['v'][-1]:.7f} m/s (closed form {math.sqrt(cf0['v2']):.7f})")
# 2. symbolic derivation of lift-off angle
import sympy as sp
mA, k, L, g = sp.symbols("m_A k L g", positive=True)
check("symbolic_cos_theta_star", sp.simplify(oracle.symbolic_liftoff() - (1 - g * mA / (L * k))) == 0, "cos(theta*) = 1 - m_A g/(k L)")
# 3. native vs SciPy ODE oracle, time and speed at lift-off, base + 20 random points; N(x) along trajectory
ref = oracle.liftoff(**BASE); err_t = abs(d["x"].size and (r.stop_time - ref["t"]))
check("baseline_vs_ode_oracle", err_t < 1e-6 and abs(d["v"][-1] - ref["v"]) < 1e-6, f"t* {r.stop_time:.7f} vs {ref['t']:.7f}, v* {d['v'][-1]:.7f} vs {ref['v']:.7f}")
random.seed(3); worst = [0, 0, 0]; done = 0; bad = []
for i in range(20):
    ov = dict(m_A=random.uniform(0.1, 1.0), m_B=random.uniform(0.2, 2.0), k=random.uniform(20, 120), L=random.uniform(0.2, 0.8), g=random.uniform(5, 12))
    cf = oracle.closed_form(**ov)
    if cf is None or cf["v2"] <= 0.02 or cf["x"] > 1.0: continue
    try:
        p, r = run(f"rnd{i}", ov)
    except AssertionError as e: bad.append((i, "run failed")); continue
    ref = oracle.liftoff(**ov); d = r.data; done += 1
    e1 = abs(r.stop_time - ref["t"]); e2 = abs(d["v"][-1] - ref["v"]); e3 = abs(d["v"][-1] - math.sqrt(cf["v2"]))
    # N(x) analytic along the native trajectory
    s_ = np.hypot(ov["L"], d["x"]); Nan = ov["m_A"] * ov["g"] - ov["k"] * (s_ - ov["L"]) * ov["L"] / s_; e4 = np.abs(d["N_table"] - Nan).max()
    worst = [max(worst[0], e1), max(worst[1], e2 + e3), max(worst[2], e4)]
    if e1 > 1e-5 or e2 > 1e-6 or e3 > 1e-6 or e4 > 1e-7: bad.append((i, e1, e2, e3, e4))
check("random_points_vs_oracle", done >= 12 and not bad, f"{done} points, worst |dt*|={worst[0]:.1e} s, |dv*|={worst[1]:.1e} m/s, |dN|={worst[2]:.1e} N, bad={bad}")
# 4. energy conservation
p, r = run("base2"); check("energy_conserved", abs(r.data["E_tot"]).max() < 1e-6, f"max |E_tot| = {abs(r.data['E_tot']).max():.1e} J")
check("line_taut", r.data["T_line"].min() > 0, f"T in [{r.data['T_line'].min():.3f}, {r.data['T_line'].max():.3f}] N")
# 5. boundary 1: lift-off possible iff k L > m_A g  (threshold k_c = m_A g / L)
kc = BASE["m_A"] * BASE["g"] / BASE["L"]
out = {}
for fac in (0.97, 3.0):
    ov = dict(k=kc * fac, x_pulley=4.0)
    try:
        _, r = run(f"kc{fac}", ov, event="lifted off" if fac > 1 else None); out[fac] = ("lift-off", r.stop_time)
    except AssertionError as e:
        out[fac] = ("assert", str(e)[:1500]); print(out[fac][1])
nolift = b.run("kc_below", params=dict(k=kc * 0.97, x_pulley=4.0), observables=OBS)
check("boundary_kL_equals_mAg", out[3.0][0] == "lift-off" and nolift.stop_reason is None and nolift.data["N_table"].min() > 0,
      f"k_c = m_A g/L = {kc:.3f}: k=3 k_c lifts at t={out[3.0][1]:.3f} s (x*=L tan(theta*) diverges as k->k_c+); k=0.97 k_c never (min N = {nolift.data['N_table'].min():.3f} N, bounded x <= {nolift.data['x'].max():.3f} m)")
# 6. boundary 2: lift-off reached only if m_B > k dL*^2/(2 g x*)  (A turns around first otherwise)
cf = oracle.closed_form(**BASE); mBc = cf["mB_reach"]
_, rA = run("mb_above", dict(m_B=mBc * 1.05))
rB = b.run("mb_below", params=dict(m_B=mBc * 0.95), observables=OBS)
check("boundary_mB_reach", rB.stop_reason is None and rB.data["N_table"].min() > 0 and rA.data["v"][-1] > 0,
      f"m_B,c = {mBc:.5f} kg: 1.05 m_B,c lifts with v*={rA.data['v'][-1]:.3f} m/s; 0.95 m_B,c turns back (x_max={rB.data['x'].max():.4f} < x*={cf['x']:.3f}, min N={rB.data['N_table'].min():.3f} N)")
# 7. x*, cos* independent of m_B and g? (x* depends only on m_A g/(kL)); v* grows with m_B
xs = []
for mb in (0.1, 0.35, 1.0, 3.0):
    _, r = run(f"mb{mb}", dict(m_B=mb)); xs.append((mb, r.data["x"][-1], r.data["v"][-1]))
check("x_star_independent_of_mB_v_star_grows", max(abs(a[1] - cf0["x"]) for a in xs) < 1e-8 and all(xs[i][2] < xs[i + 1][2] for i in range(3)), "; ".join(f"m_B={a[0]}: x*={a[1]:.6f} v*={a[2]:.4f}" for a in xs))
# 8. negative control
bad_ref = oracle.closed_form(**{**BASE, "m_A": BASE["m_A"] * 1.05})
check("negative_control_detects_5pct_mA_error", abs(math.sqrt(bad_ref["v2"]) - d["v"][-1]) > 1e-3, f"v*(m_A+5%)={math.sqrt(bad_ref['v2']):.4f} vs {math.sqrt(oracle.closed_form(**BASE)['v2']):.4f}")
(HERE / "results.json").write_text(json.dumps(res, indent=1)); print("FAILED:", fails or "none")
