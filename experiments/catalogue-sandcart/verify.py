"""Run with the pinned tool-env Python. Compares native SandCart runs with oracle.py."""
import sys, math, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parents[1]/"tools")); sys.path.insert(0, str(HERE))
from native_run import build_models
import oracle
b = build_models("SandCart", [HERE/"SandCart.mo"], out=HERE/".build", stop=6, intervals=600, visxml=True)
O = ["v", "m", "W_agent", "F_cmd", "F_flux", "P_agent", "E_closure", "P_check", "cart.momentumResidual", "cart.energyResidual", "Q_mix", "qin", "qout"]
res = {}; fails = []
def check(n, ok, d=""):
    res[n] = dict(ok=bool(ok), detail=d); print(("PASS " if ok else "FAIL ")+n, d)
    if not ok: fails.append(n)
def at(r, t): return float(np.interp(t, r.time, r.data["v"])), float(np.interp(t, r.time, r.data["m"]))
# default phase plan: closed form (mass constant while filling and leaking balance)
MU, T0, TFILL = 0.6, 1.5, 3.0
r = b.run("phases", params={}, observables=O); vf, m1 = oracle.phases()
e = max(abs(at(r, t)[0]-vf(t)) for t in (0.5, 1, 1.4, 1.5, 2, 2.5, 2.9, 3.5, 5, 6))
check("phase_velocity_closed_form", e < 1e-6, f"max |dv| {e:.1e}; v(t0)={at(r,T0)[0]:.6f}, v(2t0-)={vf(2*T0-1e-3):.6f}, m(t0..2t0)={at(r,2.2)[1]:.6f}")
check("ledgers_close", max(abs(r.data[k]).max() for k in ["E_closure", "P_check", "cart.momentumResidual", "cart.energyResidual"]) < 1e-6, "momentum and energy audits < 1e-6")
# held speed during filling: power = mu v^2, dK/dt = mu v^2/2, half of the power is dissipated
for v0 in (1.0, 3.0, 7.0):
    r = b.run(f"hold{v0}", params=dict(v0=v0, tHold=0.0, tLeakStart=1e9, tLeakEnd=1e9, tForceEnd=1e9), observables=O)
    d = r.data; t = r.time; K = 0.5*d["m"]*d["v"]**2
    dK = np.gradient(K, t)
    mid = slice(20, 280)  # 0.2 .. 2.8 s, inside the filling window
    ok = (abs(d["v"]-v0).max() < 1e-9 and abs(d["P_agent"][mid]-MU*v0**2).max() < 1e-9 and abs(dK[mid]-0.5*MU*v0**2).max() < 1e-6
          and abs(d["Q_mix"][-1]-0.5*MU*v0**2*TFILL) < 1e-6)
    check(f"held_speed_power_split_v{v0}", ok, f"P={d['P_agent'][100]:.4f} (mu v^2={MU*v0**2:.4f}), dK/dt={dK[100]:.4f} (mu v^2/2={0.5*MU*v0**2:.4f}), Q_mix(end)={d['Q_mix'][-1]:.4f}")
# hold from t0 (leak at the cart's speed): no force beyond mu*v is needed
r = b.run("passive_leak", params=dict(v0=0.0, tHold=T0), observables=O); d = r.data
sel = r.time > T0 + 0.01
check("passive_leak_no_extra_force", abs(d["F_cmd"][sel]-d["qin"][sel]*d["v"][sel]).max() < 1e-9 and abs(d["v"][sel]-at(r, T0)[0]).max() < 1e-6, f"v held at {at(r,T0)[0]:.6f}, F_cmd - mu v = 0")
# general stream settings vs ODE
cases = [dict(), dict(tFillEnd=0.0, tLeakStart=0.0, F=4.0, tForceEnd=6.0, M0=5.0), dict(qLeak=0.9, mu=0.4, F=3.0), dict(vIn=-2.0), dict(vIn=3.0, mu=0.8, qLeak=0.3, F=1.0),
         dict(vOutRel=-1.5), dict(M0=1.0, mu=0.2, qLeak=0.2, F=0.0, v0=5.0, tLeakStart=1.0, tFillEnd=2.0, tLeakEnd=2.0, tForceEnd=2.0)]
for i, ov in enumerate(cases):
    r = b.run(f"gen{i}", params=ov, observables=O); ts, ys = oracle.ode(**ov)
    k = np.searchsorted(r.time, ts-1e-9)
    # compare at the oracle breakpoints (post-event samples)
    ev = max(abs(np.interp(t, r.time, r.data["v"])-y[0]) for t, y in zip(ts, ys)); em = max(abs(np.interp(t, r.time, r.data["m"])-y[1]) for t, y in zip(ts, ys))
    ew = abs(r.data["W_agent"][-1]-ys[-1][2])
    closure = max(abs(r.data["E_closure"]).max(), abs(r.data["P_check"]).max())
    check(f"general_{i}_{ov}", ev < 1e-6 and em < 1e-9 and ew < 1e-5 and closure < 1e-6, f"|dv| {ev:.1e} |dm| {em:.1e} |dW| {ew:.1e} audits {closure:.1e}; Q_mix={r.data['Q_mix'][-1]:.4f}")
json.dump(res, open(HERE/"results.json", "w"), indent=1); print("FAILS:", fails)
