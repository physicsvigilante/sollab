"""Run with the pinned tool-env Python. Compares native OpenModelica runs with oracle.py."""
import sys, math, json
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parents[1]/"tools")); sys.path.insert(0, str(HERE))
from native_run import build_models
import oracle
OUT = HERE/".build"
f = build_models("ShellFlight", [HERE/"ShellFlight.mo"], out=OUT/"flight", stop=5, intervals=500)
s = build_models("TrolleyCaptureSwing", [HERE/"TrolleyCaptureSwing.mo"], out=OUT/"swing", stop=3.0, intervals=1500, visxml=True)
res = {}; fails = []
def check(n, ok, d=""):
    res[n] = dict(ok=bool(ok), detail=d); print(("PASS " if ok else "FAIL ")+n, d)
    if not ok: fails.append(n)
# phase 1
for u0, al in [(22, 55), (13.0, 35.0), (25.0, 75.0)]:
    r = f.run(f"f{u0}", params=dict(u0=u0, alpha=math.radians(al)), observables=["vx", "vy", "height"], event="apex")
    c = oracle.closed(u0=u0, alpha=math.radians(al))
    e = max(abs(r.data["vx"][-1]-c["vApex"]), abs(r.data["height"][-1]-c["H"]), abs(r.stop_time-c["tApex"]))
    check(f"flight_apex_{u0}_{al}", e < 1e-6, f"max err {e:.1e}")
O = ["theta", "cosTheta", "V_trolley", "v_bob_x", "T_thread", "Px", "E_tot", "cosThetaMax", "dE_impact"]
cases = [dict(), dict(M=6.0), dict(M=40.0), dict(u0=14.0), dict(u0=26.0, M=9.0), dict(m_b=3.0, M=20.0), dict(L=1.7, u0=17.0)]
for i, ov in enumerate(cases):
    kw = {k: v for k, v in ov.items()}
    P = oracle.swing(**kw); C = oracle.closed(**kw)
    r = s.run(f"rod{i}", params=dict(thread=False, **ov), observables=O)
    d = r.data; th = d["theta"]
    # rigid link: first turning point
    import numpy as np
    k = int(np.argmax(th)); first_peak = th[k]
    ok_closed = abs(math.cos(first_peak)-C["cosThetaMax"]) < 2e-5 or P["tTop"] > 3.0
    drift = max(abs(d["Px"]-d["Px"][0]).max(), abs(d["E_tot"]-d["E_tot"][0]).max())
    check(f"rod_{i}_{ov}", abs(math.cos(P['thetaMax'])-C['cosThetaMax']) < 1e-9 and abs(d['Px'][0]-C['vApex']*ov.get('m_s',0.8)) < 1e-9 and drift < 1e-5 and abs(d['v_bob_x'][0]-C['vCommon']) < 1e-9,
          f"oracle cos_max {math.cos(P['thetaMax']):+.5f} closed {C['cosThetaMax']:+.5f}, native peak cos {math.cos(first_peak):+.5f}, drift {drift:.1e}")
    r2 = s.run(f"thr{i}", params=dict(thread=True, **ov), observables=O, event=("slack" if P["slackT"] is not None else None)) if True else None
    if P["slackT"] is not None:
        e = max(abs(r2.stop_time-P["slackT"]), abs(r2.data["theta"][-1]-P["slackTheta"]))
        check(f"thread_slack_{i}", e < 5e-4, f"oracle slack at {math.degrees(P['slackTheta']):.3f} deg t={P['slackT']:.4f}; native {math.degrees(r2.data['theta'][-1]):.3f} deg t={r2.stop_time:.4f}")
    else:
        check(f"thread_taut_{i}", r2.data["T_thread"].min() > 0, f"taut through first peak: native Tmin {r2.data['T_thread'].min():.3f} N, peak {math.degrees(P['thetaMax']):.2f} deg")
json.dump(res, open(HERE/"results.json", "w"), indent=1); print("FAILS:", fails)
