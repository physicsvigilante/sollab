"""Verification of SpoolOnPlank against an independent SymPy Newton-Euler oracle (oracle.py).
Run with the pinned tool-env Python:  python verify.py   (writes results.json)"""
import json, sys, math, random
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools")); sys.path.insert(0, str(HERE))
from native_run import build_models
import oracle

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / ".build"
b = build_models("SpoolOnPlank", [HERE / "SpoolOnPlank.mo"], out=OUT, stop=0.5, intervals=250, visxml=True)
OBS = ["alpha_sim","a_p","a_c","f_plank","T_line","N_spool","slipRate","frictionMode","E_tot","E_diss","onPlank","x_c","x_p","mu_min","alpha_roll","alpha_slip"]
BASE = dict(theta=math.radians(30), m=2.0, M=1.5, J=0.045, r=0.15, Ro=0.30, g=9.81)
res = {}; fails = []
def run(label, **ov):
    p = {**BASE, **ov}
    mu_s = ov.get("mu_s", 0.6); mu_k = ov.get("mu_k", 0.5)
    return p, b.run(label, params={**ov}, observables=OBS)
def check(name, ok, detail=""):
    res[name] = dict(ok=bool(ok), detail=detail)
    if not ok: fails.append(name)
    print(("PASS " if ok else "FAIL ") + name, detail)
def rel(a, b_): return abs(a - b_) / max(1e-12, abs(b_))

# 1. baseline vs oracle (stick/rolling regime)
def stick_case(label, tol=1e-8, **ov):
    p, r = run(label, mu_s=10.0, mu_k=9.0, **ov); P = oracle.predict(**p); d = r.data
    errs = dict(
        alpha=abs(d["alpha_sim"][-1] + P["alpha"]), a_p=abs(d["a_p"][-1] - P["ap"]), a_c=abs(d["a_c"][-1] - P["ac"]),
        f=abs(d["f_plank"][-1] + P["f"]), T=abs(d["T_line"][-1] - P["T"]), N=abs(d["N_spool"][-1] - p["m"]*p["g"]*math.cos(p["theta"])))
    # accelerations are read after the (constant-load) run; compare against oracle with scale
    scale = max(1.0, abs(P["f"]), abs(P["T"]))
    drift = abs(d["E_tot"] - d["E_tot"][0]).max()
    ok = all(e <= tol*scale for e in errs.values()) and d["frictionMode"].max() == 0 and d["frictionMode"].min() == 0 and drift < 1e-6 and abs(d["slipRate"]).max() < 1e-8 and d["T_line"].min() > 0
    return ok, max(errs.values()), drift, P, p, d
ok, e, dr, P, p, d = stick_case("base")
check("baseline_vs_oracle", ok, f"max err {e:.2e}, energy drift {dr:.1e}, a_p {P['ap']:+.4f}, alpha {P['alpha']:+.4f}, f {P['f']:.3f}")

# 2. special case Ro = 2r: closed form (m-M) g sin(theta) r / (J + (m+M) r^2), reversal at m = M independent of J and theta
tb = []
for J in (0.01, 0.045, 0.2):
    for th in (15, 30, 50):
        for ratio in (0.5, 0.8, 1.0, 1.25, 2.0):
            Mv = 1.5; mv = ratio * Mv
            p_, r = run(f"tb_{J}_{th}_{ratio}", mu_s=10.0, mu_k=9.0, J=J, theta=math.radians(th), m=mv, M=Mv, r=0.15, Ro=0.30)
            alpha_tb = (mv - Mv) * 9.81 * math.sin(math.radians(th)) * 0.15 / (J + (mv + Mv) * 0.15**2)
            a_p_tb = -0.15 * alpha_tb
            tb.append((rel(-r.data["alpha_sim"][-1], alpha_tb) if ratio != 1.0 else abs(r.data["alpha_sim"][-1]),
                       abs(r.data["a_p"][-1] - a_p_tb),
                       np.sign(r.data["a_p"][-1]) == -np.sign(ratio - 1.0) if ratio != 1.0 else abs(r.data["a_p"][-1]) < 1e-9))
check("special_case_Ro_2r_grid_45cases", all(t[0] < 1e-8 and t[1] < 1e-8 and t[2] for t in tb), f"max rel err alpha {max(t[0] for t in tb):.1e}, max |da_p| {max(t[1] for t in tb):.1e}")

# 3. general radii: reversal at m/M = (Ro-r)/r
rev = []
for (rr, RR) in ((0.10, 0.30), (0.15, 0.30), (0.20, 0.30), (0.12, 0.45)):
    crit = (RR - rr) / rr; Mv = 1.5
    sg = []
    for fac in (0.98, 1.0, 1.02):
        p_, r = run(f"rev_{rr}_{RR}_{fac}", mu_s=10.0, mu_k=9.0, r=rr, Ro=RR, m=crit*Mv*fac, M=Mv)
        sg.append(r.data["a_p"][-1])
    rev.append((crit, sg, sg[0] > 0 and sg[2] < 0 and abs(sg[1]) < 1e-9))
check("plank_reversal_ratio_(Ro-r)/r", all(x[2] for x in rev), "; ".join(f"r={x[0]:.3f}: a_p(-2%,0,+2%)=({x[1][0]:+.3f},{x[1][1]:+.1e},{x[1][2]:+.3f})" for x in rev))

# 4. 24 random stick points vs oracle (all five parameter families varied)
random.seed(7); worst = 0; cnt = 0; bad = []
for i in range(24):
    rr = random.uniform(0.08, 0.25); RR = rr * random.uniform(1.3, 3.0)
    ov = dict(r=rr, Ro=RR, m=random.uniform(0.8, 4), M=random.uniform(0.5, 4), J=random.uniform(0.01, 0.2),
              theta=math.radians(random.uniform(10, 60)))
    # keep inside the finite plank / wall guards
    try:
        ok, e, dr, P, p, d = stick_case(f"rnd{i}", tol=1e-7, **ov)
    except AssertionError as ex:
        bad.append((i, "run failed")); continue
    cnt += 1; worst = max(worst, e)
    if not ok: bad.append((i, e))
check("random_24_points_vs_oracle", cnt >= 20 and not bad, f"{cnt} completed, worst abs err {worst:.1e}, bad {bad}")

# 5. rolling admissibility: stick/slip boundary at mu_min (mu_s = mu_k = mu)
adm = []
for ov in (dict(), dict(theta=math.radians(45)), dict(r=0.1, Ro=0.3, m=3.0), dict(M=3.0, J=0.1)):
    p0 = {**BASE, **ov}
    ratio = (p0["M"]/p0["m"]) * math.tan(p0["theta"]) * (p0["J"] + p0["m"]*p0["r"]*p0["Ro"]) / (p0["J"] + p0["m"]*p0["r"]**2 + p0["M"]*(p0["Ro"]-p0["r"])**2)
    P = oracle.predict(**p0); mu_or = P["f"] / (p0["m"] * p0["g"] * math.cos(p0["theta"]))
    out = []
    for fac in (0.97, 1.03):
        try:
            _, r = run(f"adm_{len(adm)}_{fac}", mu_s=fac*mu_or, mu_k=fac*mu_or, **ov); out.append(r)
        except AssertionError as e:
            out.append(None)
    stuck = out[1] is not None and out[1].data["frictionMode"].max() == 0 and abs(out[1].data["slipRate"]).max() < 1e-8
    slips = out[0] is not None and abs(out[0].data["slipRate"][-1]) > 1e-3
    adm.append((abs(ratio - mu_or) < 1e-12, stuck, slips, mu_or))
check("admissibility_boundary_mu_min", all(all(a[:3]) for a in adm), "; ".join(f"mu_min={a[3]:.4f} formula_match={a[0]} stick_above={a[1]} slip_below={a[2]}" for a in adm))

# 6. slip regime vs kinetic-friction oracle (mu_s = mu_k below mu_min); native friction picks the direction
sl = []
for ov in (dict(mu_s=0.25, mu_k=0.25), dict(mu_s=0.40, mu_k=0.30), dict(mu_s=0.30, mu_k=0.10, theta=math.radians(40)), dict(mu_s=0.2, mu_k=0.15, M=3.0, m=1.5)):
    p0 = {**BASE, **ov}
    P = oracle.slip_predict(ov["mu_k"], **{k: p0[k] for k in ("m","M","J","r","Ro","g","theta")})
    _, r = run(f"slip_{len(sl)}", **ov); d = r.data
    ea = abs(d["a_p"][-1] - P["ap"]); eb = abs(d["a_c"][-1] - P["ac"]); ec = abs(d["alpha_sim"][-1] + P["alpha"])
    ef = abs(abs(d["f_plank"][-1]) - ov["mu_k"] * p0["m"] * p0["g"] * math.cos(p0["theta"]))
    drift = abs(d["E_tot"] - d["E_tot"][0]).max()
    sl.append((max(ea, eb, ec, ef) < 1e-7, d["frictionMode"][-1], drift, d["E_diss"][-1], d["slipRate"][-1]))
check("slip_regime_vs_kinetic_oracle", all(s[0] and s[2] < 1e-6 and s[3] > 0 and s[1] != 0 for s in sl), "; ".join(f"mode {int(s[1])} slip {s[4]:+.3f} m/s heat {s[3]:.3f} J drift {s[2]:.0e}" for s in sl))

# 7. static > kinetic: holds (stuck) while mu_s above requirement even though mu_k is below it
_, r = run("static_hold", mu_s=1.1 * 0.4723774929733302, mu_k=0.5 * 0.4723774929733302)
check("static_peak_holds_below_mu_k_requirement", r.data["frictionMode"].max() == 0 and abs(r.data["slipRate"]).max() < 1e-8, "mu_s 10% above need, mu_k at half of need: stays rolling")
_, r = run("static_break", mu_s=0.9 * 0.4723774929733302, mu_k=0.5 * 0.4723774929733302)
check("breakaway_when_mu_s_below_need", abs(r.data["slipRate"][-1]) > 1e-3, f"slip {r.data['slipRate'][-1]:+.3f} m/s")


# 8. slip-regime plank reversal: a_p = g sin(th) - mu_k (m/M) g cos(th)  ->  plank ascends iff tan(th) < mu_k m/M
th = math.radians(30); crit = math.tan(th) * 1.5 / 2.0   # mu_k at which a_p = 0 for m=2, M=1.5
sg = []
for fac in (0.97, 1.0, 1.03):
    _, r = run(f"slipflip_{fac}", mu_s=crit*fac, mu_k=crit*fac); sg.append(r.data["a_p"][-1])
check("slip_regime_plank_reversal_tan(theta)=mu_k*m/M", sg[0] > 0 and sg[2] < 0 and abs(sg[1]) < 1e-7, f"mu_k={crit:.4f}: a_p(-3%,0,+3%)=({sg[0]:+.3f},{sg[1]:+.1e},{sg[2]:+.3f})")

# 9. line tension positive (taut) in every stick case, and negative control: the oracle must NOT agree with a corrupted sim
p_, r = run("tension", mu_s=10.0, mu_k=9.0)
check("line_taut_T>0", r.data["T_line"].min() > 0, f"T = {r.data['T_line'][-1]:.3f} N")
Pbad = oracle.predict(**{**BASE, "m": BASE["m"] * 1.05})
check("negative_control_oracle_detects_5pct_mass_error", abs(r.data["a_p"][-1] - Pbad["ap"]) > 1e-3, f"|da_p|={abs(r.data['a_p'][-1]-Pbad['ap']):.3f}")

(HERE / "results.json").write_text(json.dumps(res, indent=1))
print("FAILED:", fails if fails else "none")
