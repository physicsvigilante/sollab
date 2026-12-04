"""Collect native lift-off data (tool-env python); plot with figures_plot.py (system python)."""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models
b = build_models("SpringPulleyLiftoff", [HERE / "SpringPulleyLiftoff.mo"], out=HERE / ".build", stop=2.0, intervals=2000)
out = {"k": [], "ts": None}
for k in (20, 30, 40, 60, 80, 120):
    r = b.run(f"k{k}", params=dict(k=float(k), x_pulley=6.0), observables=["x", "v"], event="lifted off")
    out["k"].append([k, r.data["x"][-1], r.data["v"][-1], r.stop_time])
r = b.run("ts", observables=["x", "v", "N_table", "T_line", "E_kin", "E_pot", "E_spring"], event="lifted off")
out["ts"] = {"t": r.time.tolist(), **{n: v.tolist() for n, v in r.data.items()}}
# regime map: lift-off (1) / turn-back (0) / no lift-off possible (-1) for a grid in (k, m_B), x_pulley widened
grid = []
for k in (6, 8, 10, 15, 20, 30, 40, 60, 90):
    for mB in (0.02, 0.05, 0.1, 0.2, 0.35, 0.6, 1.0):
        P = dict(k=float(k), m_B=mB, x_pulley=6.0)
        try:
            b.run(f"g{k}_{mB}", params=P, observables=["x"], event="lifted off"); grid.append([k, mB, 1]); continue
        except AssertionError:
            pass
        try:
            rr = b.run(f"g{k}_{mB}", params=P, observables=["x", "xStar"])
            grid.append([k, mB, -1 if k <= 8 else (0 if rr.data["x"].max() < rr.data["xStar"][0] else None)])
        except AssertionError:
            grid.append([k, mB, -1 if k <= 8 else None])
grid = [g for g in grid if g[2] is not None]
out["grid"] = grid
json.dump(out, open(HERE / ".build" / "figdata.json", "w")); print("ok")
