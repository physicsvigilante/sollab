"""Investigation figures: closed-form curves (validated in verify.py) overlaid with native simulation points."""
import sys, math
from pathlib import Path
import numpy as np, json
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; sys.path.insert(0, str(REPO / "tools")); sys.path.insert(0, str(HERE))
from native_run import build_models
b = build_models("SpoolOnPlank", [HERE / "SpoolOnPlank.mo"], out=HERE / ".build", stop=0.5, intervals=250)
B = dict(theta=math.radians(30), m=2.0, M=1.5, J=0.045, r=0.15, Ro=0.30, g=9.81)
out = {"pts": {}, "ts": {}}
M = 1.5
for (r, Ro) in ((0.10, 0.30), (0.15, 0.30), (0.20, 0.30)):
    out["pts"][f"{r}"] = [[m, b.run(f"fa{r}{m}", params=dict(r=r, Ro=Ro, m=m*M, M=M, mu_s=10.0, mu_k=9.0), observables=["a_p"]).data["a_p"][-1]] for m in (0.5, 1.0, 2.0, 3.5)]
for lab, ov in (("roll", dict(mu_s=1.2, mu_k=1.0)), ("slip", dict(mu_s=0.40, mu_k=0.30))):
    rr = b.run("ts" + lab, params=ov, observables=["v_p", "v_c", "slipRate", "E_kin", "E_pot", "E_diss", "E_tot"])
    out["ts"][lab] = {"t": rr.time.tolist(), **{k: v.tolist() for k, v in rr.data.items()}}
json.dump(out, open(HERE / ".build" / "figdata.json", "w"))
print("data ok")
