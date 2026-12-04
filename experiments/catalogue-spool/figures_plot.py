"""Plot investigation figures from figdata.json (closed forms validated in verify.py + native sim points). Run with system python (matplotlib)."""
import json, math
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent
d = json.load(open(HERE / ".build" / "figdata.json"))
B = dict(theta=math.radians(30), m=2.0, M=1.5, J=0.045, r=0.15, Ro=0.30)
def D(m, M, J, r, Ro): return J + m*r*r + M*(Ro-r)**2
def a_p(m, M, J, r, Ro, th): return -(Ro-r) * 9.81*math.sin(th)*(m*r - M*(Ro-r))/D(m, M, J, r, Ro)
def mu_min(m, M, J, r, Ro, th): return (M/m)*math.tan(th)*(J+m*r*Ro)/D(m, M, J, r, Ro)
fig, ax = plt.subplots(2, 2, figsize=(11, 8)); FG = HERE / "figures"; FG.mkdir(exist_ok=True)
M = 1.5; x = np.linspace(0.2, 4, 200); A = ax[0, 0]
for (r, c) in ((0.10, "C0"), (0.15, "C1"), (0.20, "C2")):
    Ro = 0.30
    A.plot(x, [a_p(m*M, M, B["J"], r, Ro, B["theta"]) for m in x], c, label=f"r/Ro={r/Ro:.2f} (reversal at m/M={(Ro-r)/r:.1f})")
    p = np.array(d["pts"][str(r)]); A.plot(p[:, 0], p[:, 1], c + "o", mfc="none")
A.axhline(0, color="k", lw=.5); A.set_xlabel("m/M"); A.set_ylabel("plank acceleration down-slope (m/s^2)"); A.set_title("Plank reversal: m r = M (Ro - r)   (o = native sim)"); A.legend(fontsize=8)
A = ax[0, 1]
for th, c in ((20, "C0"), (30, "C1"), (45, "C2")):
    A.plot(x, [mu_min(m*M, M, B["J"], .15, .30, math.radians(th)) for m in x], c, label=f"theta={th} deg")
A.set_xlabel("m/M"); A.set_ylabel("mu_s needed for pure rolling"); A.set_title("Rolling admissibility  mu_min=(M/m)tan(th)(J+m r Ro)/D"); A.legend(fontsize=8)
A = ax[1, 0]
for lab, c, name in (("roll", "C0", "rolling mu=1.2"), ("slip", "C3", "slipping mu_s=0.40, mu_k=0.30")):
    s = d["ts"][lab]; t = np.array(s["t"])
    A.plot(t, s["v_p"], c, label="plank v, " + name); A.plot(t, s["v_c"], c + "--", label="spool centre v"); A.plot(t, s["slipRate"], c + ":", label="contact slip")
A.set_xlabel("t (s)"); A.set_ylabel("velocity down-slope (m/s)"); A.set_title("Native friction decides stick/slip"); A.legend(fontsize=7)
A = ax[1, 1]; s = d["ts"]["slip"]; t = np.array(s["t"])
for k in ("E_kin", "E_pot", "E_diss"): A.plot(t, np.array(s[k]) - s[k][0], label=k + " change")
A.plot(t, np.array(s["E_tot"]) - s["E_tot"][0], "k--", label="E_kin+E_pot+E_diss")
A.set_xlabel("t (s)"); A.set_ylabel("J"); A.set_title("Energy ledger, slipping run"); A.legend(fontsize=8)
fig.tight_layout(); fig.savefig(FG / "spool_investigation.png", dpi=130); print("saved")
