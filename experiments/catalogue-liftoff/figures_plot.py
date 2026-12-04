"""Lift-off figures: closed forms (validated in verify.py) with native points. System python (matplotlib)."""
import json, math
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent; d = json.load(open(HERE / ".build" / "figdata.json"))
mA, mB, L, g = .32, .32, .4, 10.
def cf(k, mb=mB):
    c = 1 - mA * g / (k * L); dL = L * (1 / c - 1); x = L * math.sqrt(1 / c**2 - 1); return x, math.sqrt(max(0, (2 * mb * g * x - k * dL**2) / (mA + mb))), k * dL**2 / (2 * g * x)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4)); FG = HERE / "figures"; FG.mkdir(exist_ok=True)
A = ax[0]; ks = np.linspace(8.5, 125, 200); A.plot(ks, [cf(k)[1] for k in ks], "C0", label="v* closed form"); A.plot(ks, [cf(k)[0] for k in ks], "C1", label="x* (m)")
p = np.array(d["k"]); A.plot(p[:, 0], p[:, 2], "C0o", mfc="none"); A.plot(p[:, 0], p[:, 1], "C1o", mfc="none"); A.axvline(mA * g / L, color="k", ls=":", label="k_c = m_A g/L")
A.set_xlabel("k (N/m)"); A.set_ylabel("lift-off speed (m/s) / distance (m)"); A.set_title("Lift-off point vs spring constant (o = native)"); A.legend(fontsize=8); A.set_ylim(0, 2.5)
A = ax[1]; g_ = np.array(d["grid"]); cm = {1: "C2", 0: "C3", -1: "0.6"}
for v, lab in ((1, "lifts off"), (0, "turns back first"), (-1, "k L <= m_A g: never")):
    s = g_[g_[:, 2] == v]; A.scatter(s[:, 0], s[:, 1], c=cm[v], label=lab, s=40)
kk = np.linspace(8.3, 95, 200); A.plot(kk, [cf(k)[2] for k in kk], "k", label="m_B,reach = k dL*^2/(2 g x*)"); A.axvline(mA * g / L, color="k", ls=":")
A.set_yscale("log"); A.set_xlabel("k (N/m)"); A.set_ylabel("m_B (kg)"); A.set_title("Regime map (native runs)"); A.legend(fontsize=7)
A = ax[2]; s = d["ts"]; t = np.array(s["t"]); A.plot(t, s["N_table"], label="N on A (N)"); A.plot(t, s["v"], label="v (m/s)"); A.plot(t, s["T_line"], label="line tension (N)")
A.set_xlabel("t (s)"); A.set_title("Baseline run ends at N = 0"); A.legend(fontsize=8); A.axhline(0, color="k", lw=.5)
fig.tight_layout(); fig.savefig(FG / "liftoff_investigation.png", dpi=130); print("saved")
