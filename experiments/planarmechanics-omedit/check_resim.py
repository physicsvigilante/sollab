"""Compare two SollabPendulum results: L, rod length, and period vs the exact pendulum period."""
import sys
import numpy as np
from scipy.io import loadmat
from scipy.special import ellipk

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

def period(t, phi):
    # times of downward zero crossings of phi (phi>0 -> phi<0), linearly interpolated
    i = np.where((phi[:-1] > 0) & (phi[1:] <= 0))[0]
    tc = t[i] - phi[i] * (t[i + 1] - t[i]) / (phi[i + 1] - phi[i])
    return np.mean(np.diff(tc))

g, a0 = 9.81, np.pi / 6
out = []
for path in sys.argv[1:]:
    v = load(path)
    L, rod = float(v("L")), float(v("rod.l"))
    T = period(v("time"), v("hinge.phi"))
    Texact = 4 * np.sqrt(L / g) * ellipk(np.sin(a0 / 2) ** 2)
    out.append((L, T))
    print(f"{path.split('/')[-1]}: L={L} rod.l={rod} period={T:.6f}s exact={Texact:.6f}s relerr={(T-Texact)/Texact:.2e}")
if len(out) == 2:
    (L1, T1), (L2, T2) = out
    print(f"period ratio={T2/T1:.6f} sqrt(L2/L1)={np.sqrt(L2/L1):.6f}")
