from native import run, out, metrics, np, json
from scipy.integrate import solve_ivp
from scipy.special import gammaincc

R = 8.31446261815324
M = 0.004002602
N = 1e-5
V = 1e-5
A = 1e-8
T0 = 300
E = 1.5 * R * T0 * N
for tag, params in [
    ("strong", dict(bathG=0.002)),
    ("base", {}),
    ("mirror", dict(fraction=0.2)),
    ("same", dict(fraction=0.5)),
    ("thermal", dict(bathG=0.0001)),
    ("sieve", dict(theta=900)),
    ("filter", dict(theta=300)),
    ("weak", dict(theta=1800)),
]:
    t, y, m = run("Mixture", tag, 60, 0.02, **params)
    a = params.get("fraction", 0.8)
    mm = np.array([M, 0.039948])
    g = params.get("bathG", 0)

    def fields(z):
        c = np.array([z[:2], 1 - z[:2]])
        T = z[2:4] * T0 / c.sum(axis=1)
        return c, T

    def rhs(time, z):
        c, T = fields(z)
        x = params.get("theta", 0) / T
        f = c * (A / V) * np.sqrt(R * T[:, None] / (2 * np.pi * mm))
        j = f * gammaincc(2, x[:, None])
        q = np.sum(f, axis=1) * 2 * R * T * N / E * gammaincc(3, x)
        return np.r_[j[1] - j[0], q[::-1] - q + g * (T0 - T) / E, g * (T0 - T) / E]

    sol = solve_ivp(
        rhs,
        [0, 60],
        [a, 1 - a, 1, 1, 0, 0],
        method="DOP853",
        dense_output=True,
        rtol=3e-13,
        atol=1e-14,
    )
    assert sol.success
    c, T = fields(sol.sol(t))
    n = np.array([[y(f"n[{i},{k}]") for k in [1, 2]] for i in [1, 2]])
    temp = np.array([y("T[1]"), y("T[2]")])
    q = y("heat[1]") + y("heat[2]")
    assert n.min() > 0
    S = (
        R * (n * (1.5 * np.log(temp[:, None, :] / T0) - np.log(n / N))).sum(axis=(0, 1))
        - q / T0
    )
    gap = temp[1] - temp[0]
    idx = np.argmax(abs(gap))
    m.update(
        params=params,
        peak=gap[idx],
        at=t[idx],
        end=gap[-1],
        entropy=S[-1] - S[0],
        dT=abs(T - temp).max(),
        dn=abs(c * N - n).max(),
        dN=abs(n.sum(axis=0) - N).max(),
        dU=abs(y("U[1]") + y("U[2]") - 2 * E - q).max(),
        minStep=np.diff(S).min(),
    )
    m["dHeat"] = max(max(abs(y(f"heat[{i}]") - E * sol.sol(t)[3 + i])) for i in [1, 2])
    m["dS"] = max(abs(y("Sgen") - (S - S[0])))
    m["minSigma"] = min(y("sigma"))
    assert max(abs(y("deltaT") - gap)) < 1e-11
    assert max(abs(y("correction[1].Q_flow") + y("correction[2].Q_flow"))) < 1e-13
    if tag in ("base", "sieve"):
        k = np.where((gap[:-1] > 0) & (gap[1:] < 0))[0][0]
        m["reversal"] = t[k] - gap[k] * (t[k + 1] - t[k]) / (gap[k + 1] - gap[k])
        assert abs(m["reversal"] - dict(base=4.845209, sieve=36.292585)[tag]) < 0.001
    assert m["dHeat"] < 1e-9 and m["dS"] < 1e-10 and m["minSigma"] > -1e-15
    assert (
        m["dT"] < 1e-4
        and m["dn"] < 1e-11
        and m["dN"] < 1e-11
        and m["dU"] < 1e-9
        and m["minStep"] > -1e-13
    )
    if tag == "same":
        assert abs(m["peak"]) < 1e-6
    if tag == "mirror":
        assert abs(m["peak"] + metrics["base"]["peak"]) < 1e-6
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False))
