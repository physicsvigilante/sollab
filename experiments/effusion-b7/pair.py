from native import run, out, metrics, np, json
from scipy.integrate import solve_ivp
from scipy.special import gammaincc

R = 8.31446261815324
M = 0.004002602
for tag, kw in [
    ("balance", {}),
    ("uphill", dict(ratio=0.375)),
    ("equilibrium", dict(hot=300, ratio=1, theta=900)),
    ("sameT", dict(hot=300, ratio=2)),
    ("narrow", dict(hot=300, ratio=2, theta=900)),
    ("mirror", dict(hot=300, cold=1200, ratio=2)),
    ("unequal", dict(scaleV=3, ratio=0.375)),
    ("mild", dict(theta=300)),
    ("medium", dict(theta=900)),
    ("high", dict(theta=1800)),
    ("maxbar", dict(theta=3600)),
    ("double", dict(area=2e-8)),
    ("pressure", dict(ratio=0.25)),
    ("isolated", dict(theta=1800, ratio=0.375, scaleV=0.25)),
]:
    t, y, m = run("Pair", tag, 30, 0.02, **kw)
    V = np.array([kw.get("scaleV", 1), 1]) * 1e-5
    ni = V * np.array([kw.get("ratio", 0.5), 1])
    Ti = np.array([kw.get("hot", 1200), kw.get("cold", 300)])
    N = ni.sum()
    U = 1.5 * R * (ni @ Ti)

    def rates(x):
        n = np.array([x[0], 1 - x[0]]) * N
        T = np.array([x[1], 1 - x[1]]) * U / (1.5 * R * n)
        a = kw.get("theta", 0) / T
        f = kw.get("area", 1e-8) * n / V * np.sqrt(R * T / (2 * np.pi * M))
        return n, T, f * gammaincc(2, a), 2 * R * T * f * gammaincc(3, a)

    def rhs(t, x):
        n, T, j, e = rates(x)
        return [(j[1] - j[0]) / N, (e[1] - e[0]) / U]

    sol = solve_ivp(
        rhs,
        (0, 30),
        [ni[0] / N, 1.5 * R * ni[0] * Ti[0] / U],
        method="DOP853",
        max_step=0.1,
        rtol=2e-13,
        atol=1e-14,
        dense_output=True,
    )
    assert sol.success
    n, T, j, e = [np.array(a).T for a in zip(*(rates(x) for x in sol.sol(t).T))]

    def arr(k):
        return np.array([y(k + "[1]"), y(k + "[2]")])

    def err(a):
        return float(abs(a).max())

    entropy = lambda n, T: R * (
        n * (1.5 * np.log(T / 300) - np.log(n / V[:, None]))
    ).sum(axis=0)
    ds = entropy(arr("n"), arr("T")) - entropy(ni[:, None], Ti[:, None])[0]
    m.update(
        params=kw,
        dT=err(T - arr("T")),
        dn=err(n - arr("n")),
        dj=err(j - arr("j")),
        de=err(e - arr("e")),
        dN=err(arr("n").sum(axis=0) - N),
        dU=err(1.5 * R * (arr("n") * arr("T")).sum(axis=0) - U),
        vessel=err(y("cell[1].U") + y("cell[2].U") - U),
        dS=err(ds - y("Sgen")),
        minSigma=float(y("sigma").min()),
        minStep=float(np.diff(ds).min()),
        start=[y(k)[0] for k in ["Jn", "Je", "sigma"]],
        T30=list(arr("T")[:, -1]),
        minGap=float((arr("T")[0] - arr("T")[1]).min()),
        minEnergy=float(y("Je").min()),
        entropy30=ds[-1],
        eqT=U / (1.5 * R * N),
    )
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False))
    assert err(y("correction[1].Q_flow") + y("correction[2].Q_flow")) < 1e-13
for k, m in metrics.items():
    if "refused" in m:
        continue
    assert m["dT"] < 1e-4 and m["dn"] < 1e-11 and m["dj"] < 1e-11 and m["de"] < 1e-7
    assert (
        m["dN"] < 1e-11 and m["dU"] < 1e-11 and m["vessel"] < 1e-8 and m["dS"] < 1e-10
    )
    assert m["minSigma"] > -1e-15 and m["minStep"] > -1e-14
assert (
    abs(metrics["balance"]["start"][0]) < 1e-17
    and metrics["balance"]["start"][1] > 0.047
)
assert (
    metrics["equilibrium"]["dT"] < 1e-5
    and abs(metrics["equilibrium"]["entropy30"]) < 1e-14
)
