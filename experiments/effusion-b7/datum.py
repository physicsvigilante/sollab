"""Test enthalpy reference invariance and verify both original signed amounts."""

from native import run, out, metrics, np, json

R = 8.31446261815324
for tag, params in [("open", {}), ("filtered", dict(theta=1109.03549, ratio=0.375))]:
    t, a, _ = run("Pair", tag, 30, 0.02, **params)
    w, b, d = run("Shifted", tag + "Datum", 30, 0.02, **params)
    for key, limit in [
        ("T[1]", 1e-5),
        ("T[2]", 1e-5),
        ("Je", 1e-8),
        ("Jn", 1e-11),
        ("Sgen", 1e-10),
    ]:
        d[key] = float(max(abs(a(key) - np.interp(t, w, b(key)))))
        assert d[key] < limit
    for i in [1, 2]:
        key = f"cell[{i}].U"
        shift = 2.5 * R * 298.15 * b(f"n[{i}]")
        d[key] = float(max(abs(a(key) - np.interp(t, w, b(key) + shift))))
        assert d[key] < 1e-9
    print(d)
(out / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False))
