from native import run, out, metrics, np, json

for name, params in [
    ("Probe", [dict(c=-1), dict(T=0), dict(area=0), dict(molarMass=0), dict(theta=-1)]),
    (
        "Pair",
        [
            dict(theta=3601),
            dict(scaleV=0),
            dict(scaleV=-1),
            dict(ratio=0),
            dict(cold=40),
            dict(hot=2600),
            dict(theta=-1),
            dict(area=0),
        ],
    ),
    (
        "Mixture",
        [
            dict(fraction=0),
            dict(fraction=1),
            dict(bathG=-1),
            dict(theta=-1),
            dict(theta=3601),
        ],
    ),
]:
    for i, p in enumerate(params):
        tag = name + str(i)
        run(name, tag, 1, 0.02, "Invalid", **p)
        assert "LOG_ASSERT" in (out / (tag + ".log")).read_text()
(out / "metrics.json").write_text(json.dumps(metrics, indent=2))
