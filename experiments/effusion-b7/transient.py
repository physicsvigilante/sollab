from native import run, out, metrics, json

for tag, T in (("lower", 50.1), ("upper", 2499.0)):
    run(
        "Pair",
        tag,
        5,
        0.002,
        "Invalid transient gas temperature",
        hot=T,
        cold=T,
        ratio=2,
    )
    log = (out / (tag + ".log")).read_text()
    assert "LOG_ASSERT" in log and "| error" in log
(out / "metrics.json").write_text(json.dumps(metrics, indent=2))
