"""Recompute the independent quadratures and reversal controls from saved native runs."""

from pathlib import Path
import sys, json, hashlib
import numpy as np
from scipy.io import loadmat
from audit import audit

if not __debug__ or not sys.argv[1].isalnum():
    raise ValueError("Use python -B replay_audit.py BUILD")
here = Path(__file__).resolve().parent
record = {"audit_sha256": hashlib.sha256((here / "audit.py").read_bytes()).hexdigest()}
for label in ("qa", "qb"):
    folder = here / "results" / sys.argv[1] / label
    metrics = {}

    def saved(name, tag, end, step, refuse="", **params):
        assert not refuse and tag not in metrics
        log = (folder / (tag + ".log")).read_text()
        assert "LOG_SUCCESS" in log and "LOG_ASSERT" not in log
        d = loadmat(folder / (tag + ".mat"), chars_as_strings=False)
        names = ["".join(a).strip() for a in d["name"].T]
        t = d["data_2"][0]
        assert t.dtype == np.float64 and np.isfinite(d["data_2"]).all()
        assert t[0] == 0 and abs(t[-1] - end) < 1e-9 and np.all(np.diff(t) >= 0)

        def y(key):
            table, i = d["dataInfo"][:2, names.index(key)]
            v = np.sign(i) * d["data_" + str(table)][abs(i) - 1]
            return v if table == 2 else np.full_like(t, v[0])

        for k, v in params.items():
            assert np.isclose(y(k)[0], v, rtol=1e-13, atol=0), (tag, k)
        metrics[tag] = {"rows": len(t)}
        return t, y, metrics[tag]

    summary = audit(saved)
    assert len(metrics) == 15 and summary == json.loads(
        (folder / "audit.json").read_text()
    )
    assert metrics == json.loads((folder / "metrics.json").read_text())
    print(label, len(metrics), sum(x["rows"] for x in metrics.values()))
    record[label] = summary
path = here / "release-audit.json"
if sys.argv[2:] == ["--write"]:
    with path.open("x") as f:
        json.dump(record, f, indent=2, allow_nan=False)
else:
    assert record == json.loads(path.read_text())
