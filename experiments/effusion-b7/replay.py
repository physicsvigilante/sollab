"""Verify original native files offline and compare with the compact checked record."""

from pathlib import Path
import json, sys, hashlib
import numpy as np
from scipy.io import loadmat

here = Path(__file__).resolve().parent
repo = here.parents[1]
assert __debug__ and sys.argv[1].isalnum()
root = here / "results" / sys.argv[1]


def read(path):
    return json.loads(path.read_text())


manifest = read(root / "sources.json")
for name, digest in manifest.items():
    p = (repo if "/" in name else here) / name
    assert hashlib.sha256(p.read_bytes()).hexdigest() == digest, name
record = {
    "models": {
        k: h
        for k, h in manifest.items()
        if k.endswith(("Effusion.mo", "molecularFlux.mo", "Probe.mo", "Shifted.mo"))
    },
    "runs": {},
}
for suite in ["pair", "mixture", "datum", "guards"]:
    for level in ["base", "tight"]:
        folder = root / (suite + level)
        summary = read(folder / "metrics.json")
        assert len(summary) == dict(pair=14, mixture=8, datum=4, guards=18)[suite]
        for tag, case in summary.items():
            log = (folder / (tag + ".log")).read_text()
            if suite == "guards":
                assert "LOG_ASSERT" in log and "| error" in log and "Invalid" in log
                continue
            assert "LOG_SUCCESS" in log
            d = loadmat(folder / (tag + ".mat"), chars_as_strings=False)
            names = ["".join(a).strip() for a in d["name"].T]

            def y(k):
                i, j = d["dataInfo"][:2, names.index(k)]
                return np.sign(j) * d["data_" + str(i)][abs(j) - 1]

            t = d["data_2"][0]
            assert (
                len(t) == case["rows"]
                and np.all(np.diff(t) >= 0)
                and t.dtype == np.float64
                and np.isfinite(d["data_2"]).all()
            )
            assert min(y("sigma")) >= -1e-15
            assert (
                max(abs(y("correction[1].Q_flow") + y("correction[2].Q_flow"))) < 1e-13
            )
            if suite == "mixture":
                gap = y("T[2]") - y("T[1]")
                assert (
                    max(abs(gap - y("deltaT"))) < 1e-11
                    and abs(gap[abs(gap).argmax()] - case["peak"]) < 1e-10
                )
                assert (
                    max(
                        abs(
                            y("U[1]")
                            + y("U[2]")
                            - y("heat[1]")
                            - y("heat[2]")
                            - 0.009 * 8.31446261815324
                        )
                    )
                    < 1e-9
                )
            else:
                total = y("cell[1].U") + y("cell[2].U")
                assert np.ptp(total) < 1e-8
                if suite == "pair":
                    assert abs(y("Je")[0] - case["start"][1]) < 1e-12
        record["runs"][folder.name] = summary
for level in ("low", "high"):
    folder = root / level
    for tag in ("lower", "upper"):
        log = (folder / (tag + ".log")).read_text()
        assert "Invalid transient gas temperature" in log and "| error" in log
    record["runs"][level] = read(folder / "metrics.json")
if (root / "packets/metrics.json").exists():
    record["packets"] = read(root / "packets/metrics.json")
print(
    len(manifest),
    "source hashes;",
    sum(c.get("rows", 0) for suite in record["runs"].values() for c in suite.values()),
    "native rows",
)
if sys.argv[2:] == ["--write"]:
    with (here / "release.json").open("x") as f:
        json.dump(record, f, indent=2, allow_nan=False)
else:
    assert record == read(here / "release.json")
