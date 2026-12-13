"""Recompute the independent Maxwellian quadratures and cross-effects from saved native runs."""

from pathlib import Path
import sys, json, hashlib
import numpy as np
from scipy.io import loadmat
from audit import audit

if not __debug__ or not sys.argv[1].isalnum():
    raise ValueError("Use python -B replay_audit.py BUILD")
here = Path(__file__).resolve().parent
record = {"audit_sha256": hashlib.sha256((here / "audit.py").read_bytes()).hexdigest()}
for label in ("qa1", "qb1"):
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
    assert len(metrics) == 23 and summary == json.loads(
        (folder / "audit.json").read_text()
    )
    assert metrics == json.loads((folder / "metrics.json").read_text())
    print(label, len(metrics), sum(x["rows"] for x in metrics.values()))
    record[label] = summary
folder = here / "results" / sys.argv[1] / "response"
metrics = {}
for i,mass in enumerate([.004002602,.131293]):
    b = np.sqrt(8.31446261815324*300/mass)
    for j,eps in enumerate([1e-4,1e-7]):
        key = f'm{i}step{j}'
        for name,x,d in [('in',eps,0),('out',-eps,0),('hot',0,eps),('cold',0,-eps),
                         ('both',eps,eps),('opposed',eps,-eps)]:
            _,y,m=saved('Probe',key+name,.01,.005,p=.05,T=300,Tw=300*(1+d),
                        molarMass=mass,A=1e-8,u=b*x,alpha=.63)
            m.update(extra=y('extra')[0],heat=y('heat')[0],production=y('production')[0])
            assert m['production']>0
        thermal=(metrics[key+'hot']['extra']-metrics[key+'cold']['extra'])/(2*eps*5e-10)
        mechanical=(metrics[key+'in']['heat']-metrics[key+'out']['heat'])/(2*eps*5e-10*b)
        assert max(abs(thermal-.1575),abs(mechanical-.1575))<1e-8
raw=json.loads((folder/'metrics.json').read_text())
assert set(raw)==set(metrics)
for tag,m in metrics.items():
    assert all(raw[tag][k]==v for k,v in m.items())
record['response']=raw
print('response',len(metrics),sum(m['rows'] for m in metrics.values()))
path = here / "independent-evidence.json"
if sys.argv[2:] == ["--write"]:
    with path.open("x") as f:
        json.dump(record, f, indent=2, allow_nan=False)
else:
    assert record == json.loads(path.read_text())
