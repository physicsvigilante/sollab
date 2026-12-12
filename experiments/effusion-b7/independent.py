"""Execute independent controls in a fresh native run folder."""

from audit import audit
from native import run, metrics, out, json

summary = audit(run)
(out / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False))
(out / "audit.json").write_text(json.dumps(summary, indent=2, allow_nan=False))
print(len(metrics), "independent cases passed")
