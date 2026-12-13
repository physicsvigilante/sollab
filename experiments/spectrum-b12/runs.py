import native as n
import json
from cases import suite

if n.out.name=='bounds':
    from edges import suite
    suite(n.run)
elif n.out.name.startswith('audit'):
    from audit import audit
    audit(n.run)
else:
    suite(n.run)
(n.out/'metrics.json').write_text(json.dumps(n.metrics,indent=2,allow_nan=False))
