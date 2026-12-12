import json, sys
from replay import call, here, replay
if not __debug__:
    raise RuntimeError("Acceptance requires assertions")
r=replay('ring')
call('control',play=False,time=12)
q=call('query',variables=['plain.h','annulus.h'],times=[.05,.2,.5,1,12])
s=call('plot',action='status')
assert q['runId']==s['runId']==r['current']['runId']
for ref,gap in [(s['values'],.00035),(s['referenceValues'],.00025)]:
    assert abs(ref['annulus.h']-.146/(9810*gap))<1e-6
    assert abs(ref['plain.h']-.146/9.81)<1e-6
print(q['results']['annulus.h']['atTimes'])
print(r['baseline']['results']['annulus.h']['end'],s['values'])
out=here/'results'/sys.argv[1]
(out/'ring.json').write_text(json.dumps(dict(**r,sample=s,query=q),indent=2))
