"""Absolute force, vanishing differences, vacuum, specular parity and guards."""
from native import np, run, metrics, json, out

b = np.sqrt(8.31446261815324 * 300 / .039948)
def sample(tag, **kw):
    t,y,m = run('Probe', tag, .01, .005, **kw)
    for key in ('total','extra','heat','production'):
        assert np.ptp(y(key)) == 0
        m[key] = y(key)[0]
    assert m['total'] >= 0 and m['production'] >= 0
    assert abs(m['total']-m['extra']-kw.get('p',1)*1e-8) < 1e-21
    return m

for a in (0,.5,1):
    j = str(int(2*a))
    vac = sample('vac'+j, p=0, Tw=1200, u=-750, alpha=a)
    assert all(v==0 for k,v in vac.items() if k!='rows')
    eq = sample('eq'+j, alpha=a)
    assert eq['extra']==eq['heat']==eq['production']==0
    hot = sample('hot'+j, Tw=1200, alpha=a)
    assert abs(hot['total']/1e-8-(1+.5*a))<1e-14
    assert abs(hot['heat']+a*6e-8*b/np.sqrt(2*np.pi))<1e-19
for i,z in enumerate([1e-17,1e-9,.5,4.999]):
    r,l = [sample(label+str(i),u=sign*b*z,alpha=0) for label,sign in [('pos',1),('neg',-1)]]
    assert r['extra']>0>l['extra'] and r['heat']==l['heat']==0
    assert abs((r['total']+l['total'])/2e-8-1-z*z)<1e-13
    if z<1e-8:
        assert abs((r['extra']-l['extra'])/(2e-8*z)-np.sqrt(8/np.pi))<1e-12
for name,value in [('T',0),('Tw',0),('molarMass',0),('p',-1),('A',0)]:
    run('Probe','bad'+name,.01,.005,'Invalid gas data',**{name:value})
for sign,tag in [(-1,'low'),(1,'high')]:
    run('Probe',tag+'Speed',.01,.005,'Invalid kinetic state',u=sign*5.001*b)
    run('Probe',tag+'Alpha',.01,.005,'Invalid face',alpha=.5+.51*sign)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
