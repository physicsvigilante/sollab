import json, sys
from replay import call, here, replay
if not __debug__:
    raise RuntimeError("Acceptance requires assertions")
import math
out=here/'results'/sys.argv[1]
out.mkdir(parents=True)
def save(name,d):
    (out/(name+'.json')).write_text(json.dumps(d,indent=2))
for name in ['piston','fog']:
    r=replay(name)
    assert r['play']['playing'] and r['play']['repeat']
    t=14 if name=='piston' else .331
    call('control',play=False,time=t)
    z=call('plot',action='status')
    q=call('query',variables=list(z['values']),times=[t])
    assert z['runId']==q['runId']==r['current']['runId']
    for n,v in z['values'].items():
        assert math.isclose(v,q['results'][n]['atTimesList'][0]['value'],abs_tol=1e-8)
    for values,ref in [(z['values'],False),(z['referenceValues'],True)]:
        if name=='piston':
            assert abs(values['dissipated[2]']-7)<.001
            assert abs(values['displacementMm[1]']-14.56)<.01 and abs(values['displacementMm[2]'])<.01
        else:
            assert abs(values['warmPercent']-33.1)<1e-6
            assert abs(q['results']['condensateMg']['max']-83.48)<.02
            if not ref:assert abs(values['condensateMg']-83.48)<.02
    if name=='fog':
        assert abs(r['baseline']['results']['condensateMg']['max']-889.37)<.02
        call('control',time=.5)
        equal=call('plot',action='status')
        assert abs(equal['values']['condensateMg'])<.001 and abs(equal['referenceValues']['condensateMg']-792.45)<.02
        r['equalFlows']=equal
    r.update(query=q,sample=z)
    print(name,z['values'],z['referenceValues'],flush=True)
    save(name,r)
base=call('load',className='Sollab.Examples.ThermalFluid.Rise',stopTime=60,stepSize=.01,tolerance=1e-9)
call('control',play=False)
for name,angle,density in [('wet',0,1000),('partial',math.pi/3,1000),('dense',0,1200)]:
    params=dict(radius=.0002,sigma=.075,gravity=10,theta=angle,density=density,pickup=.75,viscosity=.0011)
    r=call('set_params',variables=params)
    assert r['verifiedOverrides']==params and r['modelGen']==base['modelGen'] and r['browserAck']['incremental']
    call('camera',frame='stationary',view='side',zoom=1.4)
    q=call('query',variables=['tube.h','tube.equilibrium','tube.entrance'],times=[60])
    assert q['runId']==r['runId']==r['browserAck']['runId'] and not r['browserAck']['incompleteScene']
    h=q['results']['tube.h']['end']
    assert abs(h-.15*math.cos(angle)/(.0002*density*10))<2e-6
    assert abs(q['results']['tube.entrance']['end']-.0002)<1e-12
    print(name,h,flush=True)
    save(name,dict(load=r,query=q))
