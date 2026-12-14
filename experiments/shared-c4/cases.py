import json,sys
from native import run,out,metrics
fine=sys.argv[2]=='fine'
for tag,p in dict(external={},internal=dict(internal=1),c1=dict(dose=2,second=.01),partial=dict(internal=.5)).items():
    run('Load',tag,10,.01,**p)
for tag,p in dict(single={},same=dict(x2=.01),opposite=dict(x2=-.01),swap=dict(x1=0,x2=.01),
    cancel=dict(k=32.7),spring=dict(k=60),damped=dict(k=12,damping=1),deep=dict(x1=-.09),
    emerge=dict(x1=.09),fill=dict(extra=.001),drain=dict(extra=-.001)).items():
    run('Motion',tag,5,.001 if fine else .002,**p)
for tag,p in dict(cross={},neutral=dict(A=.24,b=.08,m1=4,m2=8,z1=.47,z2=.44,launch=0),
    mixed=dict(A=.24,b=.08,m1=4,m2=12,z1=7/15+.01,z2=5/12,launch=0)).items():
    run('Transfer',tag,2,.00025 if fine else .0005,**p)
for tag,p in dict(solo={},full=dict(z0=0),empty=dict(water=0)).items():
    run('Solo',tag,1,.005,**p)
for name,p in dict(crowd=dict(A=.01),negative=dict(V=-.01),badB=dict(B=-.01),height=dict(H=0),
    floor=dict(z=-.01),gravity=dict(g=0),density=dict(rho=0),spill=dict(rim=.1)).items():
    msg=('positive uncovered' if name in ('crowd','negative') else 'positive footprints' if name in ('badB','height','floor')
        else 'rim reached' if name=='spill' else 'Positive density')
    run('Guard',name,1,.01,refuse=msg,**p)
run('Motion','overflow',2,.002,refuse='rim reached',extra=.02)
run('Motion','negativeK',1,.002,refuse='Nonnegative coupling',k=-1)
if (out.parent/'Audit.exe').exists():
    from audit import audit
    audit(run)
(out/'metrics.json').write_text(json.dumps(metrics,allow_nan=False,indent=1))
print(len(metrics),'cases')
