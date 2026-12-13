"""Shared simulation matrix for capture and read-only replay."""
import json
import numpy as np


def sweep(run):
    for model in ('Pulse','BarePulse'):
        for label,p in [('uniform',{}),('free',dict(load=0)),('step',dict(Z=4,load=4)),('shunt',dict(k=400,d=1))]:
            run(model,model+label,.30,.0005,**p)
    for model in ('Coarse','Refined'):
        for label,p in [('uniform',{}),('step',dict(Z=4,load=4))]:
            run(model,model+label,.30,.0005,**p)
    for model in ('Spring','BareSpring'):
        for label,p in [('light',dict(mass=.1)),('heavy',dict(mass=10)),('scaled',dict(mass=2,tip=.2))]:
            run(model,model+label,6,.002,**p)
    for name in ('Pipes','Matched'):
        for tag,F in [('above',332.2),('below',327.8),('equal',330)]:
            run(name,name+tag,.025,.000025,f=F)
    for tag,r in [('continuum',1),('tuned',np.sqrt(1-(np.pi/12)**2)),('free',0)]:
        run('Driven',tag,1.5,.001,ratio=r)
    run('Return','revival',.30,.0005)
    run('PathTest','path',1,.01)
    for name,keys,msg in [('Pulse',['Z','load','k','d'],'Invalid passive network'),
                          ('Guard',['length0','density','stiffness0'],'Invalid line data'),
                          ('Spring',['mass','tip'],'Invalid spring')]:
        for key in keys:
            for suffix,val in [('Zero',0),('Neg',-1)]:
                if val or key not in ('load','k','d'):
                    run(name,key+suffix,.01,.001,msg,**{key:val})


if __name__=='__main__':
    from native import run,out,metrics
    sweep(run)
    if (out.parent/'Audit.exe').exists():
        from audit import audit
        audit(run)
    (out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
