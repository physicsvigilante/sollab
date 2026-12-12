"""Check the same gas component with one or two interfaces, and a prescribed mass current."""
from native import run, metrics, out, np, json

RT = 300*8.31446261815324/.0289651159
for tag, rate, r0, k in [('fill',1e-7,.004,1),('empty',-1e-7,.006,1),('constant',1e-7,.004,0)]:
    t,y,d=run('Transfer',tag,6,.01,rate=rate,startRadius=r0,k=k)
    for i in [1,2]:
        def cell(name):
            return y(f'cell[{i}].'+name)
        r=cell('r')
        p=cell('p')
        A=4*np.pi*i*r**2
        V=4*np.pi*r**3/3
        g=.045*(1+k*np.log(r/.005))
        dp=2*i*(.045*k-g)/r**2
        speed=RT*rate/(4*np.pi*r*r*p+V*dp)
        heat=cell('heatPort.Q_flow')
        errors=[max(abs(p-101325-2*i*g/r)),max(abs(A-cell('area'))),
                max(abs((p*V-p[0]*V[0])/RT-rate*t)),max(abs(heat+V*dp*speed))]
        assert all(a<b for a,b in zip(errors,[1e-8,1e-12,1e-13,1e-13])),errors
        if k:
            assert heat[0]<0<heat[-1] and abs(r[np.argmax(p)]-.005)<5e-6
        d[str(i)]=errors

for tag,model,message,params in [
    ('low','Transfer','Invalid spherical gas parameters',dict(startRadius=.001)),
    ('negative','Transfer','Outside positive film range',dict(tension=-.045)),
    ('drain','Transfer','Outside positive film range',dict(rate=-1e-7,cutoff=.0038)),
    ('bias','Pair','Invalid chamber or film parameters',dict(bias=.85)),
    ('charge','Pair','Invalid chamber or film parameters',dict(offset=150)),
    ('thin','Pulse','Invalid film parameters',dict(thickness=1e-8)),
]:
    run(model,tag,1,.01,message,**params)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
