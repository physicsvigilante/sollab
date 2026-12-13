"""Independent B7 stationary-wall cross-check. No directional filters."""
from native import run, metrics, json, out, np

for gas,mass in [('He',.004002602),('Ne',.0201797),('Ar',.039948),('Xe',.131293)]:
    for i,(temp,wall,a,p) in enumerate([(300,1200,1,1),(600,150,.35,.03),(200,800,0,2),(300,300,1,1),(450,900,.2,0)]):
        t,y,m=run('Bridge',gas+str(i),.01,.005,T=temp,Tw=wall,alpha=a,p=p,molarMass=mass)
        F=(2-a)*y('incident')+a*y('reemitted')
        Q=a*(y('eIn')-y('eOut'))
        m.update(forceError=max(abs(y('total')-F)), heatError=max(abs(y('heat')-Q)),
                 fluxError=max(abs(y('jIn')-y('jOut'))), heat=y('heat')[0])
        assert m['forceError']<1e-21 and m['heatError']<1e-18 and m['fluxError']<1e-21
        assert np.allclose(y('production'),Q*(1/wall-1/temp),rtol=1e-13,atol=1e-21)
        assert min(y('production'))>=0
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
