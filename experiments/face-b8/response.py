"""Near equilibrium cross-effects in fluxes, with both signs of wall motion."""
from native import json, metrics, np, out, run

for i,mass in enumerate([.004002602,.131293]):
    T, p, A, alpha = 300., .05, 1e-8, .63
    b = np.sqrt(8.31446261815324*T/mass)
    h = 1/np.sqrt(2*np.pi)
    for j,eps in enumerate([1e-4,1e-7]):
        key = f'm{i}step{j}'
        for name,x,d in [('in',eps,0),('out',-eps,0),('hot',0,eps),('cold',0,-eps),
                         ('both',eps,eps),('opposed',eps,-eps)]:
            t,y,m=run('Probe',key+name,.01,.005,p=p,T=T,Tw=T*(1+d),
                      molarMass=mass,A=A,u=b*x,alpha=alpha)
            m.update(extra=y('extra')[0],heat=y('heat')[0],production=y('production')[0])
            # Mixed x*d terms cancel from the leading entropy production.
            drag=(2-alpha)*2*h+alpha*np.sqrt(np.pi/8)
            leading=p*A*b/T*(drag*x*x+2*alpha*h*d*d)
            m['entropyRatio']=m['production']/leading
            assert abs(m['entropyRatio']-1)<3*eps
        def difference(plus,minus,field):
            return (metrics[key+plus][field]-metrics[key+minus][field])/(2*eps)
        thermal=difference('hot','cold','extra')/(p*A)
        mechanical=difference('in','out','heat')/(p*A*b)
        assert max(abs(thermal-alpha/4),abs(mechanical-alpha/4))<1e-8
        m.update(thermal=thermal,mechanical=mechanical)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
