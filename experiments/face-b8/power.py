from native import run,out,json,metrics,np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
from scipy.optimize import minimize_scalar
from scipy.constants import Stefan_Boltzmann

b=np.sqrt(300*8.31446261815324/.039948)
u,w=roots_legendre(80)
u,w=(u+1)*7,w*7/np.sqrt(2*np.pi)
def ref(r,eps):
    def rhs(t,x):
        v,T,W=x
        L=w*np.exp(-.5*(u+v/b)**2)
        R=w*np.exp(-.5*(u-v/b)**2)
        F=1e-8*(L@(u*u+u*np.sqrt(np.pi*T/600))-2*(R@(u*u)))
        Q=1e-8*b*(L@(u*(.5*u**2+1-T/150)))
        i=2e-5*v/(1+r)
        return [(F-2e-5*i)/1e-12,(Q-2e-8*eps*Stefan_Boltzmann*(T**4-300**4))/5e-10,r*i*i*1e9]
    sol=solve_ivp(rhs,(0,1.8),[0,1200,0],method='DOP853',rtol=3e-9,atol=1e-10,dense_output=True)
    assert sol.success
    return sol
def test(tag,**kw):
    t,y,m=run('Generator',tag,1.8,.0004,**kw)
    W=y('delivered')
    m.update(params=kw,nJ=1e9*W[-1],extracted=1e9*y('extracted')[-1],peak=max(abs(y('v'))),
        x=y('plate.s')[-1],exergy=max(abs(y('residual'))),transfer=max(abs(y('extracted')-W-y('winding'))))
    assert m['transfer']<1e-17 and m['exergy']<1e-14 and min(np.diff(W))>=-1e-18
    for i in (1,2):assert min(y('face[%d].sigma'%i))>-1e-20
    assert max(abs(W-kw.get('loadR',2)*y('winding')))<1e-17
    return t,y,m
for tag,eps in [('dark',0),('grey',.1)]:
    def objective(r):return -ref(r,eps).y[2,-1]
    opt=minimize_scalar(objective,bounds=(.1,15),method='bounded',options={'xatol':1e-5})
    assert opt.success
    r=opt.x
    print(tag,r,-opt.fun,flush=True)
    for i,load in enumerate([.1,.5,1,2,4,8,16,64,.98*r,r,1.02*r]):
        t,y,m=test(tag+str(i),loadR=load,eps=eps)
        if i in (2,9):
            err=np.max(abs(ref(load,eps).sol(t)-[y('v'),y('Tw'),1e9*y('delivered')]),axis=1)
            m['errors']=err.tolist()
            print(tag,i,m,flush=True)
            assert max(err)<1e-4 and err[-1]<1e-6
    assert all(metrics[tag+'9']['nJ']>metrics[tag+str(i)]['nJ'] for i in range(11) if i!=9)
for tag,kw in [('free',dict(k=0)),('same',dict(right=1)),('reverse',dict(left=0,right=1)),('still',dict(startT=300)),('cold',dict(startT=150))]:
    t,y,m=test(tag,**kw)
    if tag in ('free','same','still'): assert abs(m['nJ'])<1e-14
    if tag=='free':assert abs(m['x']-3.60796378)<1e-6
    if tag=='reverse':assert abs(m['nJ']-metrics['dark3']['nJ'])<1e-8
for tag,reason,kw in [('badA','Invalid face',dict(left=1.1)),('tooFast','Invalid kinetic state',dict(startV=1300)),('badR','Invalid circuit',dict(loadR=-.5))]:
    run('Generator',tag,.1,.001,reason,**kw)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
