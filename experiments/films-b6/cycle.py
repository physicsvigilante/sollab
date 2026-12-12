"""Equal-inventory initial conditions and a quasistatic sequence of charge steps."""
from native import run, out, metrics, json, np
from scipy.optimize import brentq, minimize_scalar

P = 101325.
V = 4*np.pi*.005**3/3
N = V*(P+36)
ref = 35.90213395655
capacity = .04

def pressure(x):
    return 36*(1+.99*np.log(x))/x

def stock(x):
    return V*(P+pressure(x))*x**3

def radii(split):
    return np.array([brentq(lambda x:stock(x)-N*(1+s*split),.5,1.5,xtol=1e-15) for s in (1,-1)])

def unequal(q):
    small=np.exp(-1/.99+np.log(q)/(q-1))
    return np.array([q*small,small])

def offset(x):
    return pressure(x[0])-ref+(sum(stock(x))-2*N)/capacity

fold=minimize_scalar(lambda q:offset(unequal(q)),bounds=(1.00001,3),method='bounded')
peak=offset(np.full(2,np.exp(1-1/.99)))
assert fold.success and abs(fold.fun+.11148605945)<1e-9 and abs(peak-.02048369964)<1e-9

def settle(tag,x,u,branch):
    charge=ref+u+(2*N-sum(stock(x)))/capacity
    t,y,d=run('Pair',tag,80000,100,meanRadius=x.mean()*.005,bias=(x[0]-x[1])/sum(x),offset=u)
    z=np.array([y('r[1]'),y('r[2]')])/.005
    if branch:
        q=brentq(lambda q:offset(unequal(q))-u,fold.x,3)
        target=unequal(q)[::branch]
    else:
        target=np.full(2,brentq(lambda a:offset(np.array([a,a]))-u,.6,1.3))
    err=max(abs(z[:,-1]-target))
    drift=max(abs((stock(z).sum(axis=0)-2*N)+capacity*((y('centre')-P)-ref-u)))/N
    d.update(offset=u,charge=charge,start=x.tolist(),final=z[:,-1].tolist(),branch=branch,
             error=err,drift=drift,minLoss=min(y('loss')))
    print(tag,u,z[:,-1]*5,err,drift,flush=True)
    assert max(abs(z[:,0]-x))<1e-8 and err<2e-5 and drift<1e-6 and d['minLoss']>=-1e-17
    return z[:,-1]

for i,b in enumerate([.12,.35,-.35]):
    settle('fixed'+str(i),radii(b),0,[0,1,-1][i])
for j,sign in enumerate([1,-1]):
    x=radii(.12)
    for i,(u,branch) in enumerate([(-.15,0),(-.06,0),(0,0),(.06,sign),(0,sign),(-.06,sign),(-.15,0),(0,0)]):
        if i==3:
            # Seed the unstable equal-radius mode, compensating inventory via charge.
            x=x+sign*np.array([1e-5,-1e-5])
        x=settle(f'path{j}{i}',x,u,branch)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
