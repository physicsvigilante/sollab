from native import *
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
p=101325
R=8.31446261815324
mm=.0289651159
a=.001
A=8*np.pi*a*a
V=4*np.pi*a**3/3
n=(p+180)*V/(R*300)
Cv=n*(1005.45*mm-R)
for i,(um,G,b) in enumerate([(h,g,-.00015) for h in (.1,1,10) for g in (0,1e-5,.001)]+[(1,1e-5,0),(1,1e-6,-.00015)]):
    end=120 if G==1e-6 else 30
    t,y,d=run('Pulse','f'+str(i),end,.02,G=G,thickness=um*1e-6,slope=b)
    T,F,x=y('T'),y('Tf'),y('r')/a
    C=A/2*um*1e-6*4200*1000
    def gas(x,f):return V*(p*x**3+4*(.045+b*(f-300))*x**2/a)/(n*R)
    def energy(x,f):
        return Cv*(gas(x,f)-300)+C*(f-300)+p*V*(x**3-1)+A*(.045-300*b)*(x*x-1)
    # Independent states are radius ratio and film temperature. Eliminate Tf
    # from the total energy at every step using linearity in Tf.
    def film(x,s):
        return 300+(n*100*min(s,10)-energy(x,300))/(C+Cv*V*4*b*x*x/(a*n*R))
    def rhs(s,X):
        x=X[0]
        f=film(x,s)
        T=gas(x,f)
        dx=Cv*V*(3*p*x*x+8*(.045+b*(f-300))*x/a)/(n*R)+3*p*V*x*x+2*A*(.045-300*b)*x
        df=C+Cv*V*4*b*x*x/(a*n*R)
        rate=(power-df*G*(T-f)/C)/(dx+df*2*A*x*f*b/C)
        return [rate,G*(T-f)**2/(T*f)]
    pred=np.zeros((2,len(t)))
    init=[1,0]
    for start,stop,power in [(0,10,n*100),(10,end,0)]:
        sol=solve_ivp(rhs,(start,stop),init,method='Radau',atol=[1e-13,1e-19],rtol=1e-11,dense_output=True)
        assert sol.success
        mask=(t>=start)&(t<=stop)
        pred[:,mask]=sol.sol(t[mask])
        init=sol.y[:,-1]
    f=np.array([film(z,s) for z,s in zip(pred[0],t)])
    eqx=brentq(lambda z:gas(z,film(z,10))-film(z,10),1,1.05)
    j=np.argmin(abs(t-10))
    d.update(um=um,G=G,peak=T[j]-300,film10=F[j]-300,final=T[-1]-300,eq=film(eqx,10)-300,
        energy=max(abs(energy(x,F)-n*100*np.minimum(t,10)))/(n*1000),
        error=max(np.max(abs(T-gas(pred[0],f))),max(abs(F-f))),
        entropy=y('generation')[-1],ds=max(abs(pred[1]-y('generation'))),
        mass=max(abs(y('bubble.m')/(n*mm)-1)),thickness=max(abs(y('currentThickness')*x*x/(um*1e-6)-1)))
    print(i,*(f'{d[k]:.6g}' for k in ['peak','film10','final','eq','energy','error','ds','mass']),flush=True)
    assert d['energy']<1e-6 and d['error']<1e-5 and d['ds']<1e-14 and d['mass']<1e-7 and d['thickness']<1e-9
    assert min(np.diff(y('generation')))>=-1e-18
    assert np.any((abs(t[1:]-10)<1e-7)&(np.diff(t)==0))
    if G:assert abs(d['final']-d['eq'])<1e-5
    else:assert F[-1]<300 and d['entropy']==0
run('Pulse','refuse',1,.02,'Invalid film parameters',G=-.001)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
