from native import run,out,json,np,metrics
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp
u,w=roots_legendre(80)
u,w=(u+1)*7,w*7/np.sqrt(2*np.pi)
s=np.array([1.,-1.])
R=8.31446261815324/.039948
def reference(L,a,r,t):
    def rhs(_,state):
        x,v,T,T1,T2,W=state
        Tg=np.array([T1,T2])
        b=np.sqrt(R*Tg)[:,None]
        rho=L/(R*300)/(L+s*x)
        h=s[:,None]*v
        dm=1e-8*rho[:,None]*b*w*u*np.exp(-.5*(u+h/b)**2)
        relative=u*b
        F=s*np.sum(dm*((2-a)*relative+a*np.sqrt(np.pi*R*T/2)),axis=1)
        # Lab kinetic energy losses due to reflection and re-emission
        incident=.5*(relative+h)**2+b*b
        outgoing=(1-a)*(.5*(h-relative)**2+b*b)+a*(2*R*T+.5*v*v-h*np.sqrt(np.pi*R*T/2))
        loss=np.sum(dm*(incident-outgoing),axis=1)
        I=2e-5*v/(1+r)
        return [v,(F.sum()-2e-5*I)/1e-12,(loss.sum()-v*F.sum())/5e-10,*(-loss*300/(1.5e-8*L)),r*I**2*1e9]
    sol=solve_ivp(rhs,(0,t[-1]),[0,0,1200,300,300,0],method='DOP853',rtol=2e-10,atol=1e-10,dense_output=True)
    assert sol.success
    return sol.sol(t)
saved={}
def trial(tag,L,a=0,end=5,loadR=4,left=1,compare=False):
    t,y,m=run('Chambers',tag,end,end/5000,L=L,right=a,loadR=loadR,left=left)
    x,v,T,T1,T2,W=[y(k) for k in ['x','v','Tw','gas[1].T','gas[2].T','delivered']]
    m.update(L=L,a=a,left=left,load=loadR,end=end,x=x[-1],peak=max(x),minV=min(v),W=W[-1]*1e9,
             temps=[T[-1],T1[-1],T2[-1]],dE=max(abs(y('residual'))),dS=max(abs(y('entropy')-y('produced'))))
    assert m['dE']<1e-14 and m['dS']<1e-16 and min(np.diff(W))>-1e-18
    assert max(abs(y('extracted')-(1+1/loadR)*W))<1e-16
    for i in (1,2):
        assert min(y(f'face[{i}].sigma'))>-1e-19
        assert max(abs(y(f'gas[{i}].V')-1e-8*(L+s[i-1]*x)))<1e-16
    if compare:
        z=np.array([x,v,T,T1,T2,W*1e9])
        m['err']=np.max(abs(reference(L,np.array([[left],[a]]),loadR,t)-z),axis=1).tolist()
        print(tag,m['err'],flush=True)
        assert max(m['err'])<1e-4
    if tag.startswith('return'):
        assert abs(x[-1])<1e-6 and max(abs(T[-1]-np.array([T1[-1],T2[-1]])))<1e-5
        m['returnWork']=(W[-1]-W[x.argmax()])*1e9
    if tag.startswith('size') and L<=30:
        assert abs(T1[-1]-T[-1])<1e-4 and abs(y('gas[1].p')[-1]-y('gas[2].p')[-1])<1e-6
        assert abs(T[-1]-T2[-1])>10
    saved[tag]=(x,W)
for i,L in enumerate([.1,.3,1,3,10,30,100,1000,1e5]):
    trial('size'+str(i),L,compare=i in (0,5,8))
for i,a in enumerate([.001,.01,.1,.25,.5,1]):
    trial('return'+str(i),30,a,end=8/a)
trial('first',30,.1,end=5,compare=True)
trial('mirror',30,1,left=.1)
for j,sign in enumerate([-1,1]):
    assert max(abs(saved['first'][j]-sign*saved['mirror'][j]))<1e-7*([1,1e-8][j])
for i,r in enumerate([1,2,3,4,5,6,8,10,16,32]):
    trial('load'+str(i),30,loadR=r)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
