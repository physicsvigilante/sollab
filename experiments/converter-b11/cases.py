"""Native regressions. Keep event pairs and test independent ledgers on every sample."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq


def peak(v):
    return float(np.max(np.abs(v)))


def balance(y, prefix):
    def get(name):
        return y(prefix + '.' + name)
    a, b, w, j, p = map(get, ['a.T', 'b.T', 'w', 'j', 'power'])
    qa, qb, tau = map(get, ['a.Q_flow', 'b.Q_flow', 'flange.tau'])
    assert min(a)>0 and min(b)>0
    assert peak(qa/a + qb/b)<1e-10
    assert peak(j-get('k')*w)<1e-10
    error=max(peak(qa-a*j),peak(qb+b*j),peak(qa+qb-p),peak(p+tau*w),peak(tau+get('k')*(a-b)))
    assert error<1e-7
    return error


def orbit(g, sign):
    # One-second affine temperature and heat maps including the two insulated strokes.
    a=sign*np.log(2)
    b=1.5*np.log(2*(10-np.log(2))/(10+np.log(2)))
    M=np.eye(4)
    for r,G,B in [(a,g,600),(b,0,0),(-a,g,300),(-b,0,0)]:
        p=np.zeros((4,4))
        p[0]=[-(G+r)/1.5,0,0,G*B/1.5]
        p[1 if B==600 else 2]=[-G,0,0,G*B]
        M=expm(p)@M
    return (M@[M[0,3]/(1-M[0,0]),0,0,1])[1:3]


def cycle(t,y,m):
    g,s=y('G')[0],y('direction')[0]
    a=s*np.log(2)
    b=1.5*np.log(2*(10-np.log(2))/(10+np.log(2)))
    T,V,Qh,Qc,W=map(y,['gas.T','gas.V','Qh','Qc','work'])
    assert np.array_equal(t[1:][np.diff(y('stage'))!=0],np.arange(1,t[-1]+1))
    phase=t%4
    lv=np.interp(phase,[0,1,2,3,4],[0,a,a+b,b,0])
    assert peak(V-(.01 if s>0 else .02)*np.exp(lv))<2e-7
    assert peak(y('gas.p')*V-T)<1e-7
    # Check each stroke, including both stored samples at every switch.
    theta,hot,cold=600.,0.,0.
    trajectory=0.
    for i in range(int(t[-1])):
        r=[a,b,-a,-b][i%4]
        G,B=[(g,600),(0,0),(g,300),(0,0)][i%4]
        segment=slice(np.searchsorted(t,i),np.searchsorted(t,i+1,side='right'))
        dt=t[segment]-i
        u=(G+r)/1.5
        fixed=G*B/(G+r)
        change=(theta-fixed)*np.expm1(-u*dt)
        transfer=G*((B-fixed)*dt+change/u)
        expected=theta+change
        hotTrace=hot+(transfer if i%4==0 else 0)
        coldTrace=cold+(transfer if i%4==2 else 0)
        trajectory=max(trajectory,peak(expected-T[segment]),peak(hotTrace-Qh[segment]),peak(coldTrace-Qc[segment]))
        theta=expected[-1]
        if i%4==0:hot=hotTrace[-1]
        if i%4==2:cold=coldTrace[-1]
    assert trajectory<.001
    m['stroke']=trajectory
    E=Qh+Qc-W-1e4*(V-V[0])-1.5*(T-600)
    S=1.5*np.log(T/600)+np.log(V/V[0])-Qh/600-Qc/300-y('produced')
    assert peak(E)<.001 and peak(S)<2e-6 and min(np.diff(y('produced')))>-1e-6
    i=np.searchsorted(t,t[-1]-4)
    q,c=orbit(g,s)
    err=max(abs(z[-1]-z[i]-r) for z,r in [(Qh,q),(Qc,c),(W,q+c)])
    assert err<.001,err
    h0,c0=600*g/(g+a),300*g/(g-a)
    assert peak(y('meanWork')-t*a*(h0-c0)/4)<1e-8
    assert peak(y('meanCold')+t*a*c0/4)<1e-8
    m.update(balance=balance(y,'average'),energy=peak(E),entropy=peak(S),orbit=err,
             cold=Qc[-1]-Qc[i],work=W[-1]-W[i],averageCold=-a*c0,averageWork=a*(h0-c0))


def drive(t,y,m):
    J,C,leak,F,w0,charge,release=[y(k)[0] for k in ('J','C','leak','torque','w0','charge','releaseAt')]
    def payload(E):
        return 273+np.minimum(E,0)/210+np.maximum(E-33472,0)/420
    def eq(_,z,tau):
        a,b,H,E,w=z
        q=100*(payload(E)-b)
        return [(100*(H-a)-w*a)/10,(q+w*b)/10,100*(a-H)/C,leak*(300-payload(E))-q,(a-b-2*w-tau)/J]
    z=[300,273,300,charge,w0]
    ref=np.empty((5,len(t)))
    for first,last,tau in [(0,min(release,t[-1]),F),(release,t[-1],0)]:
        if first>=last:continue
        sol=solve_ivp(eq,(first,last),z,args=(tau,),method='DOP853',rtol=5e-13,atol=1e-12,dense_output=True,max_step=.2)
        assert sol.success
        pick=(t>=first)&(t<=last)
        ref[:,pick]=sol.sol(t[pick])
        z=sol.y[:,-1]
    a,b,H,E,w=[y(k) for k in ('a.T','b.T','sink.T','payload.H','w')]
    energy=10*(a+b-573)+C*(H-300)+E-charge+J*(w*w-w0*w0)/2-y('driveWork')-y('ambientHeat')
    T=payload(E)
    S=10*np.log(a/300)+10*np.log(b/273)+C*np.log(H/300)+(np.clip(E,0,33472)-charge)/273+np.where(E<0,210,420)*np.log(T/273)-y('ambientHeat')/300
    assert min(np.diff(y('generated')))>-1e-8 and peak(y('brake.lossPower')-2*w*w)<1e-9
    if leak==0:
        assert peak(y('ambientHeat')+y('dissipated'))<1e-6
    assert peak(y('cooling')-100*(T-b))<1e-7
    error=[peak(x-r) for x,r in zip((a,b,H,E,w),ref)]
    m.update(balance=balance(y,'core'),energy=peak(energy),entropy=peak(S-y('generated')),
             reference=error,final=E[-1],minimum=min(E),work=y('driveWork')[-1])
    assert peak(energy)<.001 and m['entropy']<2e-6 and max(error)<.002,error
    if E[-1]<0:
        assert any((np.diff(t)==0)&(abs(E[1:])<1e-5))
    if release<t[-1]:
        i,=np.where((t[:-1]==release)&(t[1:]==release))[0]
        assert y('inputPower')[i]>0 and peak(y('inputPower')[i+1:])==0
        assert w[i]<0<max(w[i:]) and E[-1]>33472


def storage(run):
    # U(phi) is a cosh potential. The time integral is a complete elliptic integral.
    from scipy.special import ellipk
    for tag,k,J,Ta in [('swing',1,10,600),('turn',2,40,600),('swap',.5,5,150),('small',1,10,301)]:
        t,y,m=run('Storage',tag,12,.002,k=k,J=J,Ta=Ta)
        a,b,w,phi=map(y,['left.T','right.T','wheel.w','wheel.phi'])
        C,Tb=10,300
        energy=C*(a+b-Ta-Tb)+J*w*w/2
        entropy=C*np.log(a*b/(Ta*Tb))
        amplitude=np.log(Ta/Tb)/2
        period=4*np.sqrt(J*C/(2*k*k*np.sqrt(Ta*Tb)))*ellipk(-np.sinh(amplitude/2)**2)
        i=np.flatnonzero(w[:-1]*w[1:]<0)
        zeros=t[i]-.002*w[i]/(w[i+1]-w[i])
        timing=peak(zeros-period*np.arange(1,len(i)+1)/2)
        assert len(i)>=3 and timing<2e-6, (tag, timing)
        assert peak(a-Ta*np.exp(-k*phi/C))<1e-4
        assert peak(b-Tb*np.exp(k*phi/C))<1e-4
        assert peak(energy)<.002 and peak(entropy)<2e-6
        m.update(balance=balance(y,'core'),energy=peak(energy),entropy=peak(entropy),
                 period=period,timing=timing,reversals=len(i))


def suite(run):
    from audit import audit
    audit(run)
    storage(run)
    for tag,speed in [('zero',0),('forward',1),('negative',-1),('near',9.9),('back',-9.9)]:
        t,y,m=run('Bench',tag,.1,.01,speed=speed)
        m.update(balance=balance(y,'core'))
        assert peak(y('core.a.T')-600/(1+.1*speed))<1e-7
        assert peak(y('core.b.T')-300/(1-.1*speed))<1e-7
    for tag,kw in [('zeroK',dict(k=0)),('badK',dict(k=-.25)),('poleA',dict(speed=-11)),('poleB',dict(speed=11))]:
        run('Bench',tag,.1,.01,'Entropy displacement' if 'k' in kw else 'positive absolute temperatures',**kw)
    root=brentq(lambda g:orbit(g,-1)[1],3,5)
    for s,name in [(1,'engine'),(-1,'pump')]:
        for i,g in enumerate([3,5,10,30,root-.01,root+.01]):
            t,y,m=run('Cycle',name+str(i),40,.005,G=g,direction=s)
            cycle(t,y,m)
            if s<0:
                assert (m['cold']>0)==(g>root) and m['averageCold']>0
            if s>0 and g==10:
                assert abs(m['work']-m['averageWork'])<.001
    for tag,kw in dict(normal={},low=dict(torque=20),stall=dict(torque=27),fly=dict(J=10),
                       cut=dict(releaseAt=5),leak=dict(leak=10),complete=dict(charge=5000),
                       reversal=dict(w0=2),high=dict(torque=75),long=dict(torque=50)).items():
        t,y,m=run('Drive',tag,300 if tag=='long' else 60,.01,**kw)
        drive(t,y,m)
        if tag=='long': assert abs(m['final']-13697.50)<.1
        if tag=='low': assert m['work']<0
        if tag=='stall': assert peak(y('w'))<1e-10
        if tag=='high': assert m['final']<0
        if tag=='leak': assert m['minimum']<28000<m['final']
    for tag,d,J,w0 in [('fast',3.2,10,0),('slow',24.2,10,0),('reverseStart',3.2,10,-1),('heavy',3.2,40,0)]:
        t,y,m=run('Rotor',tag,240,.04,drag=d,inertia=J,startSpeed=w0)
        w=y('wheel.w')
        energy=y('energy')-10*(y('a.T')+y('b.T')-900)-J*(w*w-w0*w0)/2-y('work')
        ds=10*np.log(y('a.T')/600)+10*np.log(y('b.T')/300)+y('surroundings')-y('generated')
        m.update(balance=balance(y,'core'),energy=peak(energy),entropy=peak(ds),speed=w[-1])
        assert peak(energy)<.001 and peak(ds)<1e-6
        assert abs(y('load')[-1]-20)<.001 and abs(w[-1]-(2.5 if d==3.2 else 10/11))<1e-4
    run('Cycle','badDirection',1,.01,'Use direction',direction=0)
    run('Cycle','badG',1,.01,'Use direction',G=2)
    run('Drive','badLeak',1,.01,'Invalid drive controls',leak=-1)
    run('Drive','badCharge',1,.01,'Invalid drive controls',charge=35000)


if __name__=='__main__':
    from native import run,metrics,out,json
    suite(run)
    (out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
    print(len(metrics),'cases')
