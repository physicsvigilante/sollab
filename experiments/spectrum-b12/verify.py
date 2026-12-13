"""Offline replay against SI wavelength radiance and independent energy coordinates."""
from saved import here,read,np
import json, hashlib, sys, re
from scipy.integrate import solve_ivp
from scipy.constants import h,c,k
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
assert __debug__
sb=2*np.pi**5*k**4/(15*h**3*c**2)
x,w=leggauss(192)
def window(lo,hi):
    # Integrate per log vacuum wavelength, retaining the exact relative width.
    width=np.log1p((hi-lo)/lo)
    L=lo*np.exp((x+1)*width/2)
    coeff=np.pi*h*c**2*width*w/L**4
    def emission(T):
        with np.errstate(over='ignore'):
            return np.sum(coeff/np.expm1(h*c/(L*k*np.asarray(T)[...,None])),axis=-1)
    return emission
def err(a,b):return float(np.max(np.abs(a-b)))
def integrate(rhs,t,v):
    q=solve_ivp(rhs,[0,t[-1]],v,method='DOP853',rtol=1e-13,atol=1e-13,dense_output=True,max_step=t[-1]/80)
    assert q.success
    return q.sol(t)
def verify(folder):
    stats=json.loads((folder/'metrics.json').read_text())
    assert len(stats)==33
    out={}
    for tag,m in stats.items():
        log=(folder/(tag+'.log')).read_text()
        fatal=re.search(r'LOG_ASSERT\s*\| error',log)
        if 'refused' in m:
            assert fatal and m['refused'] in log and 'simulation finished successfully' not in log
            continue
        assert not fatal and 'simulation finished successfully' in log
        t,y=read(folder/(tag+'.mat'))
        assert len(t)==m['rows']
        E=window(y('lo')[0],y('hi')[0])
        if tag in 'sky sun scan thin deep long wide tiny'.split():
            T=y('T')
            ref=E(T)/(sb*T**4)
            rel=err(y('f')/np.maximum(ref,1e-280),ref/np.maximum(ref,1e-280))
            assert rel<2e-10 and err(y('checkSum'),1)<1e-12,(tag,rel)
            for n,key in [(5,'peakLambda'),(3,'atPeakNu')]:
                z=brentq(lambda z:n*(-np.expm1(-z))-z,1,6)
                assert err(y(key)*T,h*c/(k*z))<1e-14
            out[tag]=dict(rel=rel,f=float(y('f')[0]))
        elif tag in ['shell','wideShell','red','idle']:
            area=.04926017280828796
            heat=y('heating')[0]*area*sb*300**4
            def rhs(t,v):
                return (heat-area*np.array([sb*(v[0]**4-300**4),E(v[1])-E(300)]))/50
            ref=integrate(rhs,t,[300,300])
            T=np.array([y('T[1]'),y('T[2]')])
            assert err(T,ref)<2e-5 and t[-1]==3600,(tag,err(T,ref))
            assert err(y('loss[2]'),area*(E(T[1])-E(300)))<1e-9
            assert err(y('loss[1]'),area*sb*(T[0]**4-300**4))<1e-9
            if tag=='wideShell':assert err(*T)<1e-7
            out[tag]=dict(dT=err(T,ref),end=T[:,-1].tolist())
        else:
            a,b=y('a.T'),y('b.T')
            ca,cb=y("Ca")[0],y("Cb")[0]
            factor=y('pass')[0]*.01
            def flux(a,b):return factor*(E(a)-E(b))
            # One cumulative heat coordinate, independent of the two capacitor states.
            Q=integrate(lambda t,q:flux(a[0]-q/ca,b[0]+q/cb),t,[0])[0]
            dT=max(err(a,a[0]-Q/ca),err(b,b[0]+Q/cb))
            dU=err(ca*(a-a[0]),-cb*(b-b[0]))
            dS=err(y('S'),ca*np.log(a/a[0])+cb*np.log(b/b[0]))
            assert t[-1]==250 and dT<2e-5 and dU<1e-8 and dS<2e-6,(tag,dT,dU,dS)
            assert min(y('P')*(1/b-1/a))>=-1e-14 and err(y('P'),flux(a,b))<1e-9
            out[tag]=dict(dT=dT,dU=dU,dS=dS,P=float(y('P')[0]),shortcut=float(y('shortcut')[0]))
    assert len(out)==20 and out['normal']['P']==-out['swap']['P']
    assert out['mirror']['P']==out['equal']['P']==0
    t,a=read(folder/'normal.mat')
    u,b=read(folder/'reverseBoth.mat')
    assert np.array_equal(t,u)
    assert err(a('a.T'),b('b.T'))<1e-5 and err(a('b.T'),b('a.T'))<1e-5
    assert err(a('P'),-b('P'))<1e-6 and err(a('S'),b('S'))<1e-6
    print(folder.name,sum(m.get('rows',0) for m in stats.values()),{key:max(m.get(key,0) for m in out.values()) for key in ['rel','dT','dS','dU']})
    return out
if __name__=='__main__':
    name=sys.argv[1]
    assert name.isalnum()
    build=here/'results'/name
    for p,digest in json.loads((build/'sources.json').read_text()).items():
        path=(here if p=='Probe.mo' else here.parents[1])/p
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest,p
    results={tag:verify(build/tag) for tag in ['base','tight']}
    if '--record' in sys.argv:
        with (here/'verified.json').open('x') as f:json.dump(results,f,indent=2,allow_nan=False)
    else:assert results==json.loads((here/'verified.json').read_text())
