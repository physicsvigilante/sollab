"""Independent bisection, force, energy and trajectory checks on native float64 histories."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
repo=here.parents[1]
sys.path.insert(0,str(repo/'tools'))
from sollab_measure import Run
assert __debug__
peak=lambda x:float(np.max(np.abs(x)))
def level(A,V,B,H,z):
    lo=V/A+0*z[0]
    hi=lo+(B*H).sum()/A
    for _ in range(49):
        h=(lo+hi)/2
        above=A*h-(B*np.clip(h-z,0,H)).sum(axis=0)>V
        hi=np.where(above,h,hi)
        lo=np.where(above,lo,h)
    return (lo+hi)/2

def check(root,batch):
    folder=root/batch
    cases=json.loads((folder/'metrics.json').read_bytes())
    data={};report={};bad=[]
    for name,meta in cases.items():
        log=(folder/(name+'.log')).read_bytes()
        if 'refused' in meta:
            assert b'LOG_ASSERT' in log and meta['refused'].encode() in log and b'simulation finished successfully' not in log
            assert (b'initialization finished successfully' in log)==(name=='overflow')
            bad.append(name)
            continue
        assert b'simulation finished successfully' in log
        r=Run(folder/(name+'.mat'))
        data[name]=r
        t=r.t
        assert len(t)==meta['rows'] and t[0]==0
        pair=lambda key:np.array([r[key.replace('#',str(i))] for i in (1,2)])
        if name.startswith('audit'):continue
        if name in ('solo','full','empty'):
            assert t[-1]==1 and peak(r['d[1]']-r['reference'])<1e-12
            continue
        if name in ('external','internal','partial','c1'):
            B=np.array([[.01],[r['second'][0]]])
            d=pair('d[#]');z=pair('z[#]');h=r['h'];N=pair('support[#]')
            assert t[-1]==10 and peak(.1*h-r['V']-(B*d).sum(axis=0))<1e-12
            assert peak(d-np.clip(h-z,0,.2))<1e-12
            assert z.min()>=0 and N.min()>-1e-10 and peak(z*N)<1e-12
            assert peak(N+9810*B*d-9.81*np.array([.4+r['added'],60*B[1,0]+0*t]))<1e-10
            if name=='c1':
                assert abs(h[-1]-h[0]-1/180)<1e-10 and abs(N[0,-1]-14.17)<.01
            if name=='internal':
                assert peak(h[N[0]<1e-9]-h[0])<1e-10 and h[-1]<h[0]
            report[name]=[float(h[-1]),float(N[0,-1])]
            continue
        transfer=name in ('cross','neutral','mixed')
        assert t[-1]==(2 if transfer else 5)
        if transfer:
            B=np.array([[.04],[r['b'][0]]]);mass=np.array([[r['m1'][0]],[r['m2'][0]]])
            A=r['A'][0];H=.3;g=10;extra=k=c=0;V0=.5*A
        else:
            B=np.full((2,1),.01);mass=np.ones((2,1))
            A=.05;H=.2;g=9.81;extra=r['extra'][0];k=r['k'][0];c=r['damping'][0];V0=.01
        z=pair('body[#].s');v=pair('body[#].v');h=r['tank.h']
        V=V0+extra*np.minimum(t,1)
        assert peak(h-level(A,V,B,H,z))<1e-12
        d=np.clip(h-z,0,H)
        assert peak(pair('tank.d[#]')-d)<1e-12 and peak(pair('tank.flange[#].f')+1000*g*B*d)<1e-10
        E=(mass*(v*v/2+g*z)).sum(axis=0)+1000*g*(A*h*h/2-(B*d*(z+d/2)).sum(axis=0))+k*(z[0]-z[1])**2/2
        if not transfer:
            E+=r['lost']-r['supplied']
            assert peak(E-r['balance'])<1e-10
        drift=peak(E-E[0])
        assert drift<2e-6 and (batch!="fine" or drift<2e-7),(name,drift)
        def ode(s,q):
            x=q[:2];u=q[2:];vol=V0+extra*min(s,1)
            l=brentq(lambda a:A*a-vol-B[:,0]@np.clip(a-x,0,H),0,1)
            link=k*(x[1]-x[0])+c*(u[1]-u[0])
            return np.r_[u,(1000*g*B[:,0]*np.clip(l-x,0,H)+np.array([link,-link]))/mass[:,0]-g]
        sol=solve_ivp(ode,(0,t[-1]),np.r_[z[:,0],v[:,0]],method='DOP853',rtol=2e-12,atol=1e-14,dense_output=True,max_step=.015)
        err=peak(z-sol.sol(t)[:2])
        assert sol.success and err<2e-6,(name,err)
        if name=='cross':
            for edge,expected in ((.30,.3610894596280244),(0,.7010900070276893)):
                gap=A*(z[0]+edge-.5)-B[:,0]@np.clip(z[0]+edge-z,0,.3)
                j=np.flatnonzero(np.diff(np.signbit(gap)))[0]
                when=t[j]-gap[j]*(t[j+1]-t[j])/(gap[j+1]-gap[j])
                assert abs(when-expected)<3e-6
        report[name]=dict(position=err,energy=drift)
    assert len(bad)==10 and len(report)==18
    assert peak(data['cancel']['body[2].s']-.14)<1e-9
    assert peak(data['single']['body[2].s']-.14)>.0099
    assert peak(data['swap']['body[1].s']-data['single']['body[2].s'])<1e-7
    assert data['damped']['lost'][-1]>0 and data['drain']['supplied'][-1]<0<data['fill']['supplied'][-1]
    for name,w in [('same',np.sqrt(163.5)),('opposite',np.sqrt(98.1))]:
        assert peak(data[name].periods('body[1].s',.14,method='cubic')-2*np.pi/w)<1e-6
    assert peak(data['neutral']['tank.h']-.55)<1e-8
    assert data['cross']['tank.d[1]'].min()==0 and data['cross']['tank.d[1]'].max()==.3
    assert len(data)==39 and len(cases)==49
    if 'Audit.mo' in json.loads((root/'sources.json').read_bytes()):
        from audit import audit
        seen={}
        def saved(model,tag,end,step,**params):
            r=data[tag];assert model=='Audit' and r.t[-1]==end
            for key,value in params.items():assert np.isclose(r[key][0],value,rtol=1e-12,atol=1e-15)
            seen[tag]={}
            return r.t,r.__getitem__,seen[tag]
        audit(saved)
        assert set(seen)=={n for n in data if n.startswith('audit')}
        report['audit']=seen
    print(batch,len(data),len(bad),sum(len(r.t) for r in data.values()),report['c1'],report['single'])
    return report

if __name__=='__main__':
    root=here/'results'/sys.argv[1]
    for k,h in json.loads((root/'sources.json').read_bytes()).items():
        raw=((repo if '/' in k else here)/k).read_bytes()
        lf=raw.replace(b'\r\n',b'\n')
        assert h in {hashlib.sha256(x).hexdigest() for x in (raw,lf,lf.replace(b'\n',b'\r\n'))},k
    result={b:check(root,b) for b in ('standard','fine')}
    evidence=here/'evidence.json'
    if '--record' in sys.argv:evidence.write_text(json.dumps(result,indent=1,allow_nan=False))
    else:assert result==json.loads(evidence.read_bytes())
    print('PASS')
