"""Boundary pressure oracle. No calls to Hydro.cut or its volume integrals."""
import sys,json,math
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from numpy.polynomial.legendre import leggauss
assert __debug__
w=Path('results')/sys.argv[1]/sys.argv[2]
nodes,weights=leggauss(40)

def pressure(y,t,r,l,circle,thickness=None):
    s,c=math.sin(t),math.cos(t)
    width=thickness or math.pi*r/2
    # Integrate traction on exterior faces. p is gauge pressure divided by rho*g.
    fu=fz=tau=pot=0.
    ends=[-l/2,l/2]
    cuts=[0.,math.pi]
    for z in ends:
        if abs(y+c*z)<abs(r*s):cuts.append(math.acos(-(y+c*z)/(r*s)))
    cuts.sort()
    def side(u,n):
        # signed projected area per axial length n, integrate linear pressure exactly
        nonlocal fu,tau,pot
        pl=np.maximum(0,-y-s*u+c*l/2)
        ph=np.maximum(0,-y-s*u-c*l/2)
        wet=np.where((pl>0)&(ph>0),l,np.minimum(l,(pl+ph)/max(abs(c),1e-30)))
        z0=np.where(c>=0,-l/2,l/2-wet)
        force=-n*wet*(pl+ph)/2
        fu+=np.sum(force)
        tau+=np.sum(-force*z0+n*wet**2*(pl+2*ph)/6)
        pot+=np.sum(-n*s*wet*(pl**2+pl*ph+ph**2)/6)
    for lo,hi in zip(cuts,cuts[1:]):
        q=(hi+lo)/2+nodes*(hi-lo)/2
        u=r*np.cos(q)
        dw=weights*(hi-lo)/2
        da=r*np.sin(q)*dw*(2*r*np.sin(q) if circle else width)
        for z,normal in zip(ends,[-1,1]):
            p=np.maximum(-y-s*u-c*z,0)
            f=-normal*da*p
            fz+=sum(f)
            tau+=f@u
            pot+=c*(f@p)/2
        if circle:side(u,2*u*dw)
    if not circle:
        side(r,width)
        side(-r,-width)
    return np.array([c*fu-s*fz,s*fu+c*fz,tau,pot])

def read(tag):
    d=loadmat(w/(tag+'.mat'),chars_as_strings=False)
    names=[''.join(i).strip() for i in d['name'].T]
    def y(key):
        k,j=d['dataInfo'][:2,names.index(key)]
        return np.sign(j)*d['data_'+str(k)][abs(j)-1]
    return y,d['data_2'][0]

err=np.zeros(4)
count=0
for tag in ['s'+str(i) for i in range(12)]+['aspect0','aspect1']:
    Y,time=read(tag)
    depth,r,l=(Y(n)[0] for n in ['depth','R','L'])
    V=math.pi*r*r*l
    for shape in 'cp':
        v,x,y=[Y(n+shape) for n in 'vxy']
        assert v.min()>=-1e-14 and v.max()<=V+1e-14
        for i,t in enumerate(Y('phi')[:360]):
            exact=pressure(-depth,t,r,l,shape=='c')
            actual=np.array([0,v[i],x[i],depth*v[i]-y[i]])
            err=np.maximum(err,abs(exact-actual)/V/[1,1,l+r,l+r])
            count+=1
print(count,err)
assert max(err)<1e-10
results=dict(poses=count,relativeBoundaryErrors=err.tolist(),motions={})
for tag in ['free','mirror','offset','inverted','drop','heave','horizontal','deep']:
    Y,time=read(tag)
    for name in ['cylinder','prism']:
        def y(n):return Y(name+'.'+n)
        m=y('body.m')[0]
        J=y('body.I')[0]
        tilt=y('tilt')
        assert max(abs(y('body.r[1]')-y('body.r[1]')[0]))<1e-11
        assert abs(y('height')[0]-(y('G')[0]-m/(10*math.pi)+Y('heave')[0]))<1e-9
        assert abs(tilt[0]-Y('angle')[0])<1e-10
        assert abs(y('body.v[2]')[0]-Y('speed')[0])<1e-10
        h=y('water.yc')
        E=y('energy')
        drift=np.ptp(E)
        assert drift<4e-6
        offset=y('water.offset')[0]
        force=m*(y('body.a[2]')+9.81)
        moment=J*y('body.z')
        errors=[]
        for i in np.linspace(0,len(time)-1,61,dtype=int):
            fx,fy,tau,pot=9810*pressure(h[i],tilt[i],.1,.4,name=='cylinder')
            errors.append([abs(fx),abs(fy-force[i]),abs(tau-offset*math.sin(tilt[i])*fy-moment[i]),abs(pot-y('water.potential')[i])])
        worst=np.max(errors,axis=0)
        assert max(worst)<2e-9,(name,tag,worst)
        if tag=='free':
            assert (y('body.z')[0]>0)==(name=='cylinder')
            assert (min(tilt)>0)==(name=='cylinder')
        if tag=='mirror':
            ref,_=read('free')
            assert max(abs(tilt+ref(name+'.tilt')))<1e-7
            assert max(abs(h-ref(name+'.water.yc')))<1e-7
        if tag=='heave':
            ref=y('height')[0]+.015*(np.cos(np.sqrt(9810*.01*math.pi/m)*time)-1)
            assert max(abs(ref-y('height')))<1e-7
        if tag=='drop':assert min(y('water.volume'))==0 and max(force)>0
        if tag=='deep':assert abs(y('water.volume')[0]-.004*math.pi)<1e-12
        results['motions'][tag+'_'+name]=dict(energyRange_J=drift,extrema_rad=[min(tilt),max(tilt)],
            boundaryErrors=worst.tolist(),initialAngularAcceleration=y('body.z')[0])
results['twin']={}
for tag in ('narrow','wide','near','large'):
    Y,time=read(tag)
    x=Y('spacing')[0]
    t=Y('raft.phi')
    J=8*((.1**2+.4**2)/12+x*x)
    bm=(x*x+.05**2/3)/.2
    gm=bm-.1
    z=Y('raft.z')
    if tag!='large':
        pred=-8*9.81*np.sin(t[0])*(gm+.5*bm*np.tan(t[0])**2)/J
        assert abs(z[0]-pred)<1e-11
    assert max(abs(Y('raft.r[2]')))<1e-7
    errs=[]
    for i in np.linspace(0,len(time)-1,81,dtype=int):
        moment=0
        for k in [-x,x]:
            _,lift,tau,_=9810*pressure(Y('raft.r[2]')[i]+k*np.sin(t[i]),t[i],.05,.4,False,.2)
            moment+=tau+k*np.cos(t[i])*lift
        errs.append(abs(moment-z[i]*J))
    assert max(errs)<1e-9
    drift=np.ptp(Y('energy'))
    assert drift<4e-6
    results['twin'][tag]=dict(GM_m=gm,angularAcceleration=z[0],energyRange_J=drift,
                                  torqueError_Nm=max(errs),extrema_rad=[min(t),max(t)])
print(results['twin'])
(w/'audit.json').write_text(json.dumps(results,indent=2))
