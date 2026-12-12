"""Independent polygon displacement and coupled trajectory check for rectangular floats."""
import math,sys,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.io import loadmat
assert __debug__
root=Path('results')/sys.argv[1]

def polygon(y,phi,x):
    # Work about mass centre. Accumulate polygon signed area and horizontal moment.
    s,c=math.sin(phi),math.cos(phi)
    gx=(.36+1.5*x)/11.5
    A=Q=0
    for d,b in [(-.18,.05),(.18,.075)]:
        vertices=[(u*c-z*s,u*s+z*c)
                  for u in (d-gx-b,d-gx+b) for z in (-.2+.15/11.5,.2+.15/11.5)]
        v=[vertices[j] for j in (0,2,3,1)]
        wet=[]
        for (p,q),(P,Q2) in zip(v,v[1:]+v[:1]):
            if q<=-y:wet.append((p,q))
            if (q>-y)!=(Q2>-y):wet.append((p-(q+y)*(P-p)/(Q2-q),-y))
        for (p,q),(P,Q2) in zip(wet,wet[1:]+wet[:1]):
            cross=p*Q2-P*q
            A+=cross/2
            Q+=(p+P)*cross/6
    return .2*A,.2*Q

def pressure(y,phi,x):
    # Counterclockwise faces. Integrate linearly varying gauge pressure
    # along each wet edge and take its moment about the mass centre.
    c,s=np.cos(phi),np.sin(phi)
    gx=(.36+1.5*x)/11.5
    loads=[]
    for d,b in [(-.18,.05),(.18,.075)]:
        points=[(u*c-z*s,u*s+z*c)
                for u,z in [(d-b-gx,-.2+.15/11.5),(d+b-gx,-.2+.15/11.5),
                            (d+b-gx,.2+.15/11.5),(d-b-gx,.2+.15/11.5)]]
        fx=fy=tau=0
        for (u,v),(U,V) in zip(points,points[1:]+points[:1]):
            h,k=-y-v,-y-V
            split=np.divide(h,h-k,out=np.zeros_like(h),where=(h>0)!=(k>0))
            a=np.where(h>0,0,split)
            bnd=np.where(k>0,1,split)
            du,dv=U-u,V-v
            for node in (-1/math.sqrt(3),1/math.sqrt(3)):
                t=(a+bnd+node*(bnd-a))/2
                w=9810*.2*(h-t*dv)*(bnd-a)/2
                fx-=dv*w
                fy+=du*w
                tau+=((u+t*du)*du+(v+t*dv)*dv)*w
        loads.append((fx,fy,tau))
    return loads

def check(tag,folder):
    d=loadmat(root/folder/(tag+'.mat'),chars_as_strings=False)
    names=[''.join(i).strip() for i in d['name'].T]
    def series(key):
        k,j=d['dataInfo'][:2,names.index(key)]
        return np.sign(j)*d['data_'+str(k)][abs(j)-1]
    t=d['data_2'][0]
    def param(k):return series(k)[0]
    x=param('payloadX')
    J=sum(m*((w*w+.16)/12+(u-(.36+1.5*x)/11.5)**2+(.15/11.5)**2)
          for u,w,m in [(-.18,.1,4),(.18,.15,6)])+1.5*((x-(.36+1.5*x)/11.5)**2+(.1-.15/11.5)**2)
    y=series('raft.r[2]')-param('level')
    phi=series('raft.phi')
    assert max(abs(series('raft.r[1]')))<1e-11
    v,q=np.array([polygon(h,a,x) for h,a in zip(y,phi)]).T
    force=max(abs(9810*v-11.5*(series('raft.a[2]')+9.81)))
    torque=max(abs(9810*q-J*series('raft.z')))
    loads=pressure(y,phi,x)
    for i,(fx,fy,_) in enumerate(loads,1):
        force=max(force,max(abs(fx)),max(abs(fy-series(f'hull[{i}].lift'))))
    torque=max(torque,max(abs(sum(row[2] for row in loads)-J*series('raft.z'))))
    drift=np.ptp(series('energy'))
    assert force<1e-9 and torque<1e-10 and drift<2e-6
    if tag=='balanced':assert max(abs(phi))<1e-10 and np.ptp(y)<1e-10
    if tag=='dry':assert v[0]==0 and max(v)>.01
    def rhs(_,state):
        h,a,w,r=state
        V,M=polygon(h,a,x)
        return w,r,9810*V/11.5-9.81,9810*M/J
    sol=solve_ivp(rhs,[0,5],[param('height'),param('release'),0,0],method='DOP853',
                  dense_output=True,rtol=1e-12,atol=1e-14,max_step=.005)
    assert sol.success
    dy,da=np.max(abs(sol.sol(t)[:2]-[y,phi]),axis=1)
    print(folder,tag,force,torque,dy,da)
    assert max(dy,da)<(1e-5 if folder=='base' else 1e-6)
    return dict(force_N=force,torque_Nm=torque,height_m=dy,angle_rad=da,energy_J=drift),y,phi
results={}
for folder in ('base','tight','fine'):
    runs={tag:check(tag,folder) for tag in ('eccentric','relocated','datum','frame','balanced','capsize','dry')}
    delta=max(np.max(abs(a-b)) for key in ['datum','frame','relocated'] for a,b in zip(runs['eccentric'][1:],runs[key][1:]))
    assert delta<1e-7
    results[folder]={k:v[0] for k,v in runs.items()}|dict(relocationError=delta)
(root/'asym.json').write_text(json.dumps(results,indent=2))
