"""Run and independently check native double-precision result samples, retaining event rows."""
from build_b1 import here,env
from native_toolchain import require_effective_overrides,require_overrides_applied
import math,json,subprocess,sys
import xml.etree.ElementTree as ET
import numpy as np
from scipy.io import loadmat
from scipy.integrate import solve_ivp

assert __debug__ and len(sys.argv)==3 and all(x.isalnum() for x in sys.argv[1:])
w=here/'results'/sys.argv[1]
out=w/sys.argv[2]
out.mkdir()
metrics={}
def run(name,tag,end,step,refuse='',**params):
    xml=ET.parse(w/(name+'_init.xml'))
    xml.find('DefaultExperiment').attrib.update(stopTime=str(end),stepSize=str(step),tolerance='1e-10')
    init=out/(tag+'.xml')
    xml.write(init,encoding='utf-8',xml_declaration=True)
    mat=out/(tag+'.mat')
    cmd=[w/(name+'.exe'),'-f='+str(init),'-r='+str(mat)]
    if params:cmd.append('-override='+','.join(f'{k}={v}' for k,v in params.items()))
    r=subprocess.run(cmd,cwd=w,env=env(w),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=60)
    (out/(tag+'.log')).write_text(r.stdout)
    require_overrides_applied(r.stdout)
    if refuse:
        assert r.returncode and refuse in r.stdout,(tag,r.stdout[-600:])
        metrics[tag]=dict(refused=refuse)
        return
    assert not r.returncode,(tag,r.stdout[-600:])
    require_effective_overrides(mat,params)
    data=loadmat(mat,chars_as_strings=False)
    names=[''.join(row).strip() for row in data['name'].T]
    t=data['data_2'][0]
    assert t.dtype.itemsize==8 and np.all(np.diff(t)>=0) and t[0]==0 and abs(t[-1]-end)<1e-9
    assert np.isfinite(data['data_2']).all()
    def y(key):
        table,i=data['dataInfo'][:2,names.index(key)]
        return np.sign(i)*data['data_'+str(table)][abs(i)-1] if table==2 else np.full_like(t,np.sign(i)*data['data_1'][abs(i)-1,0])
    metrics[tag]=dict(rows=len(t))
    return t,y,metrics[tag]

def check(z,key,val,limit):
    z[key]=float(np.max(np.abs(val)))
    print(key,z[key],flush=True)
    assert z[key]<limit,(key,z[key],limit)

for tag,k,u,F in [('pickup',1,0,.01),('free',0,-.06,0),('return',1,-.06,0),('reverse',.6,-.06,.01)]:
    t,y,z=run('Drive',tag,.3,.0005,k=k,initialSpeed=u,force=F)
    h,v=y('plug.h'),y('plug.v')
    check(z,'balance_J',F*(h-.04)+.0025*u*u-y('plug.kinetic')-y('lost'),1e-10)
    assert min(y('plug.loss'))>=0 and np.min(np.diff(y('lost')))>=-1e-12
    if tag=='reverse':assert min(v)<0<max(v)
    else:
        exact={'pickup':np.sqrt(.05**2+F*t*t/.1),'free':(.05**1.5+1.5*np.sqrt(.05)*u*t)**(2/3),'return':.05+u*t}[tag]
        check(z,'length_m',h+.01-exact,2e-8)
for tag,mu in [('slow',.1),('mid',.001),('fast',0)]:
    t,y,z=run('Wick',tag,6.2,.0005,mu=mu)
    b=8*mu/(1000*.0008**2)
    C=2*.072/(1000*.0008)
    exact=np.sqrt(1e-14+(2*C*(b*t+np.expm1(-b*t))/b**2 if b else C*t*t))
    check(z,'length_m',y('plug.h')-exact,1e-7)
    def crossing(x):return np.interp(x,y('plug.h'),t)
    z['ratio']=crossing(.04)/crossing(.01)-1
    print(tag,z['ratio'])
for deg in [30,90]:
    t,y,z=run('Wick','slope'+str(deg),3,.001,angle=math.radians(deg),mu=.002)
    H=.18/(9.81*math.sin(math.radians(deg)))
    check(z,'equilibrium_m',y('plug.h')[-1]-H,1e-7)
    h=y('plug.h')
    check(z,'balance_J',2*math.pi*.0008*.072*(h-1e-7)-y('plug.kinetic')-y('lost')-.5*1000*math.pi*.0008**2*9.81*math.sin(math.radians(deg))*(h*h-1e-14),1e-10)
for tag,k in [('reversible',0),('inelastic',1)]:
    t,y,z=run('Rise',tag,.21,.00005,viscosity=0,pickup=k)
    H=.18/9.81
    e=.0008
    peak=2*H if k==0 else np.roots([1/3,(e-H)/2,-H*e]).max()
    check(z,'peak_m',max(y('tube.h'))-peak,1e-7)
for tag,r,step in [('ring',.00075,.005),('wide',.00065,.005),('fine',.00075,.001)]:
    t,y,z=run('AnnularCapillary',tag,12,step,innerRadius=r)
    R=.001
    H=.146/(9810*(R-r))
    # Independent radial velocity quadrature for the steady annulus mobility.
    from scipy.integrate import quad
    mobility=quad(lambda x:2*math.pi*x*(R*R-x*x-(R*R-r*r)*math.log(R/x)/math.log(R/r)),r,R,epsabs=1e-25)[0]/.004
    decay=math.pi*(R*R-r*r)/(1000*mobility)
    def ode(_,state):
        h,v=state
        return [v,(9.81*(H-h)-decay*h*v-max(v,0)*v)/(h+R-r)]
    sol=solve_ivp(ode,(0,12),(0,0),method='Radau',dense_output=True,rtol=1e-10,atol=1e-12)
    assert sol.success
    check(z,'radau_m',y('annulus.h')-sol.sol(t)[0],1e-7)
    z.update(H=H,t90=float(np.interp(.9*H,y('annulus.h'),t)))
    print(tag,z)
assert abs(metrics['ring']['t90']-metrics['fine']['t90'])<2e-6
assert metrics['ring']['H']>metrics['wide']['H'] and metrics['ring']['t90']>metrics['wide']['t90']
t,y,z=run('Irodov2167','sealed',18,.003)
for i,d in enumerate([.007,.11*14600/(101325+14600),.022],1):
    h=y(f'water[{i}].h')[-1]
    check(z,'pressure_Pa'+str(i),14600+9810*(d-h)-101325*h/(.11-h),.1)
t,y,z=run('CapillaryFirstPeak','matched',.65,.0002)
a,b=y('tube[1].h'),y('tube[2].h')
check(z,'matched_m',a.max()-b.max(),1e-6)
assert abs(t[a.argmax()]-t[b.argmax()])>.015
z['firstTroughGap_m']=float(min(b[(t>.12)&(t<.28)])-min(a[(t>.14)&(t<.28)]))
assert z['firstTroughGap_m']>.0009
for tag,params in [('singular',dict(seed=0,extra=0)),('negative',dict(k=-1)),('dry',dict(initialSpeed=-.2,force=0))]:
    run('Drive',tag,.3,.0005,'LiquidColumn left' if tag=='dry' else 'LiquidColumn needs',**params)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2))
print(len(metrics),'cases')
