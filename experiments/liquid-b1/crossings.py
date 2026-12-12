"""Replay the double reversal with two native output grids and an independent ODE."""
from build_b1 import *
from native_toolchain import require_effective_overrides,require_overrides_applied
from scipy.io import loadmat
from scipy.optimize import brentq
from scipy.integrate import solve_ivp, quad
import xml.etree.ElementTree as ET
import numpy as np
import math
assert __debug__ and all(a.isalnum() for a in sys.argv[1:])
w=here/'results'/sys.argv[1]
out=w/sys.argv[2]
out.mkdir()

def solve(gap,factor):
    R=.001
    r=R-gap
    # Integrate the fully developed annular velocity profile per unit pressure gradient.
    def integrand(x):
        return 2*math.pi*x*(R**2-x**2-(R**2-r**2)*math.log(R/x)/math.log(R/r))/.004
    damping=math.pi*(R**2-r**2)/(1000*quad(integrand,r,R,epsabs=1e-24)[0])
    def rhs(t,y):
        h,v=y
        return [v,(.146/(1000*gap)-9.81*h-damping*h*v-max(v,0)**2)/(h+factor*gap)]
    ref=solve_ivp(rhs,(0,.6),(0,0),method='Radau',rtol=1e-10,atol=1e-13,dense_output=True)
    assert ref.success
    return ref.sol

def native(r,dt):
    tag=f'gap{round((.001-r)*1e6)}step{round(dt*1e6)}'
    mat=out/(tag+'.mat')
    xml=ET.parse(w/'AnnularCapillary_init.xml')
    xml.find('DefaultExperiment').attrib.update(stopTime='0.6',stepSize=str(dt),tolerance='1e-11')
    init=out/(tag+'.xml')
    xml.write(init,encoding='utf-8',xml_declaration=True)
    result=subprocess.run([w/'AnnularCapillary.exe','-f='+str(init),'-r='+str(mat),f'-override=innerRadius={r}'],cwd=w,env=env(w),capture_output=True,text=True,timeout=60)
    log=result.stdout+result.stderr
    (out/(tag+'.log')).write_text(log)
    result.check_returncode()
    require_overrides_applied(log)
    require_effective_overrides(mat,dict(innerRadius=r))
    z=loadmat(mat,chars_as_strings=False)
    i=z['dataInfo'][1,[''.join(a).strip() for a in z['name'].T].index('annulus.h')]
    t=z['data_2'][0]
    assert abs(t[-1]-.6)<1e-12 and np.all(np.diff(t)>=0)
    return t,np.sign(i)*z['data_2'][abs(i)-1]

report={}
for factor in [.5,1,2]:
    a,b=solve(.00025,factor),solve(.00035,factor)
    def diff(t):return a(t)[0]-b(t)[0]
    roots=[brentq(diff,.0001,.08),brentq(diff,.1,.6)]
    report[str(factor)]=roots
    if factor!=1:continue
    for dt in [.0001,.00005]:
        t,x=native(.00075,dt)
        u,y=native(.00065,dt)
        assert np.array_equal(t,u)
        d=x-y
        ix=np.flatnonzero(d[:-1]*d[1:]<0)
        assert len(ix)==2 and d[1]>0 and d[-1]>0
        measured=t[ix]-d[ix]*(t[ix+1]-t[ix])/(d[ix+1]-d[ix])
        assert np.max(abs(measured-roots))<1e-6
        err=max(np.max(abs(x-a(t)[0])),np.max(abs(y-b(t)[0])))
        assert err<1e-8
        report['grid'+str(dt)]=dict(seconds=list(measured),maxError_m=err,heights_mm=[
            [s,1000*np.interp(s,t,x),1000*np.interp(s,t,y)] for s in [.005,.1,.5]])
print(report)
(out/'crossings.json').write_text(json.dumps(report,indent=2))
