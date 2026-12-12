"""Run and independently check native double-precision result samples, retaining event rows."""
from build_b2 import here,env,sources
from native_toolchain import require_effective_overrides,require_overrides_applied
import math,json,subprocess,sys
import xml.etree.ElementTree as ET
import numpy as np
from scipy.io import loadmat


assert __debug__ and len(sys.argv) in (3,4) and all(x.isalnum() for x in sys.argv[1:3])
w=here/'results'/sys.argv[1]
out=w/sys.argv[2]
out.mkdir()

assert json.loads((w/'sources.json').read_text())==sources()
metrics={}
def run(name,tag,end,step,refuse='',**params):
    xml=ET.parse(w/(name+'_init.xml'))
    xml.find('DefaultExperiment').attrib.update(outputFormat='mat',stopTime=str(end),stepSize=str(step),tolerance=sys.argv[3] if len(sys.argv)==4 else '1e-10')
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


if len(sys.argv)==4 and sys.argv[3]=='1e-13':
    run('Twin','narrow',6,.002,spacing=.12,release=.01)
    (out/'runs.json').write_text(json.dumps(metrics,indent=2))
    sys.exit(0)
for j,d in enumerate([0,.05,-.05,.1,-.1,.2,-.2,.225,-.225,.099999999,.200000001,.175]):
    run("Sweep","s"+str(j),1,1/360,depth=d)
for j,(r,l) in enumerate([(.01,1),(.5,.02)]):
    run("Sweep","aspect"+str(j),1,1/360,depth=.005,R=r,L=l)
run("Sweep","invalid",1,.01,"Invalid hydrostatic dimensions",R=-.1)
for tag,angle,heave,speed,duration in [
    ('free',.12,0,0,8),('mirror',-.12,0,0,8),('offset',.7,.045,0,4),
    ('inverted',2.35,-.12,0,3),('drop',.22,.38,0,2),('heave',0,.015,0,5),
    ('horizontal',math.pi/2,.03,0,3),('deep',.33,-.24,.2,2)]:
    t,y,z=run("Pair",tag,duration,.002,angle=angle,heave=heave,speed=speed)
    print(tag,[(k,np.ptp(y(k+'.energy')),y(k+'.tilt')[-1]) for k in ['cylinder','prism']])
for name,x,a in [('narrow',.12,.01),('wide',.16,.01),('near',.13844,.01),('large',.16,1.2)]:
    run('Twin',name,6,.002,spacing=x,release=a)
run('Twin','overlap',1,.01,'Overlapping pontoons',spacing=.04)
for tag,angle in [('inside',.01),('outside',.02)]:
    run('Twin',tag,.1,.002,spacing=.13844,release=angle)
for tag,x,a,h,shift,level in [
    ('eccentric',.15,0,-.03,.04,0),
    ('relocated',.15,0,-.03,-.09,.32),
    ('datum',.15,0,-.03,.04,.32),
    ('frame',.15,0,-.03,-.09,0),
    ('balanced',.036,0,-.03-.15/11.5,.04,0),
    ('capsize',-.16,1.29,.07,.08,.12),
    ('dry',-.18,-.38,.43,-.04,0)]:
    t,y,z=run('Asymmetric',tag,5,.002,payloadX=x,release=a,height=h,shift=shift,level=level)
    print(tag,np.ptp(y('energy')),y('raft.z')[0],y('raft.r[2]')[-1])
for key,par in [('horizontalGravity',dict(gx=.1)),('up',dict(gy=1)),('weightless',dict(gy=0))]:
    run('Gravity',key,.1,.01,'requires vertical downward world gravity',**par)
run('Gravity','noThickness',.1,.01,'Invalid hydrostatic dimensions',depth=0)
run('Gravity','noDensity',.1,.01,'Positive fluid density required',density=0)
for key,g in [('ten',10),('moon',1.62)]:
    _,y,z=run('Gravity',key,1,.01,gy=-g)
    assert max(abs(y('hull.lift')-4*g))<1e-9 and max(abs(y('body.r[2]')))<1e-10
    z['lift_N']=y('hull.lift')[0]
_,y,z=run('Rise','rise',60,.01,radius=.0002,sigma=.075,gravity=10,theta=0,density=1000,pickup=.75,viscosity=.0011)
assert abs(y('tube.h')[-1]-.075)<2e-6
z['height_m']=y('tube.h')[-1]
run('Pair','negativeBallast',.1,.01,'Ballast must be nonnegative',ballast=-.01)
for model in ('Pair','Twin','Asymmetric'):
    _,y,z=run(model,model+'Gravity',2,.002,gravity=10)
    for name in (['cylinder.','prism.'] if model=='Pair' else ['']):
        drift=np.ptp(y(name+'energy'))
        assert drift<1e-6
        z[name+'energyRange_J']=drift
        assert abs(y(name+('water.g' if model=='Pair' else 'hull[1].g'))[0]-10)<1e-12
(out/'runs.json').write_text(json.dumps(metrics,indent=2))
