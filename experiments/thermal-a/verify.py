"""Independent physical balances, controls and packed native animation checks."""
from scipy.io import loadmat
from run import refusals,jobs,paths,digest,scene,controls,OmcResult,sources
import json
import numpy as np
from math import pi,log

w,out=paths()
assert __debug__ and sources()==json.loads((w/'sources.json').read_text())
def near(x,y,tol):
    err=np.max(np.abs(np.asarray(x)-y))
    assert err<tol,(tag,err,tol)
def crossing(t,y):
    j=np.where(y[:-1]*y[1:]<=0)[0][-1]
    return t[j]-y[j]*(t[j+1]-t[j])/(y[j+1]-y[j])
def color(key,q):
    q=np.clip(q,0,1)
    near(shape(key)[:,16:19],np.column_stack([30+216*q,136-38*q,220-173*q]),3e-5)
def shape(key):return data[:,ids.index(key)]
def length(key,x):near(shape(key)[:,12],x,2e-7)
def profile(key,src,n,lo,hi):
    for i in range(1,n+1):
        color(f'{key}.tile[{i}].tile',(a(src.format(i))-lo)/(hi-lo))
def compare(other,k):
    with OmcResult(out/(other+'.mat')) as ref:
        near(t,ref.trajectory('time'),1e-8)
        near(a(k),ref.trajectory(k),1e-7)
report={}
for tag,(model,params) in jobs.items():
    f=out/(tag+'.mat')
    rec=json.loads((out/(tag+'.json')).read_text())
    assert rec['model']==model and rec['parameters']==params and digest(f)==rec['mat']
    assert digest(w/(model+'_visual.xml'))==rec['xml'] and digest(w/(model+'.exe'))==rec['exe']
    init=out/(tag+'_settings.xml')
    assert digest(init if init.exists() else w/(model+'_init.xml'))==rec['settings']
    raw=loadmat(f,variable_names=['data_1','data_2'])
    assert raw['data_2'].dtype==np.float64 and all(np.isfinite(raw[k]).all() for k in ['data_1','data_2'])
    times=raw['data_2'][0]
    assert len(times)==rec['rows'] and times[0]==0 and np.all(np.diff(times)>=0)
    assert abs(times[-1]-rec['seconds'])<1e-9 and sum(np.diff(times)==0)==rec['duplicates']
    view=model not in controls
    result=report[tag]={'rows':rec['rows'],'event_duplicates':rec['duplicates']}
    if view:
        ts,ids,data=scene(w,f,model)
        result['shapes']=len(ids)
    with OmcResult(f) as z:
        a=z.trajectory
        t=a('time')
        if view:assert np.array_equal(ts,t)
        if model=='IcePulse':
            near(a('ice.H'),-84+42*t,1e-6)
            near(a('ice.f_liq'),np.maximum(0,42*t-84)/2688,1e-7)
            length('melted.fill.tile',.4*a('ice.f_liq'))
            near(a('ice.f_liq')[-1]*8,1,1e-7)
        elif model=='Exchange':
            diff=80*np.exp(-params.get('G',10)*t/120)
            near(a('a.T'),325.15+.6*diff,2e-5)
            near(a('b.T'),325.15-.4*diff,2e-5)
            color('blocks.tile[1].tile',(a('a.T')-293.15)/80)
        elif model in ('Calorimetry','NoView'):
            T=params.get('waterStart',313.15)
            near(840*(a('water.T')-T)+a('ice.H')+2100,0,1e-4)
            heat=840*(T-273.15)-2100
            near(a('ice.f_liq')[-1],min(1,heat/33400),2e-6)
            near(a('water.T')[-1],273.15+max(0,heat-33400)/1260,1e-5)
            if view:length('melted.fill.tile',.4*a('ice.f_liq'))
            else:compare('Calorimetry','ice.H')
        elif model=='Compression':
            V=a('gas.V')
            near(a('gas.T')*(V/.01)**.4,300,2e-5)
            near(.4*20.785*(a('gas.T')-300)+5*a('piston.v')**2+
                 (99768+params.get('push',300)/.01)*(V-.01),0,.0002)
            length('bore.gas.tile',V/.01)
            near(shape('bore.piston.boxShape')[:,9],a('piston.s'),2e-7)
        elif model=='Equalization':
            near(a('level1'),.5+.4*np.exp(-4*t),2e-6)
            near(a('level1')+a('level2'),1,1e-7)
            near(a('level1')*a('T1')+a('level2')*a('T2'),311.15,1e-4)
            for i,key in enumerate(['left','right'],1):
                length(key+'.liquid.tile',a('level'+str(i)))
                color(key+'.liquid.tile',(a('T'+str(i))-293.15)/20)
        elif model=='Drainage':
            ratio=pi*.02**2/.1
            near(a('tank.level'),(1-ratio*np.sqrt(20/(1+params.get('loss',3)-ratio**2))*t/2)**2,1e-6)
            length('view.liquid.tile',a('tank.level'))
        elif model in ('Rise','NoRiseView'):
            for name,member in [('radius','r'),('gravity','g'),('density','rho'),
                                ('theta','theta'),('viscosity','mu'),('pickup','pickup'),('sigma','sigma')]:
                near(a('tube.'+member),a(name),1e-12)
                if name in params:near(a(name),params[name],1e-12)
            near(a('tube.entrance'),a('radius'),1e-12)
            h=a('tube.h');H=a('tube.equilibrium')[0]
            residual=a('tube.kinetic')+a('tube.potential')+a('lost')-h*a('tube.suction.f_constant')
            near(residual/(H*a('tube.suction.f_constant')),0,1e-5)
            assert min(np.diff(a('lost')))>=-1e-13
            if tag in ('Thin','ThinOff','Angle','Iodide'):
                target={'Angle':.0375,'Iodide':.05*np.sqrt(3)/(.00015*667*10)}.get(tag,.075)
                near(H,target,1e-10);near(h[-1],target,2e-6)
            if tag=='Reversible':near(max(h)/H,2,1e-5)
            if tag=='Rise':near(max(h)/H,1.25028,2e-5)
            if view:
                length('view.liquid.tile',h)
                near(shape('mark.boxShape')[:,10],H,1e-7)
                assert np.all(h<=shape('view.left.boxShape')[:,13])
            else:compare('Thin' if tag=='ThinOff' else 'Rise','tube.h')
            result.update(peak_m=max(h),end_m=h[-1])
        elif model in ('HollowCylinder','FineCylinder'):
            R=params.get('R',.1)
            radial=-a('radial.b.Q_flow'); axial=-a('axial.b.Q_flow')
            near(radial[-1],40*pi/log(R/.01),.01)
            near(axial[-1],2000*pi*(R**2-.01**2),.01)
            if tag!='Wide':
                tp=crossing(t,radial-axial);te=crossing(t,a('difference'))
                near(tp,161.912,.3 if view else .08);near(te,269.744,.15 if view else .04)
                result.update(power_s=tp,energy_s=te)
            if view:
                for k,v in [('top','radial'),('bottom','axial')]:
                    profile(k,v+'.cell[{}].T',24,293.15,313.15)
        elif model=='Insulation':
            b=params.get('b',.02)
            Q=400*pi/((200-1/b)/.16+1/(16*b*b))
            near(a('loss'),Q,1e-8)
            result['W']=Q
        elif model in ('Branches','FineBranches'):
            near(a('balance'),0,1e-5)
            tp=crossing(t,a('cold.port.Q_flow')-a('ref.port.Q_flow'));te=crossing(t,a('B')-a('A'))
            near(tp,2.471,.002);near(te,3.629,.003)
            result.update(power_s=tp,energy_s=te)
            if view:
                for key,k in [('plainLeft','A'),('branchedLeft','B')]:
                    length(key+'.fill.tile',np.maximum(0,1-a(k)/133.9088))
        elif model=='Hammer':
            duration=params.get('closure',.04)
            def ramp(x):return np.clip((x-.001)/duration,0,1)
            for i in range(1,21):
                tau=.01*i/20
                # Alternating images, zero pressure at inlet and imposed flow at exit.
                dp=sum((-1)**j*(ramp(t-.01+tau-.02*j)-ramp(t-.01-tau-.02*j)) for j in range(7))
                p=a(f'dp[{i}]')/50000
                near(p,dp,1e-5)
                color(f'segment[{i}].tile',.5+.5*p)
            result['residual_Pa']=max(abs(p[t>.07]))*50000
        else:raise AssertionError(tag)
    print(tag,result)
for name,override,expected in refusals:
    log=(out/('negative'+name+'.log')).read_text()
    assert 'LOG_ASSERT' in log and expected in log
assert report['Insulation']['W']>max(report[k]['W'] for k in ('Above','Below'))
(out/'verified.json').write_text(json.dumps(report,indent=2))
