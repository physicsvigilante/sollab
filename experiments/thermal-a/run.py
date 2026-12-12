"""Run named cases once per output directory, preserving full native event rows."""
from build import d,repo,cases,digest,sources,env
import sys,subprocess,json,math,xml.etree.ElementTree as ET
import numpy as np
from native_toolchain import require_overrides_applied,require_effective_overrides
sys.path.insert(0,str(repo.parent/'live-pilot'))
from scene_packer import OmcResult,pack_scene_binary
controls=['NoView','NoRiseView','FineCylinder','FineBranches']
thin={'radius':0.0002,'sigma':0.075,'gravity':10}
extra={
 'Warm':('Calorimetry',{'waterStart':323.15}),
 'Slow':('Exchange',{'G':5}),
 'Push':('Compression',{'push':150}),
 'Free':('Drainage',{'loss':0}),
 'Thin':('Rise',thin),'ThinOff':('NoRiseView',thin),
 'Angle':('Rise',{**thin,'theta':math.pi/3}),
 'Iodide':('Rise',{'radius':0.00015,'gravity':10,'density':667,'sigma':.05,'theta':math.pi/6}),
 'Reversible':('Rise',{'viscosity':0,'pickup':0}),
 'Above':('Insulation',{'b':.022}),
 'Below':('Insulation',{'b':.018}),
 'Wide':('HollowCylinder',{'R':.12}),
 'Fast':('Hammer',{'closure':.005}),
 'Long':('Hammer',{'closure':.06})}
jobs={**{k:(k,{}) for k in cases+controls},**extra}
refusals=[('Calorimetry','waterStart=270','Water must remain liquid'),
          ('Rise','pickup=-1','Invalid wetting column parameters'),
          ('Insulation','b=0.004','Invalid shell')]
def paths():
    if len(sys.argv)!=3 or not all(s.isalnum() for s in sys.argv[1:]):
        raise SystemExit('Supply build name and run name, both alphanumeric')
    w=d/'results'/sys.argv[1]
    return w,w/sys.argv[2]
def scene(w,mat,name):
    blob,h,_=pack_scene_binary(mat,w/(name+'_visual.xml'),model_meta={})
    start=(4+int.from_bytes(blob[:4],'little')+7)//8*8
    t=np.frombuffer(blob,'<f8',count=int(h['samples']),offset=start)
    ids=[a['id'] for a in h['shapes']]
    assert all(a['type']=='box' for a in h['shapes']) and len(set(ids))==len(ids)>0
    data=np.frombuffer(blob,'<f4',offset=start+t.nbytes,count=len(t)*len(ids)*19).reshape(len(t),len(ids),19)
    assert np.isfinite(data).all() and data[:,:,12:15].min()>=0
    return t,ids,data
if __name__=='__main__':
    w,out=paths()
    assert __debug__ and sources()==json.loads((w/'sources.json').read_text())
    out.mkdir()
    for tag,(name,params) in jobs.items():
        mat=out/(tag+'.mat')
        cmd=[w/(name+'.exe'),'-r='+str(mat)]
        init=w/(name+'_init.xml')
        if tag in ('Thin','ThinOff','Iodide','Angle'):
            settings=ET.parse(init)
            settings.find('DefaultExperiment').attrib.update(stopTime='60',stepSize='0.01')
            init=out/(tag+'_settings.xml')
            settings.write(init,encoding='utf-8',xml_declaration=True)
            cmd+=['-f='+str(init)]
        if name=='Hammer':cmd+=['-s=rungekutta']
        if params:cmd+=['-override='+','.join(f'{k}={v}' for k,v in params.items())]
        r=subprocess.run(cmd,cwd=w,env=env(w),capture_output=True,text=True,errors='replace',timeout=90)
        log=r.stdout+r.stderr
        (out/(tag+'.log')).write_text(log,encoding='utf8')
        if r.returncode:raise RuntimeError(tag+log[-800:])
        require_overrides_applied(log)
        require_effective_overrides(mat,params)
        xml=w/(name+'_visual.xml')
        stop=float(ET.parse(init).find('DefaultExperiment').get('stopTime'))
        with OmcResult(mat) as z:t=z.trajectory('time').copy()
        assert np.all(np.diff(t)>=0) and t[0]==0 and abs(t[-1]-stop)<1e-9
        if name in controls:assert not ET.parse(xml).findall('shape')
        else:
            times,ids,a=scene(w,mat,name)
            assert np.array_equal(t,times)
        record=dict(model=name,parameters=params,rows=len(t),duplicates=int(sum(np.diff(t)==0)),
            seconds=stop,mat=digest(mat),xml=digest(xml),exe=digest(cmd[0]),settings=digest(init))
        (out/(tag+'.json')).write_text(json.dumps(record,indent=2))
        print(tag,len(t),stop,flush=True)
    for name,override,expected in refusals:
        cmd=[w/(name+'.exe'),'-r='+str(out/('negative'+name+'.mat')),'-override='+override]
        r=subprocess.run(cmd,cwd=w,env=env(w),capture_output=True,text=True,errors='replace',timeout=30)
        log=r.stdout+r.stderr
        (out/('negative'+name+'.log')).write_text(log,encoding='utf8')
        assert r.returncode!=0 and expected in log and 'LOG_ASSERT' in log
