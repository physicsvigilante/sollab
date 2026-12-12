"""Qualify animation packets without changing the running viewer."""
from native import run, out, metrics, json, np, build_dir, repo
import os, sys, struct
os.environ["SOLLAB_REPO"] = str(repo)
sys.path.insert(0,str(repo.parent/'live-pilot'))
from scene_packer import pack_scene_binary

for tag,name,params in [('small','Pair',dict(bias=.04)),('large','Pair',dict(bias=.12)),
                        ('weak','Pulse',dict(G=1e-6)),('strong','Pulse',dict(G=.001))]:
    end,step=(60000,10) if name=='Pair' else (30,.02)
    t,y,d=run(name,tag,end,step,**params)
    payload,h,_=pack_scene_binary(out/(tag+'.mat'),build_dir/(name+'_visual.xml'),model_meta={})
    offset=(struct.unpack_from('<I',payload)[0]+11)//8*8
    assert np.array_equal(t,np.frombuffer(payload,'<f8',len(t),offset))
    s=np.frombuffer(payload,'<f4',len(t)*3*19,offset+8*len(t)).reshape(-1,3,19).astype(float)
    shapes={item['id']:s[:,i] for i,item in enumerate(h['shapes'])}
    def check(key,diameter,c):
        z=shapes[key]
        assert max(abs(z[:,9]+z[:,12]/2-c))<1e-7
        assert np.max(abs(z[:,12:15]-diameter[:,None]))<1e-7
    if name=='Pair':
        for i in (1,2):
            check(f'spheres[{i}]',160*y(f'r[{i}]'),(2*i-3)*.8)
        d.update(left=y('r[1]')[-1]*1000,right=y('r[2]')[-1]*1000,charge=y('centre')[0]-101325)
        assert (d['left']-d['right']>3)==(tag=='large')
    else:
        check('sphere',800*y('r'),-.55)
        for key,temp in [('gasRise.tile','T'),('filmRise.tile','Tf')]:
            assert max(abs(shapes[key][:,12]-(.01+.04*(y(temp)-300))))<1e-7
        d.update(gas=y('T')[500],film=y('Tf')[500])
    print(tag,d)
    (out/(tag+'.bin')).write_bytes(payload)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
