from native import run, out, metrics, np, json, repo, build_dir
import os,struct,sys
os.environ['SOLLAB_REPO']=str(repo)
sys.path.insert(0,str(repo.parent/'live-pilot'))
from scene_packer import pack_scene_binary
t,y,m=run('View','demo',8,.004)
data,header,_=pack_scene_binary(out/'demo.mat',build_dir/'View_visual.xml',model_meta={})
offset=(struct.unpack_from('<I',data)[0]+11)//8*8
assert np.array_equal(np.frombuffer(data,'<f8',len(t),offset),t)
n=len(header['shapes'])
arr=np.frombuffer(data,'<f4',len(t)*n*19,offset+8*len(t)).reshape(-1,n,19).astype(float)
shapes={v['id']:arr[:,i] for i,v in enumerate(header['shapes'])}
print(list(shapes))
assert n==10 and np.isfinite(arr).all()
for i in [1,2]:
    x=y(f'test[{i}].x')/30
    E=y(f'test[{i}].delivered')
    for k,origin,length in [('wall',x-.02,.04),('blue',-1.02,1+x),('red',x+.02,1-x),('energy',-1,2*E/6e-9)]:
        tile=shapes[f'{k}[{i}].tile']
        print(k,i,tile[0,9],tile[0,12],max(abs(tile[:,9]-origin)),max(abs(tile[:,12]-length)))
        assert max(abs(tile[:,9]-origin))<1e-7 and max(abs(tile[:,12]-length))<1e-7
        assert max(abs(y(f'{k}[{i}].clipResidual')))<1e-10
    m[str(i)]=[float(max(x)),float(x[-1]),float(E[-1])]
    assert max(x)>.1 and (x[-1]>.15 if i==1 else abs(x[-1])<.005)
(out/'demo.bin').write_bytes(data)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2))
print(m)
