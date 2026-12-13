"""Verify float32 geometry against native float64 results, including event rows."""
import json
import os
import struct
import sys
import numpy as np

def check(run, packet):
    for tag,params in [('shell',{}),('red',dict(lo=3e-6,hi=8e-6))]:
        name = 'Shell'
        t,y,m = run(name,tag,3600,2,**params)
        data = packet(name,tag)
        size = struct.unpack_from('<I',data)[0]
        header = json.loads(data[4:4+size])
        pos = (size+11)//8*8
        assert np.array_equal(np.frombuffer(data,'<f8',len(t),pos),t)
        count=len(header['shapes'])
        tiles=np.frombuffer(data,'<f4',len(t)*count*19,pos+8*len(t)).reshape(-1,count,19)
        by={item['id']:tiles[:,i].astype(float) for i,item in enumerate(header['shapes'])}
        assert len(by)==count and np.isfinite(tiles).all()

        error=0.
        for i in (1,2):
            shape=by[f'bar[{i}].tile']
            assert max(abs(y(f'bar[{i}].clipResidual')))==0
            error=max(error,float(max(abs(shape[:,12]-300/y(f'T[{i}]')))))
        assert error<1e-7,(tag,error)
        m['geometry']=error


if __name__=='__main__':
    from native import run,out,metrics,repo,build_dir
    os.environ['SOLLAB_REPO']=str(repo)
    sys.path.insert(0,str(repo.parent/'live-pilot'))
    from scene_packer import pack_scene_binary
    def packet(name,tag):
        data,_,_=pack_scene_binary(out/(tag+'.mat'),build_dir/(name+'_visual.xml'),model_meta={})
        (out/(tag+'.bin')).write_bytes(data)
        return data
    check(run,packet)
    (out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
    print(len(metrics),'scene checks')
