"""Verify float32 geometry against native float64 results, including event rows."""
import json
import os
import struct
import sys
import numpy as np
from cases import peak, drive, cycle


def check(run, packet):
    for tag,params in [('design',dict(direction=1)),('pump',{}),('heating',dict(G=3)),
                       ('strong',dict(G=30)),('stalling',{}),('freezing',dict(torque=75)),
                       ('cutoff',dict(releaseAt=5))]:
        cylinder = tag in ('design','pump','heating','strong')
        name = 'Cycle' if cylinder else 'Drive'
        t,y,m = run(name,tag,24 if cylinder else 60,.005 if cylinder else .01,**params)
        (cycle if cylinder else drive)(t,y,m)
        data = packet(name,tag)
        size = struct.unpack_from('<I',data)[0]
        header = json.loads(data[4:4+size])
        pos = (size+11)//8*8
        assert np.array_equal(np.frombuffer(data,'<f8',len(t),pos),t)
        count=len(header['shapes'])
        tiles=np.frombuffer(data,'<f4',len(t)*count*19,pos+8*len(t)).reshape(-1,count,19)
        by={item['id']:tiles[:,i].astype(float) for i,item in enumerate(header['shapes'])}
        assert len(by)==count and np.isfinite(tiles).all()
        if cylinder:
            l=20*y('gas.V')
            assert peak(y('chamber.clipResidual'))<1e-9
            error=max(peak(by['chamber.tile'][:,12]-l),
                      peak(by['head.boxShape'][:,9]+.46-l),
                      peak(by['contact.tile'][:,12]-l*(y('stage')%2)))
        else:
            f=y('payload.f_liq')
            phi=y('wheel.phi')
            tip=by['tip.boxShape']
            error=max(peak(by['liquid.fill.tile'][:,12]-.5*f),
                      peak(by['frozen.fill.tile'][:,12]-.5*(1-f)),
                      peak(tip[:,9]+.02-.2*np.cos(phi)),peak(tip[:,10]-.2*np.sin(phi)))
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
