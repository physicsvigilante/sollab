"""Native scene payload checked against phase volumes and mass fraction."""
import json
import os
import struct
import sys
import numpy as np
from cases import integrate, peak, phases

def check(run, packet):
    for tag,kw in [('warm',{}),('chill',dict(delta=-25.)),('half',dict(quality=.5)),
                   ('rest',dict(delta=0.)),('weak',dict(G=500.))]:
        t,y,m=run('WetPiston',tag,2,.0005,**kw)
        x,T,p,U=phases(y,'water')
        z,v,B,P=map(y,['piston.s','piston.v','bath.T','ambient'])
        E=U-U[0]+10000*(B-B[0])+50*v*v+10000*z*z+.01*P*z+integrate(t)(1800*v*v)
        data=packet(tag)
        size=struct.unpack_from('<I',data)[0]
        header=json.loads(data[4:4+size])
        offset=(size+11)//8*8
        assert np.array_equal(np.frombuffer(data,'<f8',len(t),offset),t)
        n=len(header['shapes'])
        arr=np.frombuffer(data,'<f4',len(t)*n*19,offset+8*len(t)).reshape(-1,n,19).astype(float)
        shapes={a['id']:arr[:,i] for i,a in enumerate(header['shapes'])}
        assert n==6 and np.isfinite(arr).all()
        l=y('water.liquidVolume')/.01
        g=y('water.vapourVolume')/.01
        assert peak(l+g-1-z)<1e-10
        error=0.
        for key,start,length,row in [('liquid',-.5,l,.14),('steam',l-.5,g,.14),
                ('back',-.53,.03,.14),('head',.5+z,.03,.14),
                ('liquidMass',-.5,1-x,-.1),('steamMass',.5-x,x,-.1)]:
            tile=shapes[key+'.tile']
            assert min(tile[:,12])>0 and peak(y(key+'.clipResidual'))==0
            error=max(error,peak(tile[:,9]-start),peak(tile[:,10]-row),peak(tile[:,12]-length))
        m.update(geometry=error,energy=peak(E),travel=float(z[-1]),quality=float(x[-1]),
                 startSteamVolumeFraction=float(g[0]),finalT=float(T[-1]))
        assert error<1e-7 and peak(E)<1e-3,(tag,m)
        if tag=='rest':assert peak(z)<1e-9
        else:assert np.sign(z[-1])==np.sign(x[-1]-x[0])==np.sign(y('delta')[0])

if __name__=='__main__':
    from native import run,out,metrics,repo,build_dir
    os.environ['SOLLAB_REPO']=str(repo)
    sys.path.insert(0,str(repo.parent/'live-pilot'))
    from scene_packer import pack_scene_binary
    def packet(tag):
        data,_,_=pack_scene_binary(out/(tag+'.mat'),build_dir/'WetPiston_visual.xml',model_meta={})
        (out/(tag+'.bin')).write_bytes(data)
        return data
    check(run,packet)
    (out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
    print(metrics)
