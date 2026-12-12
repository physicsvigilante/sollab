"""Dedicated Live Viewer only. Replaces its active experiment."""
from pathlib import Path
import sys,json,base64,time
from scipy.io import loadmat
from build_b2 import here,repo,sources
sys.path.insert(0,str(repo.parent/'live-pilot'))
import mcp_client as c
assert __debug__
def call(op,**kwargs):
    return c.mcp_call('viewer_'+op,kwargs,port=18970)[0]
s=call('status')
assert s['connectedClients']==1 and Path(s['libraryRoots']['Sollab'])==repo/'Sollab'
root=here/'results'/sys.argv[1]
out=root/sys.argv[2]
out.mkdir()
assert sources()==json.loads((root/'sources.json').read_text())
for name,tag,duration,t,channels in [
    ('Pair','free',8,3.5,['cylinder.tilt','prism.tilt']),
    ('Twin','wide',6,1,['raft.phi','hull[1].lift']),
    ('Asymmetric','eccentric',5,.5,['raft.phi','raft.r[2]','hull[1].lift','hull[2].lift'])]:
    cls='Sollab.Examples.Hydrostatics.'+name
    r=call('load',className=cls,stopTime=duration,stepSize=.002,tolerance=1e-10)
    call('camera',frame='stationary',view='side',zoom=1.2)
    for case in ([tag,'balanced'] if name=='Asymmetric' else [tag]):
        if case=='balanced':
            overrides=dict(payloadX=.036,height=-.03-.15/11.5)
            r=call('set_params',variables=overrides)
            assert r['verifiedOverrides']==overrides and r['browserAck']['incremental']
        assert r['precision']=='float64' and not r['terminatedEarly'] and not r['browserAck']['incompleteScene']
        call('control',play=False,time=t)
        times=[0,t,duration]
        query=call('query',variables=channels,times=times)
        assert query['runId']==r['runId']==r['browserAck']['runId']
        d=loadmat(root/'base'/(case+'.mat'),chars_as_strings=False)
        names=[''.join(i).strip() for i in d['name'].T]
        err={}
        for key in channels:
            k,j=d['dataInfo'][:2,names.index(key)]
            assert k==2
            data=d['data_2'][abs(j)-1]*(1 if j>0 else -1)
            actual=query['results'][key]['atTimesList']
            err[key]=max(abs(data[round(ts/.002)]-sample['value']) for ts,sample in zip(times,actual,strict=True))
            assert err[key]<1e-5,err
        time.sleep(.35)
        shot=c.mcp_call_raw('viewer_snapshot',{},port=18970)[0]
        img=next(item for item in shot['content'] if item['type']=='image')
        (out/(case+'.png')).write_bytes(base64.b64decode(img['data']))
        (out/(case+'.json')).write_text(json.dumps(dict(query=query,errors=err),indent=2))
        print(case,err)
