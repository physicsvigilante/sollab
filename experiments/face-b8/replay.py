"""Read-only MAT/log replay. Use --record once to freeze a compact baseline."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat

assert __debug__ and sys.argv[1].isalnum()
here = Path(__file__).resolve().parent
build = here / 'results' / sys.argv[1]
read = lambda path: json.loads(path.read_text())
digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
sources = read(build/'sources.json')
for name,h in sources.items():
    assert digest((here.parents[1] if '/' in name else here)/name)==h, name
assert 'Sollab/Fluids/freeMolecularFace.mo' in sources
assert not any(v in (build/'build.log').read_text() for v in ['Warning:', 'Error:'])

def channel(k):
    i,j = data['dataInfo'][:2, names.index(k)]
    x = np.sign(j)*data['data_'+str(i)][abs(j)-1]
    return x if i==2 else np.full_like(t,x[0])

def check_case(folder, tag, m):
    global data,names,t
    log = (folder/(tag+'.log')).read_text()
    if 'refused' in m:
        assert 'LOG_ASSERT' in log and '| error' in log and m['refused'] in log
        return 0
    assert 'LOG_SUCCESS' in log and '| error' not in log
    data = loadmat(folder/(tag+'.mat'),chars_as_strings=False)
    names = [''.join(x).strip() for x in data['name'].T]
    t = data['data_2'][0]
    assert t.dtype==np.float64 and t.size==m['rows'] and np.isfinite(data['data_2']).all()
    assert t[0]==0 and np.all(np.diff(t)>=0)
    y=channel
    if folder.name.startswith(('probe','audit','bridge')):
        pA=y('p')*y('A')
        assert np.allclose(y('total')-y('extra'),pA,rtol=2e-13,atol=0)
        assert min(y('total'))>=0 and min(y('production'))>=-1e-20
        if folder.name.startswith('bridge'):
            assert max(abs(y('jIn')-y('jOut')))<1e-21
            assert max(abs(y('heat')-y('alpha')*(y('eIn')-y('eOut'))))<1e-18
            assert max(abs(y('total')-(2-y('alpha'))*y('incident')-y('alpha')*y('reemitted')))<1e-21
        if folder.name.startswith('probe'):
            for k in ('total','extra','heat','production'):
                assert np.all(y(k)==m[k])
    else:
        if tag=='demo':
            import struct
            packet=(folder/'demo.bin').read_bytes()
            size=struct.unpack_from('<I',packet)[0]
            offset=(size+11)//8*8
            assert np.array_equal(np.frombuffer(packet,'<f8',len(t),offset),t)
            arr=np.frombuffer(packet,'<f4',len(t)*10*19,offset+8*len(t)).reshape(-1,10,19)
            assert np.isfinite(arr).all()
        for prefix in (['test[1].','test[2].'] if tag=='demo' else ['']):
            w=y(prefix+'delivered')
            assert min(np.diff(w))>=-1e-18 and max(abs(y(prefix+'residual')))<1e-14
            for i in [1,2]:
                f=lambda k:y(prefix+f'face[{i}].'+k)
                assert min(f('sigma'))>=-1e-19
                assert max(abs(f('total')-f('extra')-f('p')*f('A')))<1e-20
                assert max(abs(f('reservoir.Q_flow')-f('Q')-f('F')*y(prefix+'v')))<1e-17
            if prefix or 'L' in m:
                assert max(abs(y(prefix+'entropy')-y(prefix+'produced')))<1e-16
            expected=m[prefix[5]][2] if prefix else m['E'] if 'E' in m else m.get('W',m.get('nJ'))*1e-9
            assert abs(w[-1]-expected)<1e-20
    return len(t)

summary={'sourceCount':len(sources),'bridge':sources['Bridge.mo'],'model':sources['Rig.mo'],'function':sources['Sollab/Fluids/freeMolecularFace.mo'],'suites':{}}
for suffix in ['base','fine']:
    for suite in ['power','weak','validate','edge','probe','visual','bridge']:
        folder=build/(suite+suffix)
        metrics=read(folder/'metrics.json')
        assert set(metrics)=={p.stem for p in folder.glob('*.log')}
        rows=[check_case(folder,k,m) for k,m in metrics.items()]
        summary['suites'][folder.name]=dict(accepted=len(rows)-rows.count(0),refused=rows.count(0),rows=sum(rows),metrics=metrics)
baseline=here/'evidence.json'
if '--record' in sys.argv:
    with baseline.open('x') as f:
        json.dump(summary,f,indent=2,allow_nan=False)
assert read(baseline)==summary
print({k:sum(s[k] for s in summary['suites'].values()) for k in ('accepted','refused','rows')})
