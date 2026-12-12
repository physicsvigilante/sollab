"""Cross-check native replay and convergence at shared output times."""
from pathlib import Path
from scipy.io import loadmat
import numpy as np
import json,sys,math
assert __debug__
root=Path('results')/sys.argv[1]
def series(path):
    d=loadmat(path,chars_as_strings=False)
    names=[''.join(i).strip() for i in d['name'].T]
    def y(n):
        k,j=d['dataInfo'][:2,names.index(n)]
        assert k==2
        return np.sign(j)*d['data_2'][abs(j)-1]
    return y,d['data_2'][0]
errors={}
refined={}
for tag in ['free','mirror','offset','inverted','drop','heave','horizontal','deep','narrow','wide','near','large']:
    a,t=series(root/'base'/(tag+'.mat'))
    b,u=series(root/'tight'/(tag+'.mat'))
    f,v=series(root/"fine"/(tag+".mat"))
    assert np.array_equal(t,u) and np.array_equal(u,v)
    cols=['raft.phi'] if tag in ['narrow','wide','near','large'] else ['cylinder.tilt','prism.tilt']
    errors[tag]=max(max(abs(a(n)-b(n))) for n in cols)
    refined[tag]=max(max(abs(f(n)-b(n))) for n in cols)
print(errors,refined)
from polygon import reference
ref=reference(t,.002)
assert max(abs(ref-reference(t,.003)))<1e-7
narrow={}
for name in ['base','tight','fine','narrowRef']:
    seriesFn,ts=series(root/name/'narrow.mat')
    assert np.array_equal(ts,t)
    narrow[name]=max(abs(seriesFn('raft.phi')-ref))
print(narrow)
refined['narrow']=max(abs(seriesFn('raft.phi')-series(root/'fine'/'narrow.mat')[0]('raft.phi')))
assert max(refined.values())<1e-5 and narrow['narrowRef']<1e-5

spacing=.13844
bm=(spacing**2+.05**2/3)/.2
critical=math.sqrt(.02-.05**2/3)
angle=math.atan(math.sqrt(2*(.1-bm)/bm))
J=8*((.1**2+.4**2)/12+spacing**2)
evidence=dict(narrowAgainstPolygon_rad=narrow,finestAvailablePair_rad=refined,maxAngleDifferences_rad=errors,criticalHalfSpacing_m=critical,nonzeroEquilibrium_rad=angle)
for name,t in [('inside',.01),('outside',.02)]:
    snap,_=series(root/'base'/(name+'.mat'))
    z=snap('raft.z')[0]
    exact=-8*9.81*math.sin(t)*(bm-.1+.5*bm*math.tan(t)**2)/J
    assert abs(z-exact)<1e-11 and (z>0)==(t<angle)
    evidence[name]=dict(angle=t,initialNative=z,initialExact=exact)
print(evidence)
(root/'comparison.json').write_text(json.dumps(evidence,indent=2))
