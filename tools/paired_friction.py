"""Read native PairedFriction.Probe evidence and return Calibrated coefficients."""
import ast
import io
import numpy as np
from scipy.io import loadmat

PROBES = dict(zero={}, one=dict(d1=.1), two=dict(d2=.1), drive=dict(d3=.1),
              mixed=dict(d1=-.13, d2=.19, d3=2.31))

def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def history(raw):
    m = loadmat(io.BytesIO(raw), chars_as_strings=False)
    names = [''.join(row).strip() for row in m['name'].T]
    time = m['data_2'][0]
    def channel(name):
        table, i = m['dataInfo'][:2, names.index(name)]
        x = np.sign(i)*m['data_'+str(table)][abs(i)-1]
        require(np.isfinite(x).all(), 'Nonfinite '+name)
        return x if table == 2 else np.full_like(time, x[0])
    return time, channel

def recover(read, parameters):
    """read(relative_name) returns bytes from one fresh calibration directory."""
    code = ast.parse(read('lin/linearized_model.py').decode())
    data = {r.targets[0].id: ast.literal_eval(r.value)
            for r in code.body[0].body if isinstance(r, ast.Assign)}
    inputs = ['driveIn','force1','force2']
    require(sorted(data['inputVars']) == sorted(inputs), 'Unexpected drive/contact inputs')
    cols = [data['inputVars'].index(k) for k in inputs]
    a,b,c,d = [data['outputVars'].index(k) for k in ('acc1','acc2','speed1','speed2')]
    B,C,D = [np.asarray(data[k],dtype=float) for k in 'BCD']
    H = D[[a,b]][:,cols]
    require(np.max(abs(D[[c,d]]))<1e-10, 'Velocity feedthrough')
    require(np.max(abs(C[[a,b]]))<1e-8, 'State-dependent acceleration')
    require(np.max(abs((C[[c,d]]@B)[:,cols]-H))<1e-8, 'Velocity and acceleration disagree')
    W = -H[:,1:]
    require(np.max(abs(W-W.T))<1e-10 and np.linalg.eigvalsh(W)[0]>1e-8,
            'Nonreciprocal or singular mobility')
    for tag,offsets in dict(lin={},**PROBES).items():
        log = read(tag+'/run.log').decode()
        require('simulation finished successfully' in log and 'not possible to override' not in log,
                'Unsuccessful probe '+tag)
        t,z = history(read(tag+'/history.mat'))
        require(t[0]==0, 'Expected initial row')
        for name,value in parameters.items():
            require(abs(z(name)[0]-value)<1e-12,'Wrong calibration parameter '+name)
        q = np.array([offsets.get(name,0) for name in ('d3','d1','d2')])
        actual = np.array([z(k)[0] for k in ('F','f1','f2')])
        require(np.max(abs(q-actual))<1e-12, 'Incorrect port excitation')
        y = np.array([z(k)[0] for k in ('acc1','acc2')])
        if tag=='lin':
            bias = y
        require(np.max(abs(y-bias-H@q))<1e-9, 'Nonaffine probe response')
    return dict(wA=W[0,0], wB=W[0,1], wC=W[1,1], bA=H[0,0], bB=H[1,0],
                cA=bias[0], cB=bias[1])
