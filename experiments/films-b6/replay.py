"""Read-only verification of this milestone's archived builds, results and viewer packets."""
import hashlib
import json
import struct
from pathlib import Path

import numpy as np
from scipy.io import loadmat

here = Path(__file__).resolve().parent
repo = here.parents[1]
results = here / 'results'
w = results / 'five'
references = 0
for build in ('one', 'two', 'three', 'four', 'five'):
    root = results / build
    for name, digest in json.loads((root / 'sources.json').read_text()).items():
        file = Path(name)
        paths = [repo / file, here / file]
        if build != 'five':
            paths.append(root / 'draft' / file.name)
            if name == 'Sollab/Fluids/package.mo':
                paths.append(results / 'one/draft/package.mo')
        assert any(p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest() == digest
                   for p in paths), (build, name)
        references += 1

cases = rows = refusals = 0
summary = {}
for path in sorted(w.glob('*/metrics.json')):
    run = path.parent
    summary[run.name] = json.loads(path.read_text())
    for tag, record in summary[run.name].items():
        log = (run / (tag + '.log')).read_text()
        if 'refused' in record:
            assert record['refused'] in log and 'LOG_ASSERT' in log
            refusals += 1
            continue
        data = loadmat(run / (tag + '.mat'), chars_as_strings=False)
        keys = [''.join(a).strip() for a in data['name'].T]
        t = data['data_2'][0]
        assert t.dtype.itemsize == 8 and min(np.diff(t)) >= 0
        assert np.isfinite(data['data_2']).all() and len(t) == record['rows']
        cases += 1
        rows += len(t)

        def y(key):
            table, i = data['dataInfo'][:2, keys.index(key)]
            return np.sign(i)*data['data_' + str(table)][abs(i)-1]

        if run.name.startswith('path'):
            x = np.array([y('r[1]'), y('r[2]')])/.005
            assert max(abs(x[:, -1] - record['final'])) < 1e-12
            p = 101325 + 36*(1 + .99*np.log(x))/x
            volume = 4*np.pi*.005**3/3
            amount = (p*volume*x**3).sum(axis=0) + .04*y('centre')
            target = 2*volume*101361 + .04*(101360.90213395655 + record['offset'])
            assert max(abs(amount-target)) < 3e-9
            assert max(abs(p[:, -1]-y('centre')[-1])) < 1e-7
            assert (abs(x[0,-1]-x[1,-1]) > .1) == bool(record['branch'])
        elif run.name.startswith('heat'):
            assert np.any((abs(t[1:]-10)<1e-7) & (np.diff(t)==0))
            if tag in ('f4', 'f5', 'f10'):
                assert abs(y('T')[-1]-302.9517307) < 1e-6
            if tag == 'f9':
                assert max(abs(y('surface.Q_flow'))) == 0
        elif run.name.startswith('ctrl'):
            for i in [1, 2]:
                cell = f'cell[{i}].'
                assert max(abs(y(cell+'p')-101325-2*i*y(cell+'gamma')/y(cell+'r'))) < 1e-8
        elif run.name == 'packed':
            b = (run / (tag+'.bin')).read_bytes()
            n = struct.unpack_from('<I', b)[0]
            h = json.loads(b[4:4+n])
            start = (11+n)//8*8
            assert np.array_equal(t, np.frombuffer(b, '<f8', len(t), start))
            s = np.frombuffer(b, '<f4', len(t)*3*19, start+8*len(t)).reshape(-1, 3, 19)
            for i, item in enumerate(h['shapes']):
                if item['type'] == 'sphere':
                    key = item['id']
                    diameter = 800*y('r') if key == 'sphere' else 160*y(key.replace('spheres','r'))
                    assert max(abs(s[:, i, 12] - diameter)) < 1e-7

assert (cases, rows, refusals) == (70, 91164, 14)
print('PASS', references, 'references,', cases, 'runs,', rows, 'rows,', refusals, 'refusals')
if (here/'evidence.json').exists():
    assert summary == json.loads((here/'evidence.json').read_text())
