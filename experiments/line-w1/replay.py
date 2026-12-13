"""Read-only native evidence gate. --record creates a reference once."""
import json
import sys
import xml.etree.ElementTree as ET

from buildrig import here, repo, sources
from cases import sweep
from physics import validate
from saved import read
from visual import check

sys.path.insert(0, str(repo / 'tools'))
from native_toolchain import require_effective_overrides, require_overrides_applied


def replay(folder, tolerance):
    metrics = {}

    def run(name, tag, end, step, refuse='', **params):
        assert tag.isalnum() and tag not in metrics
        base = folder/tag
        root = ET.parse(base.with_suffix('.xml')).getroot()
        expected = 'Sollab.Examples.Waves.'+name if name in ('Pulse','Spring') else name
        assert root.get('modelName') == expected
        experiment = root.find('DefaultExperiment').attrib
        assert [float(experiment[k]) for k in ('stopTime','stepSize','tolerance')] == [end,step,tolerance]
        log = base.with_suffix('.log').read_text()
        require_overrides_applied(log)
        fatal = any('LOG_ASSERT' in line and '| error' in line for line in log.splitlines())
        success = 'simulation finished successfully' in log
        if refuse:
            assert fatal and not success and refuse in log and 'during initialization' in log
            assert 'division by zero' not in log.lower()
            metrics[tag] = dict(refused=refuse)
            return
        assert success and not fatal and 'LOG_ASSERT' not in log
        mat = base.with_suffix('.mat')
        require_effective_overrides(mat,params)
        t,y = read(mat)
        assert abs(t[-1]-end)<1e-10
        metrics[tag] = dict(rows=len(t))
        return t,y,metrics[tag]

    sweep(run)
    from audit import audit
    audit(run)
    assert metrics == json.loads((folder/'metrics.json').read_text())
    assert set(metrics) == {p.stem for p in folder.glob('*.log')}
    rows = sum(m.get('rows',0) for m in metrics.values())
    refused = sum('refused' in m for m in metrics.values())
    print(folder.name,len(metrics)-refused,'accepted',refused,'refused',rows,'rows')
    return dict(metrics=metrics,science=validate(folder))


if __name__=='__main__':
    assert __debug__ and sys.argv[1].isalnum()
    w = here/'results'/sys.argv[1]
    hashes = sources()
    assert hashes == json.loads((w/'sources.json').read_text())
    log = (w/'build.log').read_text()
    assert 'Error:' not in log and 'Warning:' not in log and '4.1.0' in log and '1.7.0' in log
    evidence = dict(sources=hashes,base=replay(w/'standard',1e-10),tight=replay(w/'fine',1e-11),
                    scenes=check(w/'fine'))
    assert replay(w/'repeat',1e-11) == evidence['tight']
    for tag in ['Springheavy','Pulseuniform','Pulsefree','Pulsestep']:
        assert evidence['tight']['science'][tag]['drift'] < evidence['base']['science'][tag]['drift']
    path = here/'evidence.json'
    if '--record' in sys.argv:
        with path.open('x') as f:
            json.dump(evidence,f,indent=2,allow_nan=False)
    else:
        assert evidence == json.loads(path.read_text())
    print('PASS',len(hashes),'input digests, repeated metrics and',len(evidence['scenes']),'packets')
