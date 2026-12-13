"""Replay the release harness from preserved outputs without an OMC install."""
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from saved import read,here
import cases
import visual

sys.path.insert(0, str(here.parents[1]/"tools"))
from native_toolchain import require_overrides_applied

def validate(name, tag, log, model, refuse):
    expected = "Sollab.Examples.Spectrum."+name if name in ("Shell","Exchange") else name
    assert model == expected, tag
    require_overrides_applied(log)
    fatal = any("LOG_ASSERT" in line and "| error" in line for line in log.splitlines())
    success = "simulation finished successfully" in log
    if refuse:
        assert fatal and refuse in log and not success, tag
        initialized = "initialization finished successfully" in log
        assert not initialized, tag
    else:
        assert success and not fatal and "| error" not in log, tag

def replay(folder,tol):
    metrics = {}
    def run(name,tag,end,step,refuse="",**params):
        log = (folder/(tag+".log")).read_text()
        xml = ET.parse(folder/(tag+".xml")).getroot()
        validate(name,tag,log,xml.get("modelName"),refuse)
        xp = xml.find("DefaultExperiment")
        assert float(xp.get("tolerance"))==tol and float(xp.get("stepSize"))==step
        assert float(xp.get("stopTime"))==end and tag not in metrics
        if refuse:
            metrics[tag] = {"refused":refuse}
            return
        assert all("You are overriding" in line for line in log.splitlines() if "| warning" in line),tag
        t,y=read(folder/(tag+".mat"))
        assert abs(t[-1]-end)<1e-9
        for k,v in params.items():
            assert abs(y(k)[0]-v)<=1e-13*abs(v), (tag,k)
        metrics[tag] = {"rows":len(t)}
        return t,y,metrics[tag]
    if folder.name=="packets":
        visual.check(run,lambda name,tag:(folder/(tag+".bin")).read_bytes())
    elif folder.name=="bounds":
        import edges
        edges.suite(run)
    elif folder.name.startswith("audit"):
        from audit import audit
        audit(run)
    else:
        cases.suite(run)
    assert metrics==json.loads((folder/'metrics.json').read_text()),folder
    print(folder.name,len(metrics),sum(m.get('rows',0) for m in metrics.values()))

if __name__=='__main__':
    import subprocess
    name=sys.argv[1]
    assert __debug__ and name.isalnum()
    w=here/'results'/name
    for tag,tol in [('base',1e-9),('tight',1e-11),('auditCold',1e-9),('auditTight',1e-11),('packets',1e-11),('repeat',1e-11),('bounds',1e-11)]:
        replay(w/tag,tol)
    from verify import verify
    assert verify(w/'repeat')==json.loads((here/'verified.json').read_text())['tight']
    for script,args in [('verify',[]),('limits',['limits']),('conventions',['anchors']),('conditioning',['close'])]:
        subprocess.run([sys.executable,'-B',str(here/(script+'.py')),name,*args],check=True)
