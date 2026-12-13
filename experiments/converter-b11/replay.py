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
    expected = "Sollab.Examples.Conversion."+name if name in ("Cycle","Drive") else name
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
            assert abs(y(k)[0]-v)<=1e-12*max(abs(v),1), (tag,k)
        metrics[tag] = {"rows":len(t)}
        return t,y,metrics[tag]
    if folder.name=="packets":
        visual.check(run,lambda name,tag:(folder/(tag+".bin")).read_bytes())
    else:
        cases.suite(run)
    assert set(metrics)=={f.stem for f in folder.glob("*.log")}
    assert metrics==json.loads((folder/"metrics.json").read_text())
    print(folder.name,len(metrics),sum(m.get("rows",0) for m in metrics.values()),
          {k:max(m[k] for m in metrics.values() if k in m) for k in
           ["energy","balance","entropy","timing","geometry"] if any(k in m for m in metrics.values())})
    return metrics

def main(build):
    sources=json.loads((build/"sources.json").read_text())
    for key,h in sources.items():
        path=(here.parents[1] if "/" in key else here)/key
        assert hashlib.sha256(path.read_bytes()).hexdigest()==h,key
    log=(build/"build.log").read_text()
    assert "Error:" not in log and "Warning:" not in log
    assert set(sources)=={f.relative_to(here.parents[1]).as_posix() for f in
                          (here.parents[1]/'Sollab').rglob('*') if f.suffix in ('.mo','.order')} | {
                          'experiments/thermal-a/Controls.mo'} | {f.name for f in here.glob('*.mo')}
    print(len(sources),"source hashes")
    evidence=dict(sources=sources,runs={k:replay(build/k,tol) for k,tol in
                    [("base",1e-9),("tight",1e-11),("packets",1e-11)]})
    repeat=replay(build/"repeat",1e-11)
    assert repeat==evidence["runs"]["tight"]
    assert (build/"repeat/metrics.json").read_bytes()==(build/"tight/metrics.json").read_bytes()
    path=here/"release.json"
    if "--record" in sys.argv:
        with path.open("x") as f:
            json.dump(evidence,f,indent=2,allow_nan=False)
    assert json.loads(path.read_text())==evidence

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert sys.argv[1].isalnum()
    main(here/"results"/sys.argv[1])
