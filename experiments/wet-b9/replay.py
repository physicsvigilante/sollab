"""Replay the release harness from preserved outputs without an OMC install."""
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from saved import read,here
import cases
import visual

def replay(folder,tol):
    metrics = {}
    def run(name,tag,end,step,refuse="",**params):
        log = (folder/(tag+".log")).read_text()
        xp = ET.parse(folder/(tag+".xml")).find("DefaultExperiment")
        assert float(xp.get("tolerance"))==tol and float(xp.get("stepSize"))==step
        assert float(xp.get("stopTime"))==end and tag not in metrics
        fatal = any("LOG_ASSERT" in line and "| error" in line for line in log.splitlines())
        if refuse:
            assert fatal and refuse in log,tag
            metrics[tag] = {"refused":refuse}
            return
        assert not fatal and "simulation finished successfully" in log and "| error" not in log
        assert all("You are overriding" in line for line in log.splitlines() if "| warning" in line),tag
        t,y=read(folder/(tag+".mat"))
        assert abs(t[-1]-end)<1e-9
        for k,v in params.items():
            assert abs(y(k)[0]-v)<=1e-12*max(abs(v),1), (tag,k)
        metrics[tag] = {"rows":len(t)}
        return t,y,metrics[tag]
    if folder.name=="packets":
        visual.check(run,lambda tag:(folder/(tag+".bin")).read_bytes())
    else:
        cases.suite(run)
    assert metrics==json.loads((folder/"metrics.json").read_text())
    print(folder.name,len(metrics),sum(m.get("rows",0) for m in metrics.values()),
          {k:max(m[k] for m in metrics.values() if k in m) for k in
           ["energy","impulse","entropy","heat","geometry"] if any(k in m for m in metrics.values())})
    return metrics

def main(build):
    sources=json.loads((build/"sources.json").read_text())
    for key,h in sources.items():
        path=(here.parents[1] if "/" in key else here)/key
        assert hashlib.sha256(path.read_bytes()).hexdigest()==h,key
    log=(build/"build.log").read_text()
    assert "Error:" not in log and "Warning:" not in log
    for model in ("Bench","WetPiston","FixedStart"):
        states=[v.get("name") for v in ET.parse(build/(model+"_init.xml")).iter("ScalarVariable")
                if v.get("classType")=="rSta"]
        assert ("water.U" if model=="WetPiston" else "gas.U") in states
    print(len(sources),"source hashes")
    evidence=dict(sources=sources,runs={k:replay(build/k,tol) for k,tol in
                    [("base",1e-10),("tight",1e-12),("packets",1e-10)]})
    path=here/"release.json"
    if "--record" in sys.argv:
        with path.open("x") as f:
            json.dump(evidence,f,indent=2,allow_nan=False)
    assert json.loads(path.read_text())==evidence

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main(here/"results"/sys.argv[1])
