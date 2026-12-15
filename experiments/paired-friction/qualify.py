"""Native calibration and release smoke test. Supply an unused output directory."""
import sys, subprocess, json, shutil
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'tools'))
from native_toolchain import REPO,PM,OM,environment,require_overrides_applied
from paired_friction import PROBES,history,recover,require

def run(d,cmd):
    with (d/'run.log').open('xb') as log:
        subprocess.run(cmd,cwd=d,env=environment(),stdout=log,stderr=subprocess.STDOUT,check=True,timeout=150)
    msg=(d/'run.log').read_text()
    require_overrides_applied(msg)
    return msg

def qualify(d):
    require(shutil.disk_usage(REPO).free>16*2**30,'Insufficient free disk space')
    d.mkdir()
    cls='Sollab.Examples.SharedPlank.'
    script=f'''getVersion();setCommandLineOptions("-d=initialization --linearizationDumpLanguage=python --maxSizeLinearization=1000");
loadModel(Modelica,{{"4.1.0"}});loadFile("{PM.as_posix()}");loadFile("{(REPO/'Sollab/package.mo').as_posix()}");getErrorString();
buildModel({cls}Open,stopTime=.0001,numberOfIntervals=2,tolerance=1e-10);getErrorString();
buildModel({cls}Motion,stopTime=1.2,numberOfIntervals=1200,tolerance=1e-10);getErrorString();'''
    # Mode bits for (stick,-), (+,-) and (+,stick) are 8, 64 and 128.
    cases=[
        ("1.1,-1.1,2,1,2,1,1,.5,.5,0,0", (200,200,136,3)),
        ("1.3,-.7,2,1,2,1,1,.5,.5,0,0", (200,200,128,3)),
        ("5,-5,.75,-.25,.75,2,9,1,6,0,0,64", (192,64,64,2)),
        ("5,-5,.75,-.25,.75,2,9,1,6,0,0,0", (192,0,0,2)),
        ("8.175,0,17/12,1/3,11/6,5.886,5.886,3.924,3.924,0,1", (288,288,32,2)),
        ("8.175,0,17/12,1/3,11/6,5.886,5.886,3.924,3.924,0,-1", (64,64,64,1)),
    ]
    for args,_ in cases:
        script+=f"\nSollab.Mechanics.PairedFriction.assess({args}); getErrorString();"
    (d/'build.mos').write_text(script)
    log=run(d,[OM/'bin/omc.exe','build.mos'])
    require('Error:' not in log and 'Warning:' not in log,log[-1000:])
    tuples=[line.replace(" ","") for line in log.splitlines() if line.startswith("(")]
    require(tuples==[str(result).replace(" ","") for _,result in cases],log[-800:])
    def simulate(model,tag,p):
        out=d/tag
        out.mkdir()
        cmd=[d/(cls+model+'.exe'),'-inputPath='+str(d),'-s=dassl','-r=history.mat']
        if tag=='lin':cmd.append('-l=0')
        if p:cmd.append('-override='+','.join(f'{k}={v}' for k,v in p.items()))
        require('simulation finished successfully' in run(out,cmd),tag)
    for tag,p in dict(lin={},**PROBES).items():simulate('Open',tag,p)
    coeff=recover(lambda name:(d/name).read_bytes(),{})
    require(np.allclose(list(coeff.values()),[4/3,1/3,5/6,1/3,1/3,0,0],rtol=0,atol=1e-10),'Unexpected calibration')
    (d/'coefficients.json').write_text(json.dumps(coeff,indent=2))
    for tag,p in dict(main={},threshold=dict(middle=21),above=dict(middle=21.01),reverse=dict(last=-36),mirror=dict(direction=-1)).items():
        simulate('Motion',tag,p)
        t,z=history((d/tag/'history.mat').read_bytes())
        require(t[-1]==1.2 and np.all(np.diff(t)>=0),tag)
        for k,val in p.items():require(abs(z(k)[0]-val)<1e-10,k)
        for k in ('balance','momentum','mismatch[1]','mismatch[2]'):require(max(abs(z(k)))<1e-7,k)
        require(max(abs(3*z('deck.a[1]')-z('netDeck')))<1e-8,tag)
        if tag=='main':
            require(abs(z('heat[1]')[-1]-.39)+abs(z('heat[2]')[-1]-.45)<1e-8,tag)
            pairs=np.flatnonzero((np.diff(t)==0)&(abs(t[1:]-.425)<1e-8))
            require(any(abs(z('f2')[i]-6)+abs(z('f2')[i+1]+.4)<1e-8 for i in pairs),'Missed force reversal')
        if tag in ('threshold','above'):
            require(abs(z('f2')[np.searchsorted(t,.15)]-(8 if tag=='threshold' else 6))<1e-7,tag)
    print('PASS',coeff)
if __name__=='__main__':qualify(Path(sys.argv[1]).resolve())
