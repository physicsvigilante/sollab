"""Compiled signed slip and arrest regression. Run with a fresh output directory."""
from pathlib import Path
import sys
import numpy as np
from qualify import REPO, OM, PM, run, history, require

HERE = Path(__file__).resolve().parent

def qualify_events(d):
    d.mkdir()
    script = f'''getVersion();loadModel(Modelica,{{"4.1.0"}});
loadFile("{PM.as_posix()}");
loadFile("{(REPO/'Sollab/package.mo').as_posix()}");
loadFile("{(HERE/'TestPrep.mo').as_posix()}");
loadFile("{(HERE/'ArrestOrder.mo').as_posix()}");getErrorString();
buildModel(TestPrep,stopTime=0.00101,numberOfIntervals=101,tolerance=1e-12);getErrorString();
loadFile("{(HERE/'SwappedOrder.mo').as_posix()}");getErrorString();
buildModel(SwappedOrder,stopTime=0.3001,numberOfIntervals=301,tolerance=1e-12);getErrorString();
buildModel(ArrestOrder,stopTime=0.3001,numberOfIntervals=301,tolerance=1e-12);getErrorString();'''
    (d/'build.mos').write_text(script)
    log=run(d,[OM/'bin/omc.exe','build.mos'])
    require('Error:' not in log,log[-1200:])

    def simulate(name,tag,**params):
        dest=d/tag
        dest.mkdir()
        msg=run(dest,[d/(name+'.exe'),'-inputPath='+str(d),'-s=dassl','-r=result.mat',
                      '-override='+','.join(f'{k}={v}' for k,v in params.items())])
        require('finished successfully' in msg,tag)
        t,z=history((dest/'result.mat').read_bytes())
        for k,v in params.items():
            require(abs(z(k)[0]-float(v))<1e-15,k)
        return t,z

    for multiple in (.5,2):
        for kind in range(3):
            t,z=simulate('TestPrep',f'step{kind}_{multiple}',kind=kind,multiple=multiple)
            edge=np.flatnonzero(t==1e-5)[-1]
            require(z('c.stage')[edge]==int(kind>0) and z('pull.f')[edge]==3+(kind==2),'stage')
            require(z('c.reaction[1]')[edge]==-3 and z('c.mode[1]')[edge]==-1,'premature capture')
            lock=np.flatnonzero(z('c.mode[1]')==0)[0]
            require(abs(t[lock]-t[edge]-multiple*1e-9/(6+(kind==2)))<3e-15,'arrest time')
            require(min(z('c.loss[1]'))>-1e-12 and abs(z('heat')[-1]-z('heat')[edge])<1e-16,'signed loss')
    t,z=simulate("TestPrep","cold",kind=2,multiple=-.5,ts=0)
    require(z("c.mode[1]")[0]==1 and abs(z("c.slip[1]")[-1]-.0010100005)<1e-12,"signed cold start")
    for offset in (-5e-10,0,5e-10,2e-9):
        for direction in (1,-1):
            for swap in (0,1):
                tag=f'pair{offset}_{direction}_{swap}'
                t,z=simulate('SwappedOrder' if swap else 'ArrestOrder',tag,offset=offset,direction=direction)
                require(t[-1]==.3001,tag)
                for h in (1,2):
                    require(min(z(f'pair.loss[{h}]'))>-1e-10,tag)
                first=np.flatnonzero(z('pair.mode[2]')==0)[0]
                heat=z('heat[1]')[-1]-z('heat[1]')[first]
                require(abs(heat-(.0675+.9*offset if offset>0 else 0))<1e-10,tag)
                require(abs(z('right.v')[-1])<1e-10,tag)
                expected=direction*(offset+.15) if offset>0 else 0
                require(abs(z('left.v')[-1]-expected)<1e-10,tag)
                require(z('pair.mode[1]')[-1]==(direction if offset>0 else 0),tag)
    print('PASS signed slip, stage edges and arrest order')

if __name__=='__main__':
    qualify_events(Path(sys.argv[1]).resolve())
