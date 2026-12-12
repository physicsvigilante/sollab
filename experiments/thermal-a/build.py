"""Build in a new isolated results directory. No daemon or running viewer needed."""
from pathlib import Path
import sys,subprocess,os,hashlib,json
d=Path(__file__).resolve().parent
repo=d.parents[1]
sys.path.insert(0,str(repo/'tools'))
from native_toolchain import OM,PM,environment
cases='IcePulse Exchange Calorimetry Compression Equalization Drainage Rise HollowCylinder Insulation Branches Hammer'.split()
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def sources():
    return {'experiments/thermal-a/Controls.mo':digest(d/'Controls.mo')} | {f.relative_to(repo).as_posix():digest(f) for f in (repo/'Sollab').rglob('*') if f.suffix in ('.mo','.order')}
def env(w):
    e=environment()
    tmp=w/'temp'
    tmp.mkdir(exist_ok=True)
    e.update({k:str(tmp) for k in ['TMP','TEMP','TMPDIR','APPDATA','LOCALAPPDATA','HOME']})
    e.update(MAKEFLAGS='-j2',OPENBLAS_NUM_THREADS='1')
    return e
if __name__=='__main__':
    assert __debug__ and sys.argv[1].isalnum()
    w=d/'results'/sys.argv[1]
    w.mkdir(parents=True,exist_ok=False)
    script='getVersion();setCommandLineOptions("--numProcs=2");loadModel(Modelica,{"4.1.0"});getVersion(Modelica);\n'
    for f in [PM,repo/'Sollab/package.mo']:
        script+=f'loadFile("{f.as_posix()}");getErrorString();\n'
    script+='getVersion(PlanarMechanics);\n'
    if not sys.argv[2:]:
        script+='loadFile("'+(d/'Controls.mo').as_posix()+'");getErrorString();\n'
        for name in ['NoView','FineCylinder','FineBranches','NoRiseView']:
            script+=f'buildModel(Controls.{name},fileNamePrefix="{name}");getErrorString();\n'
    for name in sys.argv[2:] or cases:
        assert name in cases
        script+=f'buildModel(Sollab.Examples.ThermalFluid.{name},fileNamePrefix="{name}");getErrorString();\n'
    (w/'build.mos').write_text(script)
    (w/'sources.json').write_text(json.dumps(sources(),indent=2))
    with (w/'build.log').open('w') as log:
        subprocess.run([OM/'bin/omc.exe','-d=visxml','build.mos'],cwd=w,env=env(w),stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
    log=(w/'build.log').read_text(errors='replace')
    print(log[-1200:])
    assert 'Error:' not in log and '4.1.0' in log and '1.7.0' in log
    for name in sys.argv[2:] or cases:
        assert (w/(name+'.exe')).exists() and (w/(name+'_visual.xml')).exists(),name
