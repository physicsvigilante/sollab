"""Build fresh cases using Milestone A's pinned native environment."""
from pathlib import Path
import sys,subprocess,hashlib,json
here=Path(__file__).resolve().parent
repo=here.parents[1]
lab=here/'fixtures'
sys.path.insert(0,str(here.parent/'thermal-a'))
from build import env,OM,PM
def build(w):
    w.mkdir(parents=True)
    files=[PM,repo/'Sollab/package.mo',here/'Checks.mo',here/'AnnularCapillary.mo',
           lab/'Irodov2167.mo',lab/'CapillaryFirstPeak.mo']
    models=['Checks.Drive','Checks.Wick','Sollab.Examples.ThermalFluid.Rise','AnnularCapillary','Irodov2167','CapillaryFirstPeak']
    script='getVersion();setCommandLineOptions("--numProcs=2");loadModel(Modelica,{"4.1.0"});getVersion(Modelica);\n'
    for f in files:
        script+=f'loadFile("{f.as_posix()}");getErrorString();\n'
    for model in models:
        name=model.split('.')[-1]
        script+=f'buildModel({model},fileNamePrefix="{name}");getErrorString();\n'
    (w/'build.mos').write_text(script)
    with (w/'build.log').open('w') as out:
        subprocess.run([OM/'bin/omc.exe','-d=visxml','build.mos'],cwd=w,env=env(w),stdout=out,stderr=subprocess.STDOUT,check=True,timeout=480)
    assert all((w/(m.split('.')[-1]+'.exe')).exists() for m in models)
    assert 'Error:' not in (w/'build.log').read_text(errors='replace')
    files.extend(repo.glob('Sollab/Fluids/*.mo'))
    (w/'sources.json').write_text(json.dumps({str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in files},indent=2))
if __name__=='__main__':
    assert sys.argv[1].isalnum()
    build(here/'results'/sys.argv[1])
