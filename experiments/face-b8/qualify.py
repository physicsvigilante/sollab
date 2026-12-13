"""Run in fresh output folders. Stop on any failed native check."""
import subprocess, sys
from pathlib import Path

def qualify(build):
    for name, tol in [('base','1e-10'),('fine','1e-12')]:
        for script in ['power','validate','edge','weak','probe','visual','bridge']:
            if script=='weak':
                precision='1e-12' if name=='base' else '1e-13'
            else:
                precision=tol
            subprocess.run([sys.executable,'-B',script+'.py',build,script+name,precision],
                           cwd=Path(__file__).resolve().parent, check=True)

    for script,label,tol in [('response','response','1e-12'),('independent','qa1','1e-11'),('independent','qb1','1e-12')]:
        subprocess.run([sys.executable,'-B',script+'.py',build,label,tol],
                       cwd=Path(__file__).resolve().parent, check=True)

if __name__=='__main__':
    qualify(sys.argv[1])
