"""Run from the viewer workspace with the pinned OpenModelica profile."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
repo = here.parents[1]
sys.path.insert(0, str(repo.parent / 'shared'))
from sollab_scene_core import om_env, find_om_home

with tempfile.TemporaryDirectory() as path:
    d = Path(path)
    for model, stop, count in [('Compare', 3, 600), ('Rolling', 0.6, 600)]:
        (d/'test.mos').write_text(f'''loadModel(Modelica,{{"4.1.0"}});
loadModel(PlanarMechanics,{{"1.7.0"}});
loadFile("{(repo/'Sollab/package.mo').as_posix()}");
loadFile("{(here/'V1.mo').as_posix()}");
simulate(V1.{model},stopTime={stop},numberOfIntervals={count},tolerance=1e-10,outputFormat="csv");
getErrorString();''')
        p = subprocess.run([find_om_home()/'bin/omc.exe','test.mos'], cwd=d,
                           env=om_env(),capture_output=True,text=True,errors='replace')
        file = d/f'V1.{model}_res.csv'
        if not file.exists():
            raise RuntimeError((p.stdout+p.stderr)[-1800:])
        with file.open() as f:
            rows = list(csv.DictReader(f))
        assert float(rows[-1]['time']) == stop
        errors = {k:max(abs(float(r[k])) for r in rows) for k in rows[0] if k.startswith('err')}
        print(model, len(rows), errors)
        assert len(errors) == (13 if model == 'Compare' else 5)
        assert max(errors.values()) < 1e-8
        if model == 'Compare':
            assert max(abs(float(r['mounted.rail.s'])) for r in rows) > 0.1
        else:
            assert abs(float(rows[0]['u'])) > 0.9
            assert max(abs(float(r['u'])) for r in rows[-200:]) < 1e-8
