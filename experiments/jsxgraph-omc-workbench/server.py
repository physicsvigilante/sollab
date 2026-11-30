"""Local-only bridge: browser data -> deterministic Modelica -> real OMC -> CSV.
No production analytical solver or mock mode. Python standard library only.
"""
from __future__ import annotations
import argparse, csv, json, math, os, shutil, subprocess, tempfile, time, webbrowser
from pathlib import Path
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from threading import Lock, Timer

ROOT = Path(__file__).resolve().parent
G = 9.81
CARRIER = 0.5
STOP = 3.0
N = 600
TRAVEL = (-0.6, 0.8)
FIELDS = ('time','qMoving','qFree','vMoving','vFree','aMoving','aFree','tension','springDeflection','springForce','springEnergy')
DEFAULT = [{'id':'A','mass':3,'attachment':'moving'}, {'id':'B','mass':2,'attachment':'free'}, {'id':'C','mass':6,'attachment':'rack'}]
PORTS = {'moving':'pulley.moving','free':'pulley.freeEnd','rack':'rack.flange'}
DEFAULT_SPRING = {'attachment':'off','stiffness':60.0}
SPRING_PORTS = ('off','moving','free')

class SimulationError(RuntimeError): pass

def validate(items):
    if not isinstance(items,list) or len(items)!=3: raise ValueError('Expected three masses')
    out=[]
    for b in items:
        if not isinstance(b,dict) or set(b)!= {'id','mass','attachment'}: raise ValueError('Expected id, mass, attachment')
        i,a,m=b['id'],b['attachment'],b['mass']
        if i not in ('A','B','C') or not isinstance(a,str) or a not in PORTS or type(m) not in (int,float) or not 0.5<=m<=10: raise ValueError('Invalid mass or attachment')
        out.append({'id':i,'mass':float(m),'attachment':a})
    if {b['id'] for b in out} != {'A','B','C'}: raise ValueError('Duplicate mass ID')
    return sorted(out,key=lambda b:b['id'])

def validate_spring(spring=None):
    if spring is None: return dict(DEFAULT_SPRING)
    if not isinstance(spring,dict) or set(spring)!={'attachment','stiffness'}: raise ValueError('Expected spring attachment and stiffness')
    a,k=spring['attachment'],spring['stiffness']
    if not isinstance(a,str) or a not in SPRING_PORTS or type(k) not in (int,float) or not 1<=k<=200: raise ValueError('Invalid spring attachment or stiffness (1–200 N/m)')
    return {'attachment':a,'stiffness':float(k)}

def totals(items):
    return [CARRIER+sum(b['mass'] for b in items if b['attachment']==a) for a in ('moving','free')]

def modelica(items,spring=None):
    """Actual structural connect edits, not JS effective-mass physics."""
    items=validate(items); spring=validate_spring(spring)
    decl=['model PulleyExperiment', '  import T = Modelica.Mechanics.Translational;',
          '  parameter Real g(unit="m/s2") = 9.81;', '  IdealPulley pulley;', '  T.Components.Fixed rack(s0=0);']
    eq=[]
    for name,mass,port in [('movingCarrier',CARRIER,'pulley.moving'),('freeCarrier',CARRIER,'pulley.freeEnd')]+[(f'block_{b["id"]}',b['mass'],PORTS[b['attachment']]) for b in items]:
        initial = ', s(start=0, fixed=true), v(start=0, fixed=true), stateSelect=StateSelect.prefer' if name=='movingCarrier' else ', s(fixed=false), v(fixed=false)'
        decl.extend([f'  parameter Modelica.Units.SI.Mass m_{name} = {mass:.17g};',f'  T.Components.Mass {name}(m=m_{name}, L=0{initial});',f'  T.Sources.ConstantForce gravity_{name}(f_constant=-m_{name}*g);'])
        eq.extend([f'  connect({name}.flange_a, {port});',f'  connect(gravity_{name}.flange, {name}.flange_b);'])
    if spring['attachment']!='off':
        decl += [f'  parameter Modelica.Units.SI.TranslationalSpringConstant k_spring = {spring["stiffness"]:.17g};',
                 '  T.Components.Spring spring(c=k_spring, s_rel0=0);']
        eq += ['  connect(spring.flange_a, rack.flange);',f'  connect(spring.flange_b, {PORTS[spring["attachment"]]});',
               '  springDeflection = spring.flange_b.s - spring.flange_a.s;',
               '  springForce = -spring.flange_b.f;',
               '  springEnergy = 0.5*k_spring*springDeflection^2;']
    else:
        eq += ['  springDeflection = 0;', '  springForce = 0;', '  springEnergy = 0;']
    for field,unit in zip(FIELDS[1:],('m','m','m/s','m/s','m/s2','m/s2','N','m','N','J')):
        decl.append(f'  output Real {field}(unit="{unit}");')
    eq += ['  qMoving = movingCarrier.s;', '  qFree = freeCarrier.s;', '  vMoving = movingCarrier.v;', '  vFree = freeCarrier.v;', '  aMoving = der(vMoving);','  aFree = der(vFree);','  tension = pulley.tension;']
    return '\n'.join(decl+['equation']+eq+['  annotation(experiment(StartTime=0, StopTime=3, Tolerance=1e-8, Interval=0.005));','end PulleyExperiment;',''])

MOS = '''loadModel(Modelica);
getErrorString();
loadFile("IdealPulley.mo");
getErrorString();
loadFile("PulleyExperiment.mo");
getErrorString();
simulate(PulleyExperiment, startTime=0, stopTime=3, numberOfIntervals=600, tolerance=1e-8, method="dassl", outputFormat="csv", fileNamePrefix="pulley", variableFilter="qMoving|qFree|vMoving|vFree|aMoving|aFree|tension|springDeflection|springForce|springEnergy");
getErrorString();
'''

def read_csv(path):
    with path.open(newline='',encoding='utf-8-sig') as f:
        rd=csv.DictReader(f); rd.fieldnames=[x.strip() for x in rd.fieldnames or []]
        if not set(FIELDS)<=set(rd.fieldnames): raise SimulationError(f'Missing OMC columns: {set(FIELDS)-set(rd.fieldnames)}')
        rows=[]
        for r in rd:
            try: row=[float(r[k]) for k in FIELDS]
            except (ValueError,TypeError,KeyError) as e: raise SimulationError('Invalid OMC CSV value') from e
            if not all(math.isfinite(x) for x in row): raise SimulationError('Non-finite OMC result')
            if rows and row[0]<rows[-1][0]-1e-12: raise SimulationError('Non-monotonic time')
            if rows and row[0]==rows[-1][0]: rows[-1]=row
            else: rows.append(row)
    if len(rows)<2 or abs(rows[0][0])>1e-9 or abs(rows[-1][0]-STOP)>1e-6: raise SimulationError('OMC result does not cover requested duration')
    if max(abs(x) for x in rows[0][1:5])>1e-6: raise SimulationError('Expected release from rest')
    for _,q,r,v,w,a,b,T,d,F,E in rows:
        if max(abs(r+2*q),abs(w+2*v),abs(b+2*a))>1e-5: raise SimulationError('OMC result violates ideal rope constraint')
        if T<=0: raise SimulationError('Taut-rope assumption failed at a sampled time; slack dynamics are not supported. Change the configuration.')
        if E < -1e-9: raise SimulationError('Negative spring energy')
    return rows

def check_spring_output(rows,spring):
    """Consistency check on native outputs, not a substitute dynamics solver."""
    spring=validate_spring(spring); a=spring['attachment']; k=spring['stiffness']
    for row in rows:
        d,F,E=row[8:11]; expected=0 if a=='off' else row[1 if a=='moving' else 2]
        if not (math.isclose(d,expected,rel_tol=1e-7,abs_tol=1e-7) and
                math.isclose(F,-k*d,rel_tol=1e-7,abs_tol=1e-6) and
                math.isclose(E,0.5*k*d*d,rel_tol=1e-7,abs_tol=1e-6)):
            raise SimulationError('OMC spring observables inconsistent with selected attachment')

def crop(rows):
    """Display-only travel clipping; interpolate supplied samples, no dynamics solved."""
    out=[rows[0]]
    for cur in rows[1:]:
        q=cur[1]
        if not TRAVEL[0]<=q<=TRAVEL[1]:
            prev=out[-1]; bound=TRAVEL[0] if q<TRAVEL[0] else TRAVEL[1]
            u=(bound-prev[1])/(q-prev[1]); last=[a+u*(b-a) for a,b in zip(prev,cur)];last[1]=bound
            if last[0]>prev[0]: out.append(last)
            return out,'travel limit'
        out.append(cur)
    return out,'time horizon'

def find_omc(explicit=None):
    if explicit:
        p=Path(explicit).expanduser()
        if p.is_file(): return str(p.resolve())
        return shutil.which(explicit)
    env=os.environ.get('OPENMODELICAHOME')
    candidates=[]
    if env: candidates += [Path(env)/'bin'/n for n in ('omc.exe','omc')]
    if os.name=='nt':
        for name in ('ProgramFiles','ProgramFiles(x86)'):
            base=os.environ.get(name)
            if base: candidates+=list(Path(base).glob('OpenModelica*/bin/omc.exe'))
    return shutil.which('omc') or next((str(p.resolve()) for p in candidates if p.is_file()),None)

class Backend:
    def __init__(self,omc):
        self.omc=omc; self.lock=Lock(); self.version=None
        if omc:
            try:
                r=subprocess.run([omc,'--version'],capture_output=True,text=True,timeout=10)
                if r.returncode==0: self.version=r.stdout.strip() or None
            except (OSError,subprocess.TimeoutExpired): pass
    def status(self): return {'available':bool(self.version),'version':self.version,'backend':'OpenModelica','message': 'OMC detected; actual model execution still required.' if self.version else 'OMC not available. Install OpenModelica/MSL or supply --omc path. No physics fallback.'}
    def simulate(self,items,spring=None):
        items=validate(items); spring=validate_spring(spring)
        if not self.version: raise SimulationError(self.status()['message'])
        source=modelica(items,spring); start=time.perf_counter()
        with self.lock, tempfile.TemporaryDirectory(prefix='sollab_omc_') as temp:
            p=Path(temp); (p/'IdealPulley.mo').write_text((ROOT/'IdealPulley.mo').read_text(),encoding='utf-8');(p/'PulleyExperiment.mo').write_text(source,encoding='utf-8');(p/'run.mos').write_text(MOS,encoding='utf-8')
            try: r=subprocess.run([self.omc,'run.mos'],cwd=p,capture_output=True,text=True,errors='replace',timeout=180)
            except (OSError,subprocess.TimeoutExpired) as e: raise SimulationError(f'OMC invocation failed: {e}') from e
            result=p/'pulley_res.csv'; log=(r.stdout+'\n'+r.stderr)[-12000:]
            if r.returncode!=0 or not result.is_file() or 'Simulation execution failed' in log: raise SimulationError('OMC did not produce a successful CSV.\n'+log)
            raw=read_csv(result); check_spring_output(raw,spring); rows,reason=crop(raw)
        M,m=totals(items)
        return {'backend':'OpenModelica','version':self.version,'fields':FIELDS,'rows':rows,'stopReason':reason,'M':M,'m':m,'spring':spring,'elapsedMs':round((time.perf_counter()-start)*1000),'modelica':source,'omcLog':log}

class Handler(BaseHTTPRequestHandler):
    def send_json(self,obj,status=200):
        data=json.dumps(obj,allow_nan=False).encode();self.send_response(status);self.send_header('Content-Type','application/json');self.send_header('Content-Length',str(len(data)));self.send_header('Cache-Control','no-store');self.end_headers();self.wfile.write(data)
    def do_GET(self):
        if self.path=='/api/status': return self.send_json(self.server.backend.status())
        if self.path=='/': path=ROOT/'workbench.html';typ='text/html; charset=utf-8'
        elif self.path in ('/vendor/jsxgraphcore.js','/vendor/jsxgraph.css'): path=ROOT/self.path.lstrip('/');typ='text/javascript' if self.path.endswith('.js') else 'text/css'
        else: self.send_error(404);return
        if not path.is_file(): self.send_error(404);return
        data=path.read_bytes();
        if self.path=='/' and all((ROOT/'vendor'/n).is_file() for n in ('jsxgraphcore.js','jsxgraph.css')):
            data=data.replace(b'https://cdn.jsdelivr.net/npm/jsxgraph@1.12.2/distrib/',b'/vendor/')
        self.send_response(200);self.send_header('Content-Type',typ);self.send_header('Content-Length',str(len(data)));self.end_headers();self.wfile.write(data)
    def do_POST(self):
        if self.path!='/api/simulate': self.send_error(404);return
        origin=self.headers.get('Origin'); expected=f'http://127.0.0.1:{self.server.server_port}'
        if origin and origin!=expected: return self.send_json({'error':'Non-local origin denied'},403)
        try:
            if self.headers.get_content_type()!='application/json': raise ValueError('Expected application/json')
            n=int(self.headers.get('Content-Length','0'))
            if not 0<n<=8192: raise ValueError('Invalid request size')
            obj=json.loads(self.rfile.read(n))
            if not isinstance(obj,dict) or not {'blocks'}<=set(obj)<={'blocks','spring'}: raise ValueError('Expected blocks and optional spring')
            items=validate(obj['blocks']); spring=validate_spring(obj.get('spring')); self.send_json(self.server.backend.simulate(items,spring))
        except (ValueError,TypeError,KeyError) as e: self.send_json({'error':str(e)},400)
        except SimulationError as e: self.send_json({'error':str(e)},503)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--omc',help='Path to omc executable');ap.add_argument('--port',type=int,default=8765);ap.add_argument('--no-browser',action='store_true');ap.add_argument('--smoke',action='store_true',help='Execute real OMC mass/spring cases and compare with independent oracle');args=ap.parse_args();backend=Backend(find_omc(args.omc));print(json.dumps(backend.status(),indent=2),flush=True)
    if args.smoke:
        from test_bridge import real_smoke
        real_smoke(backend);return
    with ThreadingHTTPServer(('127.0.0.1',args.port),Handler) as server:
        server.backend=backend;url=f'http://127.0.0.1:{server.server_port}';print(url,flush=True)
        if not args.no_browser: Timer(.4,lambda:webbrowser.open(url)).start()
        try:server.serve_forever()
        except KeyboardInterrupt:pass
if __name__=='__main__':main()
