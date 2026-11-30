"""Tests only: analytical oracle generates synthetic CSV to exercise the transport.
Use --smoke on server.py for actual OMC verification. No production mock mode.
"""
import csv, itertools, math, tempfile, unittest
from pathlib import Path
from unittest.mock import patch
import server as S

def expected(items):
    M,m=S.totals(S.validate(items)); a=(2*m-M)*S.G/(M+4*m); return a,m*(S.G-2*a)

def fixture_rows(items,spring=None):
    """Independent closed-form test oracle. Never used by production server."""
    spring=S.validate_spring(spring); M,m=S.totals(S.validate(items)); D=M+4*m
    k=spring['stiffness']; r={'off':0,'moving':1,'free':-2}[spring['attachment']]
    a0=(2*m-M)*S.G/D; omega2=k*r*r/D
    rows=[]
    for i in range(S.N+1):
        t=i*S.STOP/S.N
        if omega2:
            omega=math.sqrt(omega2);q=a0/omega2*(1-math.cos(omega*t));v=a0/omega*math.sin(omega*t);a=a0*math.cos(omega*t)
        else:q=.5*a0*t*t;v=a0*t;a=a0
        d=r*q; F=-k*d; E=.5*k*d*d
        tension=m*(S.G-2*a)-(F if r==-2 else 0)
        rows.append([t,q,-2*q,v,-2*v,a,-2*a,tension,d,F,E])
    return rows

def changed(dest):
    return [dict(b,attachment=dest) if b['id']=='C' else dict(b) for b in S.DEFAULT]

def compare_real(result,items,spring):
    # A fresh oracle is evaluated on the output times, including interpolated crop boundary.
    M,m=S.totals(items);D=M+4*m;k=spring['stiffness'];r={'off':0,'moving':1,'free':-2}[spring['attachment']]
    a0=(2*m-M)*S.G/D;omega2=k*r*r/D
    for t,q,free,v,w,am,af,T,d,F,E in result['rows']:
        if omega2:
            omega=math.sqrt(omega2); qe=a0/omega2*(1-math.cos(omega*t));ve=a0/omega*math.sin(omega*t);ae=a0*math.cos(omega*t)
        else:qe=.5*a0*t*t;ve=a0*t;ae=a0
        de=r*qe;fe=-k*de;ee=.5*k*de*de;te=m*(S.G-2*ae)-(fe if r==-2 else 0)
        assert abs(q-qe)<5e-5 and abs(free+2*qe)<1e-4
        # Interpolation at last crop sample may cause small force/energy differences.
        assert abs(v-ve)<5e-4 and abs(w+2*ve)<1e-3
        assert abs(am-ae)<1e-3 and abs(af+2*ae)<2e-3 and abs(T-te)<.02
        assert abs(d-de)<1e-4 and abs(F-fe)<.02 and abs(E-ee)<.02
        assert abs(.5*M*v*v+.5*m*w*w+M*S.G*q+m*S.G*free+E)<.02

def real_smoke(backend):
    if not backend.version: raise SystemExit('REAL OMC SMOKE: BLOCKED — '+backend.status()['message'])
    cases=[(changed(dest),dict(S.DEFAULT_SPRING)) for dest in ('rack','moving','free')]
    cases += [(S.DEFAULT,{'attachment':a,'stiffness':k}) for a in ('moving','free') for k in (30,60,120)]
    for items,spring in cases:
        result=backend.simulate(items,spring);compare_real(result,items,spring)
        print(f'REAL OMC PASS: C -> {items[2]["attachment"]}; spring={spring}; {result["elapsedMs"]} ms')

class BridgeTests(unittest.TestCase):
    def test_27_topologies(self):
        for attachments in itertools.product(S.PORTS,repeat=3):
            items=[dict(b,attachment=a) for b,a in zip(S.DEFAULT,attachments)];source=S.modelica(items)
            self.assertEqual(source.count('T.Components.Mass '),5);self.assertEqual(source.count('T.Sources.ConstantForce '),5)
            for b in items:
                self.assertIn(f'connect(block_{b["id"]}.flange_a, {S.PORTS[b["attachment"]]});',source)
                self.assertEqual(source.count(f'connect(block_{b["id"]}.flange_a,'),1)
            self.assertEqual(source,S.modelica(items[::-1]))
    def test_validation(self):
        for mass in [True,0,-1,11,float('nan'),float('inf'),'3',None]:
            items=[dict(b,mass=mass) if b['id']=='A' else b for b in S.DEFAULT]
            with self.assertRaises(ValueError):S.modelica(items)
        for dest in ['rack); end PulleyExperiment;','',None,[]]:
            with self.assertRaises(ValueError):S.modelica(changed(dest))
    def test_81_compositions(self):
        for attachments in itertools.product(S.PORTS,repeat=3):
            items=[dict(b,attachment=a) for b,a in zip(S.DEFAULT,attachments)]
            for a in S.SPRING_PORTS:
                spring={'attachment':a,'stiffness':60}; source=S.modelica(items,spring)
                self.assertEqual(source,S.modelica(items[::-1],spring))
                if a=='off':
                    self.assertNotIn('T.Components.Spring spring(',source)
                    self.assertIn('springForce = 0;',source)
                else:
                    self.assertEqual(source.count('T.Components.Spring spring('),1)
                    self.assertIn('connect(spring.flange_a, rack.flange);',source)
                    self.assertIn(f'connect(spring.flange_b, {S.PORTS[a]});',source)
                    self.assertIn('springForce = -spring.flange_b.f;',source)
    def test_spring_validation(self):
        for a,k in [('rack',60),('moving',0),('free',201),('free',True),('off',float('nan')),('free','60'),([],60)]:
            with self.assertRaises(ValueError):S.modelica(S.DEFAULT,{'attachment':a,'stiffness':k})
    def test_spring_csv_and_energy(self):
        for a,k in itertools.product(('moving','free'),(30,60,120)):
            spring={'attachment':a,'stiffness':k}; rows=fixture_rows(S.DEFAULT,spring)
            with tempfile.TemporaryDirectory() as d:
                p=Path(d)/'result.csv'
                with p.open('w',newline='') as f:csv.writer(f).writerows([S.FIELDS,*rows])
                got=S.read_csv(p);S.check_spring_output(got,spring);trimmed,_=S.crop(got)
                compare_real({'rows':trimmed},S.DEFAULT,spring)
                self.assertEqual(got,rows)
    def test_spring_output_mutants(self):
        spring={'attachment':'free','stiffness':60}; rows=fixture_rows(S.DEFAULT,spring)
        S.check_spring_output(rows,spring)
        for i in (8,9,10):
            wrong=[r[:] for r in rows];wrong[100][i]+=1
            with self.assertRaises(S.SimulationError):S.check_spring_output(wrong,spring)
        with self.assertRaises(S.SimulationError):S.check_spring_output(rows,{'attachment':'moving','stiffness':60})
    def test_slack_rejected(self):
        spring={'attachment':'moving','stiffness':60};items=changed('moving')
        # Force a heavy moving side / light free side for which the ideal constraint requires negative tension.
        items=[dict(b,attachment='moving',mass=10) for b in items]
        rows=fixture_rows(items,spring)
        self.assertLess(min(r[7] for r in rows),0)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'result.csv'
            with p.open('w',newline='') as f:csv.writer(f).writerows([S.FIELDS,*rows])
            with self.assertRaisesRegex(S.SimulationError,'Taut-rope assumption failed'):S.read_csv(p)
    def test_no_omc_no_fallback(self):
        b=S.Backend(None);self.assertFalse(b.status()['available'])
        with self.assertRaises(S.SimulationError):b.simulate(S.DEFAULT)
    def test_csv_round_trip_and_crop(self):
        for attachments in itertools.product(S.PORTS,repeat=3):
            items=[dict(b,attachment=a) for b,a in zip(S.DEFAULT,attachments)]
            rows=fixture_rows(items)
            with tempfile.TemporaryDirectory() as d:
                p=Path(d)/'out.csv'
                with p.open('w',newline='') as f: csv.writer(f).writerows([S.FIELDS,*rows])
                got=S.read_csv(p); trimmed,reason=S.crop(got)
                self.assertEqual(got,rows);self.assertTrue(all(S.TRAVEL[0]-1e-10<=r[1]<=S.TRAVEL[1]+1e-10 for r in trimmed))
                self.assertTrue(all(abs(r[2]+2*r[1])<1e-8 for r in trimmed))
                self.assertTrue(all(x[0]<y[0] for x,y in zip(trimmed,trimmed[1:])))
                if reason=='travel limit':self.assertIn(trimmed[-1][1],S.TRAVEL)
    def test_bad_csv_rejected(self):
        rows=fixture_rows(S.DEFAULT)
        for bad in [rows[:-1], [rows[0], rows[-1][:7]+[-1]+rows[-1][8:]], [rows[0], rows[-1][:2]+[5]+rows[-1][3:]], [rows[0],rows[-1][:-1]+[float('nan')]]]:
            with tempfile.TemporaryDirectory() as d:
                p=Path(d)/'out.csv'
                with p.open('w',newline='') as f:csv.writer(f).writerows([S.FIELDS,*bad])
                with self.assertRaises(S.SimulationError):S.read_csv(p)
    def test_subprocess_bridge_mock(self):
        # Mock only subprocess transport; exercise actual generation, CSV ingestion and output.
        items=changed('moving');spring={'attachment':'free','stiffness':120}
        def run(args,**kw):
            from subprocess import CompletedProcess
            if args[1]=='--version':return CompletedProcess(args,0,'MOCK OMC TEST ONLY','')
            p=Path(kw['cwd']);self.assertEqual((p/'PulleyExperiment.mo').read_text(),S.modelica(items,spring));self.assertIn('simulate(PulleyExperiment',(p/'run.mos').read_text())
            with (p/'pulley_res.csv').open('w',newline='') as f:csv.writer(f).writerows([S.FIELDS,*fixture_rows(items,spring)])
            return CompletedProcess(args,0,'mock fixture','')
        with patch('server.subprocess.run',side_effect=run):
            r=S.Backend('mock-exe').simulate(items,spring)
        self.assertEqual(r['version'],'MOCK OMC TEST ONLY');self.assertAlmostEqual(r['rows'][0][5],expected(items)[0]);self.assertEqual(r['spring'],spring);compare_real(r,items,spring)
if __name__=='__main__':unittest.main(verbosity=2)
