"""Tests only: analytical oracle generates synthetic CSV to exercise the transport.
Use --smoke on server.py for actual OMC verification. No production mock mode.
"""
import csv, itertools, math, tempfile, unittest
from pathlib import Path
from unittest.mock import patch
import server as S

def expected(items):
    M,m=S.totals(S.validate(items)); a=(2*m-M)*S.G/(M+4*m); return a,m*(S.G-2*a)

def fixture_rows(items):
    a,T=expected(items)
    return [[t,.5*a*t*t,-a*t*t,a*t,-2*a*t,a,-2*a,T] for i in range(S.N+1) for t in [i*S.STOP/S.N]]

def changed(dest):
    return [dict(b,attachment=dest) if b['id']=='C' else dict(b) for b in S.DEFAULT]

def real_smoke(backend):
    if not backend.version: raise SystemExit('REAL OMC SMOKE: BLOCKED — '+backend.status()['message'])
    for dest in ('rack','moving','free'):
        items=changed(dest); result=backend.simulate(items); a,T=expected(items)
        for t,q,r,v,w,am,af,tension in result['rows']:
            # End point may be interpolated at the travel bound; tolerance includes sampling error.
            assert abs(q-.5*a*t*t)<5e-5 and abs(r+a*t*t)<1e-4
            assert abs(v-a*t)<1e-5 and abs(w+2*a*t)<2e-5
            assert abs(am-a)<1e-5 and abs(af+2*a)<2e-5 and abs(tension-T)<1e-4
        print(f'REAL OMC PASS: C -> {dest}, a={a:.6f}, T={T:.6f}, {result["elapsedMs"]} ms')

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
        for bad in [rows[:-1], [rows[0], rows[-1][:-1]+[-1]], [rows[0], rows[-1][:2]+[5]+rows[-1][3:]], [rows[0],rows[-1][:-1]+[float('nan')]]]:
            with tempfile.TemporaryDirectory() as d:
                p=Path(d)/'out.csv'
                with p.open('w',newline='') as f:csv.writer(f).writerows([S.FIELDS,*bad])
                with self.assertRaises(S.SimulationError):S.read_csv(p)
    def test_subprocess_bridge_mock(self):
        # Mock only subprocess transport; exercise actual generation, CSV ingestion and output.
        items=changed('moving')
        def run(args,**kw):
            from subprocess import CompletedProcess
            if args[1]=='--version':return CompletedProcess(args,0,'MOCK OMC TEST ONLY','')
            p=Path(kw['cwd']);self.assertEqual((p/'PulleyExperiment.mo').read_text(),S.modelica(items));self.assertIn('simulate(PulleyExperiment',(p/'run.mos').read_text())
            with (p/'pulley_res.csv').open('w',newline='') as f:csv.writer(f).writerows([S.FIELDS,*fixture_rows(items)])
            return CompletedProcess(args,0,'mock fixture','')
        with patch('server.subprocess.run',side_effect=run):
            r=S.Backend('mock-exe').simulate(items)
        self.assertEqual(r['version'],'MOCK OMC TEST ONLY');self.assertAlmostEqual(r['rows'][0][5],expected(items)[0]);self.assertEqual(r['stopReason'],'travel limit')
if __name__=='__main__':unittest.main(verbosity=2)
