"""Browser transport tests. Actual native JSXGraph and OMC not tested here."""
import json, threading, urllib.request, urllib.error
from http.server import ThreadingHTTPServer
from pathlib import Path
from playwright.sync_api import sync_playwright
import server as S
from test_bridge import fixture_rows

with ThreadingHTTPServer(('127.0.0.1',0),S.Handler) as server:
    server.backend=S.Backend(None);threading.Thread(target=server.serve_forever,daemon=True).start()
    try:
        with sync_playwright() as p:
            b=p.chromium.launch(executable_path='/usr/bin/chromium',args=['--no-sandbox'])
            page=b.new_page(viewport={'width':1250,'height':930});errors=[];page.on('pageerror',lambda e:errors.append(str(e)));page.route('https://cdn.jsdelivr.net/**',lambda r:r.abort())
            url=f'http://127.0.0.1:{server.server_port}'
            requests=[]; mode={'fixture':False}
            # Sandbox browser policy blocks direct loopback navigation. Bridge only
            # in this test using the real HTTP handler or explicit fixture payload.
            def fetch_test(path,body):
                if mode['fixture']:
                    config=json.loads(body);items=config['blocks'];spring=config['spring'];requests.append(config);rows,reason=S.crop(fixture_rows(items,spring));M,m=S.totals(items)
                    return {'ok':True,'data':dict(backend='OpenModelica',version='MOCK CSV TEST ONLY',fields=S.FIELDS,rows=rows,stopReason=reason,M=M,m=m,spring=spring,elapsedMs=0,modelica=S.modelica(items,spring),omcLog='synthetic fixture; not real OMC')}
                req=urllib.request.Request(url+path,data=body.encode(),headers={'Content-Type':'application/json'})
                try:
                    with urllib.request.urlopen(req,timeout=5) as resp:return {'ok':True,'data':json.load(resp)}
                except urllib.error.HTTPError as e:return {'ok':False,'data':json.load(e)}
            page.expose_function('testFetch',fetch_test)
            page.evaluate("() => {window.fetch=async (path,opts)=>{const r=await window.testFetch(path,opts.body);return {ok:r.ok,json:async()=>r.data};};}")
            page.set_content((S.ROOT/'workbench.html').read_text());page.wait_for_function("document.querySelector('#status').textContent.includes('unavailable')")
            assert page.locator('#play').is_disabled() and page.locator('#T').inner_text()=='—';print('Actual server without OMC: fail closed')
            mode['fixture']=True;page.locator('#retry').click();page.wait_for_function("document.querySelector('#status').textContent.includes('results ready')")
            assert page.locator('#backend').inner_text().startswith('MOCK CSV TEST ONLY')
            def drag(id,x,y):
                box=page.locator(f'[data-mass="{id}"]').bounding_box();dest=page.evaluate('''([x,y]) => { const s=document.querySelector('#board svg'),p=s.createSVGPoint();p.x=x;p.y=-y;const v=p.matrixTransform(s.getScreenCTM());return [v.x,v.y] }''',[x,y]);page.mouse.move(box['x']+box['width']/2,box['y']+box['height']/2);page.mouse.down();page.mouse.move(*dest,steps=12);page.mouse.up();page.wait_for_function("document.querySelector('#status').textContent.includes('results ready')")
            drag('C',-2.5,.37-.24-.045);assert requests[-1]['blocks'][-1]['attachment']=='moving';assert page.locator('#a').inner_text().startswith('-');assert 'connect(block_C.flange_a, pulley.moving)' in page.locator('#source').text_content()
            drag('C',.6,1.1-.24-.045);assert requests[-1]['blocks'][-1]['attachment']=='free';assert not page.locator('#a').inner_text().startswith('-')
            drag('C',4.65,.1);assert requests[-1]['blocks'][-1]['attachment']=='rack'
            for dest in ('moving','free','off'):
                page.locator('#spring-attach').select_option(dest);page.wait_for_function("document.querySelector('#status').textContent.includes('results ready')")
                assert requests[-1]['spring']['attachment']==dest
                if dest!='off':
                    assert f'connect(spring.flange_b, {S.PORTS[dest]})' in page.locator('#source').text_content()
                    page.locator('#spring-k').fill('120');page.locator('#spring-k').press('Enter');page.wait_for_function("document.querySelector('#status').textContent.includes('results ready')")
                    assert requests[-1]['spring']['stiffness']==120
                    page.locator('#time').evaluate("el=>{el.value=Math.min(+el.max,0.3);el.dispatchEvent(new Event('input'));}")
                    assert page.locator('#spring-energy').inner_text()!='—' and float(page.locator('#spring-energy').inner_text().split()[0])>0
                    assert page.locator('#board svg text').filter(has_text='Spring').count()==1
                else:
                    assert page.locator('#spring-k').is_disabled() and page.locator('#spring-force').inner_text()=='—'
                    assert 'T.Components.Spring spring(' not in page.locator('#source').text_content()
                    assert page.locator('#board svg text').filter(has_text='Spring').count()==0
            print('Mock CSV: add/reconnect/remove spring, stiffness, geometry and spring observables passed')
            page.locator('#play').click();page.wait_for_timeout(300);assert float(page.locator('#time').input_value())>0;page.locator('#play').click();page.locator('#rewind').click();assert float(page.locator('#time').input_value())==0
            mode['fixture']=False;page.locator('#attach-C').select_option('free');page.wait_for_function("document.querySelector('#status').textContent.includes('unavailable')");assert page.locator('#T').inner_text()=='—' and page.locator('#play').is_disabled();assert not errors,errors
            print('Mock CSV: drag-and-drop to 3 targets, connection regeneration, playback, stale-results clearing passed')
            b.close()
    finally:server.shutdown()
