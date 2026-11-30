"""Optional LOCAL end-to-end test: real OMC and real JSXGraph, no mocks.
Requires Playwright and its Chromium, or pass --browser to a local Chrome/Edge.
Place pinned JSXGraph 1.12.2 assets in vendor/ for offline use.
"""
import argparse, threading
from http.server import ThreadingHTTPServer
from playwright.sync_api import sync_playwright
import server as S
from test_bridge import compare_real


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--omc'); ap.add_argument('--browser'); args=ap.parse_args()
    backend=S.Backend(S.find_omc(args.omc))
    if not backend.version: raise SystemExit('REAL BROWSER TEST BLOCKED: '+backend.status()['message'])
    with ThreadingHTTPServer(('127.0.0.1',0),S.Handler) as server:
        server.backend=backend; threading.Thread(target=server.serve_forever,daemon=True).start()
        try:
            with sync_playwright() as p:
                browser=p.chromium.launch(**({'executable_path':args.browser} if args.browser else {}))
                page=browser.new_page(viewport={'width':1280,'height':960});errors=[]
                page.on('pageerror',lambda e:errors.append(str(e)))
                def run(action):
                    with page.expect_response(lambda r:r.url.endswith('/api/simulate') and r.request.method=='POST', timeout=210000) as pending:
                        action()
                    response=pending.value
                    assert response.ok,response.text()
                    data=response.json(); req=response.request.post_data_json
                    assert data['backend']=='OpenModelica' and data['version']==backend.version
                    compare_real(data,req['blocks'],req['spring'])
                    page.wait_for_function("document.querySelector('#status').textContent.includes('results ready')",timeout=10000)
                    assert page.locator('#renderer').inner_text().startswith('Native JSXGraph'),page.locator('#renderer').inner_text()
                    return data
                run(lambda:page.goto(f'http://127.0.0.1:{server.server_port}/',wait_until='domcontentloaded'))
                for dest in ('moving','free','off'):
                    r=run(lambda:page.locator('#spring-attach').select_option(dest))
                    assert r['spring']['attachment']==dest
                    assert page.evaluate('f.spring.active')==(dest!='off')
                    if dest!='off':
                        assert f'connect(spring.flange_b, {S.PORTS[dest]})' in page.locator('#source').text_content()
                        k='120' if dest=='moving' else '90'
                        def change_k():
                            page.locator('#spring-k').fill(k);page.locator('#spring-k').press('Tab')
                        r=run(change_k)
                        assert r['spring']['stiffness']==float(k)
                        page.locator('#time').evaluate("el=>{el.value=Math.min(+el.max,0.3);el.dispatchEvent(new Event('input'));}")
                        assert float(page.locator('#spring-energy').inner_text().split()[0])>0
                    else:
                        assert page.locator('#spring-force').inner_text()=='—'
                r=run(lambda:page.locator('#attach-C').select_option('moving'))
                assert 'connect(block_C.flange_a, pulley.moving)' in r['modelica']
                assert not errors,errors
                print('PASS: real native JSXGraph + OMC; spring add/reconnect/remove, parameters, playback scrub, mass reattachment; independent physics oracle')
                browser.close()
        finally:server.shutdown()

if __name__=='__main__':main()
