"""Smoke test the same upstream WebGL renderer used by SolLab experiment 08."""
from pathlib import Path
from http.server import SimpleHTTPRequestHandler,ThreadingHTTPServer
from threading import Thread
from functools import partial
import json,sys,shutil
from playwright.sync_api import sync_playwright
out=Path(sys.argv[1]).resolve()
class Quiet(SimpleHTTPRequestHandler):
    def log_message(self,*args): pass
server=ThreadingHTTPServer(("127.0.0.1",0),partial(Quiet,directory=str(out/"web")))
Thread(target=server.serve_forever,daemon=True).start()
results=[]; errors=[]
try:
    with sync_playwright() as pw:
        exe=shutil.which("google-chrome") or shutil.which("chromium")
        assert exe
        browser=pw.chromium.launch(executable_path=exe,headless=True,args=["--no-sandbox","--disable-dev-shm-usage","--enable-unsafe-swiftshader","--use-angle=swiftshader"])
        page=browser.new_page(viewport={"width":1240,"height":850},device_scale_factor=1)
        page.on("pageerror",lambda e:errors.append(str(e)))
        page.goto(f"http://127.0.0.1:{server.server_port}/",wait_until="networkidle")
        page.wait_for_function("window.loaded || window.failure",timeout=40000)
        assert page.evaluate("window.loaded"),page.evaluate("window.failure")
        for name,ns in (("normal",39),("swapped",39)):
            page.select_option("#case",name)
            page.wait_for_function("name=>window.loaded===name",arg=name)
            result=page.evaluate("""async name=>{
                const p=await probe.show(name),a=probe.view.animator,b=p.built;
                if(b.data.length!==p.time.length*b.shapes.length*b.stride||!b.data.every(Number.isFinite))throw Error('bad native frame buffer');
                let count=0,maxTranslation=0;
                for(const i of [0,60,120,180,241]){
                  a.seek(p.time[i]);const [row,,alpha]=a._locate(p.time[i]);
                  if(alpha!==0)throw Error('non-recorded time');
                  for(let j=0;j<b.shapes.length;j++){
                    const mat=a.meshes[j].matrix.elements;
                    if(!mat.every(Number.isFinite))throw Error('bad matrix');
                    for(let k=0;k<3;k++)maxTranslation=Math.max(maxTranslation,Math.abs(mat[12+k]-b.data[(row*b.shapes.length+j)*b.stride+10+k]));
                    count++;
                  }
                }
                a.seek(0);a.setView('side');
                return {name,shapes:b.shapes.length,samples:p.time.length,frameChecks:count,maxTranslation,triangles:a.renderer.info.render.triangles};
            }""",name)
            assert result["shapes"]==ns and result["samples"]==242 and result["triangles"]>0 and result["maxTranslation"]==0,result
            page.locator(".anim-play").click();page.wait_for_timeout(300)
            assert page.evaluate("probe.view.animator.time")>0
            page.locator(".anim-play").click()
            assert not page.evaluate("probe.view.animator.playing")
            page.get_by_role("button",name="Iso",exact=True).click()
            page.get_by_role("button",name="Side",exact=True).click()
            page.evaluate("probe.view.seek(1.2)")
            page.wait_for_timeout(150)
            assert page.locator("#time").inner_text()=="1.200 s"
            assert page.locator("#T1").inner_text()=="26.3746 N"
            assert page.locator("#T2").inner_text()=="11.2921 N"
            assert page.locator("#qB").inner_text()==("0.3280 m" if name=="normal" else "-0.8091 m")
            page.screenshot(path=str(out/(name+".png")))
            result["play_pause_camera"]=True;results.append(result)
            print(json.dumps(result),flush=True)
        assert not errors,errors
        browser.close()
finally:
    server.shutdown()
    (out/"browser-verification.json").write_text(json.dumps({"results":results,"page_errors":errors},indent=2))
print("PASS")
