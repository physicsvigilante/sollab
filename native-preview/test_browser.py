"""Optional one-time smoke check; not required for familiar model variations."""
from pathlib import Path
from http.server import SimpleHTTPRequestHandler,ThreadingHTTPServer
from threading import Thread
from functools import partial
import json,sys,shutil
from playwright.sync_api import sync_playwright
out=Path(sys.argv[1]).resolve()
web=out/"web"
manifest=json.loads((web/"manifest.json").read_text())
server=ThreadingHTTPServer(("127.0.0.1",0),partial(SimpleHTTPRequestHandler,directory=str(web)))
Thread(target=server.serve_forever,daemon=True).start()
results=[];errors=[]
try:
    with sync_playwright() as p:
        chrome=shutil.which("google-chrome") or shutil.which("chromium")
        assert chrome
        browser=p.chromium.launch(executable_path=chrome,headless=True,args=["--no-sandbox","--disable-dev-shm-usage","--enable-unsafe-swiftshader","--use-angle=swiftshader"])
        page=browser.new_page(viewport={"width":1250,"height":1080})
        page.on("pageerror",lambda e:errors.append(str(e)))
        page.goto(f"http://127.0.0.1:{server.server_port}/",wait_until="networkidle")
        page.wait_for_function("window.loaded || window.failure",timeout=30000)
        assert page.evaluate("window.loaded"),page.evaluate("window.failure")
        for item in manifest:
            page.select_option("#case",item["id"])
            page.wait_for_function("id=>window.loaded===id",arg=item["id"])
            result=page.evaluate("""async id=>{
                const p=await probe.show(id),a=probe.view.animator;
                a.seek(p.time[p.time.length-1]);
                return {shapes:a.meshes.length,samples:p.time.length,finite:a.meshes.every(m=>m.matrix.elements.every(Number.isFinite)),triangles:a.renderer.info.render.triangles,readouts:document.querySelectorAll('#metrics strong').length}
            }""",item["id"])
            assert result["shapes"]==item["shapes"] and result["samples"]==item["samples"] and result["finite"] and result["triangles"]>0
            page.locator(".anim-play").click()
            page.wait_for_timeout(150)
            page.locator(".anim-play").click()
            page.get_by_role("button",name="Iso",exact=True).click()
            if item["id"]=="atwood":
                page.get_by_role("button",name="Side",exact=True).click()
            page.evaluate("probe.view.seek(probe.view.info.times[0]+.7*(probe.view.info.times[probe.view.info.times.length-1]-probe.view.info.times[0]))")
            page.wait_for_timeout(100)
            page.screenshot(path=str(out/(item["id"]+".png")),full_page=True)
            results.append(dict(id=item["id"],**result))
            print(json.dumps(results[-1]),flush=True)
        assert not errors,errors
        browser.close()
finally:
    server.shutdown()
    (out/"browser-verification.json").write_text(json.dumps({"cases":results,"page_errors":errors},indent=2))
print("PASS")
