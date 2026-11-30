"""Graphical smoke test of official web viewer; no new physical simulation."""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from threading import Thread
from functools import partial
import json, sys, shutil, xml.etree.ElementTree as ET
import numpy as np
from scipy.io import loadmat
from playwright.sync_api import sync_playwright

inputs,out=map(lambda x:Path(x).resolve(),sys.argv[1:])
root=out/"web"
root.mkdir(exist_ok=True)
with ZipFile(inputs/"web.zip") as z:
    for name in z.namelist():
        if name.startswith("anim/") and not name.endswith("/"):
            assert ".." not in Path(name).parts
            p=root/name; p.parent.mkdir(exist_ok=True);p.write_bytes(z.read(name))
cases=[("pendulum","pendulum.zip","visible","resolved_scene"),("stick_slip","primitives.zip","visual","stick_slip_scene"),("gear","primitives.zip","gear","gear_scene")]
for case,archive,prefix,ref in cases:
    with ZipFile(inputs/archive) as z:
        xml=z.read(prefix+"_visual.xml").decode()
        mat=loadmat(BytesIO(z.read(prefix+"_res.mat")),chars_as_strings=False)
        r=json.loads(z.read(ref+".json"))
    names=["".join(mat["name"][:,j]).strip(" "+chr(0)) for j in range(mat["name"].shape[1])]
    assert len(set(names))==len(names)
    t=mat["data_2"][0]; assert np.array_equal(t,r["time"])
    cols={}
    for cref in {n.text.strip() for n in ET.fromstring(xml).iter("cref")}:
        d,i=map(int,mat["dataInfo"][:2,names.index(cref)])
        assert d in (1,2) and i
        v=mat[f"data_{d}"][abs(i)-1]*np.sign(i)
        if d==1:
            assert len(v)==2 and v[0]==v[1]
            v=v[:1]
        assert np.isfinite(v).all()
        cols[cref]=v.tolist()
    (root/(case+".json")).write_text(json.dumps({"xml":xml,"time":t.tolist(),"cols":cols,"ref":r},separators=(",",":"),allow_nan=False))
(root/"index.html").write_text("""<!doctype html><meta charset="utf-8"><title>SolLab native web viewer</title>
<style>*{box-sizing:border-box}body{font:16px system-ui;margin:0;background:#eef3f6;color:#203746}main{max-width:1140px;margin:22px auto}h1{font-size:27px;margin-bottom:5px}p{margin:8px 0}select,button,input{font:inherit;padding:6px;background:white;border:1px solid #b8c7cf;border-radius:5px}.anim{margin-top:14px;background:white;border:1px solid #c5d0d8;border-radius:9px;overflow:hidden}.anim-view{position:relative;height:510px}.anim-views{position:absolute;z-index:2;top:10px;left:10px;display:flex;gap:7px}.anim-bar{display:flex;padding:12px;align-items:center;gap:9px}.anim-seek{flex:1}.anim-speed{width:85px}.anim-loop svg{width:20px;height:20px}.note{padding:12px;background:#fff4d9;margin:12px 0}</style>
<script type="importmap">{"imports":{"three":"./anim/three.module.min.js"}}</script>
<main><h1>SolLab | OpenModelica native browser animation</h1><p>Archived OpenModelica 1.27.1 results · Upstream standalone WASM and Three.js renderer</p><select id="case"><option value="pendulum">Spatial double pendulum</option><option value="stick_slip">Stick-slip (limited renderer)</option><option value="gear">Gearwheel (placeholder)</option></select> <span id="status"></span><div id="viewer"></div><p class="note" id="note"></p></main>
<script type="module">
import {buildAnimData} from './anim/anim-core.js';
import {AnimView} from './anim/anim-view.js';
let view=new AnimView();document.querySelector('#viewer').append(view.el);
const cache={};
async function show(name){
  document.querySelector('#status').textContent='Loading';
  let p=cache[name];if(!p){p=await fetch(name+'.json').then(r=>r.json());p.built=await buildAnimData(p.xml,p.time,k=>p.cols[k]);cache[name]=p;}
  if(!p.built||p.built.missing.length)throw Error('Missing required native shape data');
  view.setData(p.built);view.animator.setView(name==='pendulum'?'iso':'side');
  document.querySelector('#status').textContent=p.time.length+' samples · '+p.built.shapes.length+' shapes';
  document.querySelector('#note').textContent={pendulum:'Native boxes and cylinders. This viewer interpolates transforms between samples.',stick_slip:'Upstream limitations: coil shown as cylinder, both force vectors omitted, same-time colour states collapsed.',gear:'Upstream limitation: gearwheel is a cylinder placeholder; tooth geometry absent.'}[name];
  window.loaded=name;return p;
}
window.probe={view,show};document.querySelector('#case').onchange=e=>show(e.target.value).catch(e=>{window.failure=String(e)});
show('pendulum').catch(e=>{window.failure=String(e)});
</script>""")
class Quiet(SimpleHTTPRequestHandler):
    def log_message(self,*args):pass
server=ThreadingHTTPServer(("127.0.0.1",0),partial(Quiet,directory=str(root)))
Thread(target=server.serve_forever,daemon=True).start()
errors=[]; logs=[]; results=[]
try:
    with sync_playwright() as pw:
        chrome=shutil.which("google-chrome") or shutil.which("chromium")
        assert chrome,"Runner browser not found"
        browser=pw.chromium.launch(executable_path=chrome,headless=True,args=["--no-sandbox","--disable-dev-shm-usage","--enable-unsafe-swiftshader","--use-angle=swiftshader"])
        page=browser.new_page(viewport={"width":1300,"height":900},device_scale_factor=1)
        page.on("pageerror",lambda e:errors.append(str(e)))
        page.on("console",lambda msg:logs.append(msg.type+": "+msg.text[:500]))
        page.goto(f"http://127.0.0.1:{server.server_port}/",wait_until="networkidle")
        page.wait_for_function("window.loaded || window.failure",timeout=30000)
        assert page.evaluate("window.loaded"),page.evaluate("window.failure")
        for name,_,_,_ in cases:
            page.select_option("#case",name)
            page.wait_for_function("name=>window.loaded===name",arg=name)
            info=page.evaluate("""async name=>{
              let p=await probe.show(name),a=probe.view.animator,d=p.built.data,ns=p.built.shapes.length;
              let residual=0,frames=0;
              for(let i of [0,Math.floor(p.time.length/4),Math.floor(p.time.length/2),p.time.length-1]){
                a.seek(p.time[i]);let [row,,alpha]=a._locate(p.time[i]);if(alpha!==0)throw Error('expected exact time');
                for(let s=0;s<ns;s++){
                  let m=a.meshes[s].matrix.elements,k=(row*ns+s)*20;
                  if(!m.every(Number.isFinite))throw Error('nonfinite mesh');
                  for(let j=0;j<3;j++)residual=Math.max(residual,Math.abs(m[12+j]-d[k+10+j]));
                  frames++;
                }
              }
              const ctx=a.renderer.getContext();
              return {name,shapes:ns,frameChecks:frames,translationResidual:residual,springCylinderPlaceholder:a.unit[8]===a.unit[2],gearCylinderPlaceholder:a.unit[7]===a.unit[2],glVersion:ctx.getParameter(ctx.VERSION)};
            }""",name)
            assert info["translationResidual"]<1e-9
            page.locator('.anim-seek').evaluate("e=>{e.value='300';e.dispatchEvent(new Event('input'))}")
            seek=page.evaluate("probe.view.animator.time")
            page.locator(".anim-play").click()
            page.wait_for_timeout(300)
            advanced=page.evaluate("probe.view.animator.time")
            page.locator(".anim-play").click()
            assert advanced>seek and not page.evaluate("probe.view.animator.playing")
            page.get_by_role("button",name="Iso",exact=True).click()
            page.get_by_role("button",name="Side",exact=True).click()
            page.evaluate("""name=>{let a=probe.view.animator;a.setView(name==='pendulum'?'iso':'side');a.seek(name==='pendulum'?1.2:name==='stick_slip'?4:1)}""",name)
            page.wait_for_timeout(200)
            page.screenshot(path=str(out/(name+".png")))
            info["playback"]=True;results.append(info);print(json.dumps(info),flush=True)
        assert not errors,errors
        browser.close()
finally:
    server.shutdown()
    (out/"browser-verification.json").write_text(json.dumps({"results":results,"pageErrors":errors,"console":logs},indent=2))
print("PASS")
