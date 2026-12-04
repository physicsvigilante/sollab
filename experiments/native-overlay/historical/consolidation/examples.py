"""Two explicit physical selections with the same renderer and MAT writer."""
from pathlib import Path
from time import perf_counter
import sys
import numpy as np

out = Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/"sollab-viewer/sollab-query-core/experiments/native-query-core"))
sys.path.insert(0,str(out.parent/"sollab-native-motion-views"))
from native_query_core import TrajectoryView
from overlay import Overlay, body_com, on_playback

study = out.parent/"sollab-three-case-lab"
template = study/"force-energy-view/ForceEnergyArrows_visual.xml"
def open_view(prefix):
    mat = prefix.with_name(prefix.name+"_res.mat")
    return Overlay(mat,prefix.with_name(prefix.name+"_visual.xml"),template,TrajectoryView(mat))

def cart(view, cases):
    start = perf_counter()
    # Selection: exterior spring port on cart; world COM of cart plus present bobs.
    com = on_playback(view.view,cases,lambda v,j: body_com(v,("cart","bob") if j==1 else ("cart","bob","bob2")))
    point = on_playback(view.view,cases,lambda v,j: v.vec2("cart.frame_a"))
    force = on_playback(view.view,cases,lambda v,j: -v.vec2("spring.frame_b",("fx","fy")))
    speed = on_playback(view.view,cases,lambda v,j: v.read("cart.v[1]"))
    view.arrow("cartSpringForce",point,force,.075,(22,105,215))
    view.dot("movingCOM",com,.065,(148,37,175))
    view.trail("comHistory",com,(.1,.2,.3),.027,(181,118,194),case=view.view.read("caseNumber"))
    view.plot("plot.springPowerOnCart_W",force[0]*speed)
    for t in (10.,20.):
        i = np.searchsorted(view.view.time,t)
        assert not any(view.data[f"comHistory.{j}.length[1]"][i] for j in (1,2,3))
    print(f"Cart selection, glyphs and cut checks: {perf_counter()-start:.3f} s")

def cylinder(view):
    start = perf_counter()
    v = view.view
    r = v.read
    # Selection: bottom contact on cylinder; source-signed native friction.
    center = v.vec2("cylBody",("r[1]","r[2]"))
    contact = center-np.vstack((np.zeros(v.n),r("R")))
    assert np.max(np.abs(contact[1]-r("t_p")))<1e-12
    valid = (abs(r("s"))<r("L_p")/2-1e-9)&(r("N")>0)&(r("refusedEdge")==0)
    friction = np.vstack((r("f_friction"),np.zeros(v.n)))
    power = -r("f_friction")*r("u")
    np.testing.assert_allclose(power,r("contact.lossPower"),atol=1e-12)
    view.arrow("contactFriction",contact,friction,.024,(220,55,42),z=.24,valid=valid)
    view.dot("plankCylinderCOM",body_com(v,("cylBody","plankBody")),.065,(148,37,175),z=.23)
    view.plot("plot.frictionDissipation_W",power)
    view.plot("plot.contactArrowValid",valid.astype(float))
    i = np.searchsorted(v.time,.1)
    print(f"CS2 selection and native power check: {perf_counter()-start:.3f} s; P(0.1 s)={power[i]:.6f} W")
    for i in np.flatnonzero(np.diff(v.time)==0):
        if r("frictionMode")[i]!=r("frictionMode")[i+1]:
            print(f"CS2 event {v.time[i]:.12f}: friction sides {friction[0,i:i+2]}, dissipation sides {power[i:i+2]}")

for source, name, select in (
        (study/"ThreeCasePlayback","CartSpringCOM",lambda view: cart(view,[TrajectoryView(study/f"Compare{n}_res.mat") for n in ("One","Two","Three")])),
        (out.parent/"sollab-native-motion-views/CS2Native","CS2FrictionPower",cylinder)):
    start = perf_counter()
    view = open_view(source)
    select(view)
    built = perf_counter()
    view.write(out/name,TrajectoryView)
    print(f"{name}: open/check/select {built-start:.3f} s; export/readback {perf_counter()-built:.3f} s")
