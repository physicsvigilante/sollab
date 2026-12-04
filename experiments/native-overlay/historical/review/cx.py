import sys, numpy as np
from pathlib import Path
D = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(D/"sollab-viewer/sollab-query-core/experiments/native-query-core")); sys.path.insert(0, str(D/"sollab-native-motion-views")); sys.path.insert(0, str(Path(__file__).parent))
from native_query_core import TrajectoryView
from overlay import Overlay
tpl = D/"sollab-three-case-lab/force-energy-view/ForceEnergyArrows_visual.xml"
cs2 = D/"sollab-native-motion-views/CS2Native"
def ov(mat_prefix, scene_prefix):
    m = mat_prefix.with_name(mat_prefix.name+"_res.mat")
    return Overlay(m, scene_prefix.with_name(scene_prefix.name+"_visual.xml"), tpl, TrajectoryView(m))
v = ov(cs2, cs2)
c = v.view.vec2("cylBody", ("r[1]", "r[2]"))
print("CS2 duplicate-time rows:", int(np.sum(np.diff(v.view.time) == 0)))
try:
    v.trail("cylTrail", c, (0.05,), 0.02, (0, 0, 0)); print("CX-trail: accepted")
except Exception as e: print("CX-trail (single case with event rows):", type(e).__name__, e)
try:
    ov(cs2, D/"sollab-three-case-lab/ThreeCasePlayback"); print("CX-pairing: accepted mismatched scene")
except Exception as e: print("CX-pairing (CS2 MAT + cart scene):", type(e).__name__, str(e)[:120])
# on_playback with distinct duplicate-time values (event sides) in a source
from overlay import on_playback
class Fake:
    def __init__(s, t, labels): s.t=t; s.l=labels
    def read(s,k): return s.l if k=="caseNumber" else s.t
src = TrajectoryView(cs2.with_name("CS2Native_res.mat"))
keep = np.r_[np.diff(src.time) > 0, True]
fake = Fake(src.time[keep], np.ones(keep.sum()))
try:
    on_playback(fake, [src], lambda s, j: s.read("f_friction")); print("CX-on_playback: accepted")
except Exception as e: print("CX-on_playback (event sides differ):", type(e).__name__, e)
