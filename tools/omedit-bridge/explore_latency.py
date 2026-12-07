"""Slider-to-render latency of exact on-demand exploration (animation_preview), in a disposable OMEdit.

For each model: simulate once in OMEdit, open the animation, then sweep one parameter like a slider: every step is a
genuine headless simulation, reloaded into the open animation and rendered (animation_preview frame=true). Compared
with OMEdit's own resimulate (animation_resimulate). Writes qualification/explore_latency.json.

    python explore_latency.py [--port 3013]        (profile with that OMEdit MCP port, launched with -Bridge)

The three models (experiments of the owner's investigations, not in this repository) must be loaded in that OMEdit.
"""
import base64
import json
import statistics
import sys
import time
import urllib.request
from pathlib import Path

P = int(sys.argv[sys.argv.index("--port") + 1]) if "--port" in sys.argv else 3013
OM, ANIM = P, P + 30
MODELS = [  # (class, parameter, sweep values) -- slider ranges from the models' own min/max
    ("FreeFloatingRingDisc", "m", [0.25 + i * (4 - 0.25) / 11 for i in range(12)]),
    ("FiveFloatingRings", "u", [1 + i * 5 / 11 for i in range(12)]),
    ("TwentyFloatingRings", "R", [1.4 + i * 0.4 / 5 for i in range(6)]),
]


def rpc(port, tool, args=None):
    body = json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": tool, "arguments": args or {}}}).encode()
    req = urllib.request.Request(f"http://127.0.0.1:{port}/mcp", body, {"Content-Type": "application/json",
                                                                         "Accept": "application/json, text/event-stream"})
    with urllib.request.urlopen(req, timeout=900) as r:
        rep = json.loads(r.read())
    res = rep.get("result", {})
    texts = [c["text"] for c in res.get("content", []) if c.get("type") == "text"]
    if res.get("isError") or "error" in rep:
        raise RuntimeError(texts[0] if texts else str(rep))
    imgs = [c["data"] for c in res.get("content", []) if c.get("type") == "image"]
    return (json.loads(texts[-1]) if texts and texts[-1].startswith("{") else texts), imgs


def stats(xs):
    xs = sorted(xs)
    return {"median_ms": round(1000 * statistics.median(xs), 1), "min_ms": round(1000 * xs[0], 1), "max_ms": round(1000 * xs[-1], 1)}


out = {}
for cls, par, values in MODELS:
    print(f"== {cls}: slider {par}")
    t = time.perf_counter()
    rpc(OM, "simulate", {"className": cls})
    sim = time.perf_counter() - t
    rpc(ANIM, "animation_open", {"className": cls})
    rpc(ANIM, "animation_layout", {"className": cls, "mainWindow": [1400, 900], "lower": True})
    rpc(ANIM, "animation_control", {"className": cls, "time": 1.0, "play": False})
    t = time.perf_counter()
    first, _ = rpc(ANIM, "animation_preview", {"className": cls, "variables": {par: values[0]}})
    first_wall = time.perf_counter() - t
    walls, server, parts, sizes, frames = [], [], {"prepare_s": [], "simulate_s": [], "reload_s": [], "frame_s": []}, [], set()
    for v in values:
        t = time.perf_counter()
        meta, imgs = rpc(ANIM, "animation_preview", {"className": cls, "variables": {par: round(v, 6)}, "frame": True, "maxWidth": 960})
        walls.append(time.perf_counter() - t)
        server.append(meta["timings"]["total_s"])
        for k in parts:
            parts[k].append(meta["timings"][k])
        sizes.append(meta["resultMB"])
        frames.add(base64.b64decode(imgs[0])[:64].hex() + str(len(imgs[0])))
        assert meta["consistent"] is False and meta["label"].startswith("PREVIEW"), meta.get("label")
    # the playing case: slider moves while the animation runs
    rpc(ANIM, "animation_control", {"className": cls, "time": 0.2, "play": True})
    pw = []
    for v in values[:4]:
        t = time.perf_counter()
        meta, _ = rpc(ANIM, "animation_preview", {"className": cls, "variables": {par: round(v, 6)}})
        pw.append(time.perf_counter() - t)
        a = meta["animation"]
        assert a["playing"] or a["time"] >= a["stopTime"] - 1e-9, "playback must continue (or have reached the end)"
    rpc(ANIM, "animation_control", {"className": cls, "play": False})
    # exact, consistent path for comparison
    rs = []
    for v in values[:3]:
        t = time.perf_counter()
        rpc(ANIM, "animation_resimulate", {"className": cls, "variables": {par: round(v, 6)}})
        rs.append(time.perf_counter() - t)
    out[cls] = {
        "parameter": par, "simulate_in_OMEdit_s": round(sim, 2), "first_preview_incl_verification_s": round(first_wall, 3),
        "preview_with_frame_client": stats(walls), "preview_with_frame_server": stats(server),
        "parts_median_ms": {k: round(1000 * statistics.median(v), 1) for k, v in parts.items()},
        "preview_while_playing_client": stats(pw), "resimulate_client": stats(rs),
        "compact_result_MB": round(statistics.median(sizes), 3), "distinct_frames": len(frames), "steps": len(values),
    }
    print(json.dumps(out[cls], indent=1))
Path(__file__).with_name("qualification").mkdir(exist_ok=True)
Path(__file__).with_name("qualification").joinpath("explore_latency.json").write_text(json.dumps(out, indent=1))
