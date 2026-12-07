"""Qualification suite for the OMEdit animation bridge + sollab-animation MCP server.

Runs ONLY in a disposable profile (default profiles\\om-bridge-qual, OMEdit MCP 3014, bridge 3034, animation MCP 3044),
launched through launch-omedit-1.28-dev.ps1 -Bridge. It never touches other OMEdit sessions (stops only the processes
it started). Writes qualification/report.json and report.md and exits non-zero if any check fails.

    python qualify.py [--keep]      (--keep: leave the qualification OMEdit running afterwards)
"""
import base64
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import threading
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from native_toolchain import OM, TOOLS  # noqa: E402
PROFILE = TOOLS / "profiles" / "om-bridge-qual"
P = 3014
OMEDIT, BRIDGE, ANIM = P, P + 20, P + 30
MODEL_SRC = HERE / "fixtures" / "TwentyFloatingRings.mo"  # 20 nested free rings (the scaling test model)
CLS = "TwentyFloatingRings"
OUT = HERE / "qualification"
CHECKS, METRICS = [], {}
STARTED = []


# ----------------------------------------------------------------------------------------------------------------------
def rpc(port, tool, args=None, timeout=900):
    body = json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": tool, "arguments": args or {}}}).encode()
    req = urllib.request.Request(f"http://127.0.0.1:{port}/mcp", body, {"Content-Type": "application/json", "Accept": "application/json, text/event-stream"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        rep = json.loads(r.read())
    res = rep.get("result", {})
    texts = [c["text"] for c in res.get("content", []) if c.get("type") == "text"]
    imgs = [c["data"] for c in res.get("content", []) if c.get("type") == "image"]
    if res.get("isError") or "error" in rep:
        raise RuntimeError(texts[0] if texts else str(rep))
    return texts, imgs


def om(tool, **a):
    return rpc(OMEDIT, tool, a)[0][0]


def anim(tool, **a):
    texts, imgs = rpc(ANIM, tool, a)
    out = json.loads(texts[-1]) if texts else {}
    if imgs:
        out["_png"] = base64.b64decode(imgs[0])
    return out


def anim_err(tool, **a):
    try:
        anim(tool, **a)
        return None
    except RuntimeError as e:
        return str(e)


def br(op, **a):
    req = urllib.request.Request(f"http://127.0.0.1:{BRIDGE}/api", json.dumps({"op": op, **a}).encode(), {"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())


def h(png):
    return hashlib.sha256(png).hexdigest()[:12]


def check(name, ok, **data):
    CHECKS.append({"check": name, "pass": bool(ok), **data})
    print(("PASS " if ok else "FAIL ") + name + ("" if ok else "  " + json.dumps(data)[:600]))
    return ok


def wait(cond, timeout=60, step=0.05):
    t = time.time()
    while time.time() - t < timeout:
        try:
            if cond():
                return True
        except Exception:
            pass
        time.sleep(step)
    return False


def frame(**a):
    f = anim("animation_frame", **a)
    return f["_png"], f


def cam_of(st):
    c = st["camera"]
    return c["center"] + c["orientation"] + [c["distance"]]


def differs(a, b, tol=1e-4):
    return max(abs(x - y) for x, y in zip(a, b)) > tol


# ----------------------------------------------------------------------------------------------------------------------
def ps(cmd):
    return subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-Command", cmd], capture_output=True, text=True,
                          stdin=subprocess.DEVNULL)


def stop_started():
    for pid in STARTED:
        ps(f"Stop-Process -Id {pid} -Force -ErrorAction SilentlyContinue")
    STARTED.clear()


def stop_anim_server():
    ps(f"Get-CimInstance Win32_Process | Where-Object {{ $_.CommandLine -like '*sollab_animation_mcp.py*--omedit-port {P}*' }} | "
       f"ForEach-Object {{ Stop-Process -Id $_.ProcessId -Force }}")


def launch(exe=None):
    model = PROFILE / "model" / MODEL_SRC.name
    balls = PROFILE / "model" / "StructuralBalls.mo"
    cmd = f"& '{HERE / 'launch-omedit-1.28-dev.ps1'}' -Bridge -ProfileDir '{PROFILE}' -Files '{model}','{balls}'"
    if exe:
        cmd += f" -Exe {exe}"
    # Output to a file, not a pipe: OMEdit and the MCP server inherit the handles and would keep a pipe open.
    log = OUT / "launch.out"
    with open(log, "w") as f:
        subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-Command", cmd], stdout=f, stderr=subprocess.STDOUT,
                       stdin=subprocess.DEVNULL)
    out = log.read_text()
    pid = int(out.split("pid=")[1].split()[0])
    STARTED.append(pid)
    return pid


def setup_profile():
    (PROFILE / "AppData" / "Roaming" / "openmodelica").mkdir(parents=True, exist_ok=True)
    (PROFILE / "AppData" / "Roaming" / ".openmodelica").mkdir(parents=True, exist_ok=True)
    lib = PROFILE / "AppData" / "Roaming" / ".openmodelica" / "libraries"
    if not lib.exists():
        ps(f"New-Item -ItemType Junction -Path '{lib}' -Target '{TOOLS / 'profiles' / 'om-1.28-dev' / 'AppData' / 'Roaming' / '.openmodelica' / 'libraries'}'")
    (PROFILE / "AppData" / "Roaming" / "openmodelica" / "omedit.ini").write_text(
        f"[modelContextProtocol]\nenabled=true\nenableAdminTools=false\nhostAddress=localhost\nport={P}\n")
    (PROFILE / "model").mkdir(exist_ok=True)
    shutil.copy(MODEL_SRC, PROFILE / "model" / MODEL_SRC.name)
    shutil.copy(HERE / "fixtures" / "StructuralBalls.mo", PROFILE / "model" / "StructuralBalls.mo")


# ----------------------------------------------------------------------------------------------------------------------
def suite():
    st = anim("animation_status")
    check("bridge loaded on the allow-listed build", st.get("pinnedBuild") is True, exe=st.get("exe"))

    t = time.perf_counter()
    om("simulate", className=CLS)
    METRICS["simulate_s"] = round(time.perf_counter() - t, 2)
    s = anim("animation_open", className=CLS)
    check("open: native animation of the existing result, no recompile", s["loaded"] and s["objects"] == 64, open_ms=s.get("open_ms"))
    METRICS["open_ms"] = s.get("open_ms")
    s = anim("animation_layout", mainWindow=[1400, 900], maximize=True, lower=True)
    check("layout: animation pane enlarged", s["viewerSize"][0] > 600 and s["viewerSize"][1] > 300, viewerSize=s["viewerSize"])
    anim("animation_camera", view="Front")

    # --- frames ------------------------------------------------------------------------------------------------------
    anim("animation_control", time=0.0, play=False)
    a = [frame(time=0.5)[0] for _ in range(3)]
    check("frame determinism: same time, byte-identical frames (3/3)", len({h(x) for x in a}) == 1, hashes=[h(x) for x in a])
    hs = {t: h(frame(time=t)[0]) for t in (0.3, 1.1, 2.4)}
    check("frame: different times give different frames", len(set(hs.values())) == 3 and h(a[0]) not in hs.values(), hashes=hs)
    after = anim("animation_state")
    check("frame(time) restores the previous time and pause state", abs(after["time"] - 0.0) < 1e-9 and not after["playing"], state_time=after["time"])
    grab = [frame(time=0.5)[1] for _ in range(5)]
    METRICS["frame_grab_ms"] = [round(g["grab_ms"], 2) for g in grab]
    METRICS["frame_png_ms"] = [round(g["png_ms"], 2) for g in grab]
    for t in (0.7, 1.9, 0.2):  # seek, then plain frame: never stale
        anim("animation_control", time=t)
        check(f"seek freshness at t={t}: frame after seek equals frame(time)", h(frame()[0]) == h(frame(time=t)[0]))

    # --- camera -----------------------------------------------------------------------------------------------------
    anim("animation_control", time=1.0)
    prev = anim("animation_camera", view="Isometric")
    prev_png = frame()[0]
    for v in ("Side", "Front", "Top", "Isometric"):
        s = anim("animation_camera", view=v)
        png = frame()[0]
        if v != "Isometric":
            check(f"camera view {v}: pose and pixels change", differs(cam_of(s), cam_of(prev)) and h(png) != h(prev_png))
        else:
            check("camera view Isometric again: identical pose and frame", not differs(cam_of(s), cam_of(prev), 1e-6) and h(png) == h(prev_png))
        last, last_png = s, png
    saved, saved_png = anim("animation_state"), frame()[0]
    for name, a_ in (("orbit", {"orbit": [30, -10]}), ("pan", {"pan": [60, 25]}), ("zoom", {"zoom": 2.0}), ("fit", {"fit": True})):
        before = anim("animation_state")
        b_png = frame()[0]
        s = anim("animation_camera", **a_)
        check(f"camera {name}: pose and pixels change", differs(cam_of(s), cam_of(before)) and h(frame()[0]) != h(b_png))
    c = saved["camera"]
    s = anim("animation_camera", set={"center": c["center"], "orientation": c["orientation"], "distance": c["distance"]})
    set_png = frame()[0]
    pose_err = max(abs(x - y) for x, y in zip(cam_of(s), cam_of(saved)))
    check("camera set: exact pose round trip and identical frame", pose_err < 1e-5 and h(set_png) == h(saved_png),
          pose_err=pose_err, saved=cam_of(saved), got=cam_of(s), frames=[h(saved_png), h(set_png)])
    anim("animation_camera", view="Front")

    # --- visibility ---------------------------------------------------------------------------------------------------
    base_png = frame()[0]
    s = anim("animation_visibility", hide=[f"port[{i}]" for i in range(1, 6)])
    hid_png = frame()[0]
    check("visibility: hide 5 rings by prefix", len(s["hiddenObjects"]) == 5 and h(hid_png) != h(base_png), hidden=s["hiddenObjects"])
    s = anim("animation_visibility", show=[f"port[{i}]" for i in range(1, 6)])
    check("visibility: show restores the identical frame", len(s["hiddenObjects"]) == 0 and h(frame()[0]) == h(base_png))
    e = anim_err("animation_visibility", hide=["noSuchObject"])
    check("visibility: unknown name is an error (no silent no-op)", e is not None and "noSuchObject" in e, error=e)
    s = anim("animation_visibility", list=True)
    check("visibility: list returns every object id", len(s["objectIds"]) == 64)

    # --- clock --------------------------------------------------------------------------------------------------------
    anim("animation_control", time=0.2, speed=1)
    anim("animation_control", play=True)
    t0, s0 = time.perf_counter(), anim("animation_state")["time"]
    time.sleep(0.6)
    s1 = anim("animation_state")
    rate = (s1["time"] - s0) / (time.perf_counter() - t0)
    check("play: model time advances at speed 1", s1["playing"] and 0.8 < rate < 1.2, rate=rate)
    anim("animation_control", speed=2, time=0.2)
    t0, s0 = time.perf_counter(), anim("animation_state")["time"]
    time.sleep(0.5)
    rate2 = (anim("animation_state")["time"] - s0) / (time.perf_counter() - t0)
    check("speed 2: model time advances twice as fast", 1.6 < rate2 < 2.4, rate=rate2)
    s = anim("animation_control", play=False, speed=1)
    t_p = s["time"]
    time.sleep(0.3)
    check("pause: time stops", not anim("animation_state")["playing"] and abs(anim("animation_state")["time"] - t_p) < 1e-12)
    check("repeat on/off is reported", anim("animation_control", repeat=True)["repeat"] and not anim("animation_control", repeat=False)["repeat"])

    # --- resimulate: consistent path with restore ---------------------------------------------------------------------
    anim("animation_visibility", hide=[f"port[{i}]" for i in range(1, 6)])
    cam0 = cam_of(anim("animation_state"))
    for k, (label, play, t_set, delay) in enumerate((("playing", True, 0.1, 0.3), ("paused", False, 1.2, 0.0),
                                                      ("paused after forward seek", False, 2.0, 0.0))):
        # playing at speed 0.5 so the run cannot reach the 3 s stop time (OMEdit then pauses at the end, correctly)
        anim("animation_control", speed=0.5 if play else 1, time=t_set, play=play)
        time.sleep(delay)
        tb = time.perf_counter()
        b = anim("animation_state")
        r = anim("animation_resimulate", className=CLS, variables={"R": 1.52 + 0.02 * k})
        st = r["animation"]
        wall = time.perf_counter() - tb
        ok_t = (b["time"] <= st["time"] <= b["time"] + wall + 0.05) if play else abs(st["time"] - b["time"]) < 1e-9
        check(f"resimulate ({label}): time, play state, hidden objects and camera kept",
              ok_t and st["playing"] == play and len(st["hiddenObjects"]) == 5 and not differs(cam_of(st), cam0, 1e-6)
              and st["generation"] > b["generation"] and r["consistent"],
              before=b["time"], after=st["time"], wall=wall, playing=st["playing"], reloadedBy=r.get("reloadedBy"), timings=r["timings"])
        METRICS.setdefault("resimulate", []).append(r["timings"] | {"reloadedBy": r.get("reloadedBy")})
    anim("animation_control", play=False)
    r = anim("animation_resimulate", className=CLS, variables={"R": 1.6})
    check("resimulate: OMEdit holds the new parameter value", abs(float(r["parameters"]["R"]) - 1.6) < 1e-12, parameters=r["parameters"])
    # pause shortly before a resimulate
    anim("animation_control", time=0.3, play=True)
    time.sleep(0.2)
    s = anim("animation_control", play=False)
    r = anim("animation_resimulate", className=CLS, variables={"R": 1.55})
    check("resimulate right after pause: stays paused at the same time", not r["animation"]["playing"] and abs(r["animation"]["time"] - s["time"]) < 1e-9)

    # --- native auto-reload path ("Simulate with Animation" window) ----------------------------------------------------
    om("createClass", className="RingsQual", extendsClass=CLS, specialization="model")
    n0 = len(br("status")["windows"])
    pid = br("status")["pid"]
    seen = []

    def watch_titles():  # diagnostics only: visible window titles of the test OMEdit while the native step runs
        import ctypes, ctypes.wintypes as W
        for _ in range(60):
            if done.is_set():
                return
            time.sleep(2)
            out = []
            @ctypes.WINFUNCTYPE(W.BOOL, W.HWND, W.LPARAM)
            def cb(hw, _l):
                pp = W.DWORD(); ctypes.windll.user32.GetWindowThreadProcessId(hw, ctypes.byref(pp))
                if pp.value == pid and ctypes.windll.user32.IsWindowVisible(hw):
                    buf = ctypes.create_unicode_buffer(256); ctypes.windll.user32.GetWindowTextW(hw, buf, 256); out.append(buf.value)
                return True
            ctypes.windll.user32.EnumWindows(cb, 0)
            seen.append(out)
    done = threading.Event()
    wt = threading.Thread(target=watch_titles, daemon=True)
    wt.start()
    try:
        br("simulateWithAnimation")
    except Exception as ex:  # noqa: BLE001
        check("native Simulate with Animation returned", False, error=repr(ex), titles=seen[-3:])
    done.set()
    ok = wait(lambda: len([w for w in br("status")["windows"] if w["file"] == "RingsQual_res.mat"]) == 1, timeout=120)
    check("native Simulate with Animation window opened (programmatically)", ok, windows=br("status")["windows"],
          activeModel=om("activeModel") if True else None, windowsBefore=n0)
    if ok:
        win = {"className": "RingsQual"}
        anim("animation_layout", **win)
        anim("animation_visibility", **win, hide=["port[1]", "port[2]"])
        anim("animation_control", **win, time=0.8, play=False)
        r = anim("animation_resimulate", className="RingsQual", variables={"R": 1.45})
        st = r["animation"]
        check("native reload after resimulate: restored by the bridge before use", r.get("reloadedBy") == "omedit" and abs(st["time"] - 0.8) < 1e-9
              and len(st["hiddenObjects"]) == 2 and not st["playing"], reloadedBy=r.get("reloadedBy"), rebuild=st.get("lastRebuild"))
        METRICS["native_reload_restore"] = st.get("lastRebuild")
        # Near the stop time while playing, on OMEdit's own reload: the restored view must not play past the end.
        anim("animation_control", **win, time=2.95, play=True)
        r = anim("animation_resimulate", className="RingsQual", variables={"R": 1.47})
        st = r["animation"]
        check("resimulate near the stop time (native reload): ends paused at the stop time", r.get("reloadedBy") == "omedit"
              and not st["playing"] and abs(st["time"] - st["stopTime"]) < 1e-9, time=st["time"], playing=st["playing"],
              reloadedBy=r.get("reloadedBy"))
        # MCP simulate clears OMEdit's "with animation" flag; the next resimulate must still update the animation.
        om("simulate", className="RingsQual")
        anim("animation_control", **win, time=0.9)
        r = anim("animation_resimulate", className="RingsQual", variables={"R": 1.5})
        check("after an MCP simulate (flag cleared), resimulate still updates the animation", r.get("reloadedBy") == "bridge"
              and abs(r["animation"]["time"] - 0.9) < 1e-9, reloadedBy=r.get("reloadedBy"))
        s = anim("animation_close", className="RingsQual")
        check("animation_close closes the window", s.get("closed") is True and all(w["file"] != "RingsQual_res.mat" for w in br("status")["windows"]))

    # --- precomputed cases ---------------------------------------------------------------------------------------------
    win = {"className": CLS}
    anim("animation_control", **win, time=1.5, play=False)
    t = time.perf_counter()
    r = anim("animation_cases", className=CLS, cases=[{"name": "R14", "variables": {"R": 1.4}}, {"name": "R17", "variables": {"R": 1.7}},
                                                      {"name": "R20", "variables": {"R": 2.0}}])
    METRICS["cases_3_s"] = round(time.perf_counter() - t, 2)
    check("cases: headless run reproduces OMEdit's result exactly before cases are trusted", r["baselineReproduced"]["maxRelDiff"] <= 1e-10,
          reproduced=r["baselineReproduced"])
    base_png = frame(**win)[0]
    pngs = {}
    for cid in ("R14", "R17", "R20", "R14"):
        t = time.perf_counter()
        s = anim("animation_case", className=CLS, case=cid)
        dt = time.perf_counter() - t
        METRICS.setdefault("case_switch_s", []).append(round(dt, 3))
        png = frame(**win)[0]
        pngs.setdefault(cid, []).append(h(png))
        check(f"case {cid}: labelled, flagged inconsistent, time/hidden kept", s["label"].startswith("CASE " + cid) and s["consistent"] is False
              and abs(s["time"] - 1.5) < 1e-9 and len(s["hiddenObjects"]) == 5, label=s["label"], time=s["time"])
    check("cases: different cases give different frames, the same case the same frame",
          len({pngs[c][0] for c in ("R14", "R17", "R20")}) == 3 and pngs["R14"][0] == pngs["R14"][1], pngs=pngs)
    s = anim("animation_case", className=CLS, case="baseline")
    check("case baseline: back to OMEdit's result, consistent, identical frame", s["consistent"] and s["label"] == "" and h(frame(**win)[0]) == h(base_png))
    # Consistency is derived from what the window shows, also without className (Neon review #2).
    anim("animation_case", className=CLS, case="R17")
    st_nc = anim("animation_state")
    check("state without className while a case is shown: reports the case, not consistent", st_nc["consistent"] is False
          and st_nc["case"] == "R17", consistency=[st_nc["case"], st_nc["consistent"]])
    man = json.loads(Path(anim("animation_status")["sessions"][CLS]["manifest"]).read_text())
    tampered = Path(man["cases"]["R20"]["result"])
    data = tampered.read_bytes()
    tampered.write_bytes(data + b"\0")
    e = anim_err("animation_case", className=CLS, case="R20")
    tampered.write_bytes(data)
    check("cases: a modified case file is refused", e is not None and "modified" in e, error=e)
    noscene = tampered.with_name("noscene_res.mat")
    shutil.copy(tampered, noscene)
    cur = anim("animation_state", className=CLS)
    r = br("reload", window=cur["path"], path=str(noscene))
    noscene.unlink()
    after = anim("animation_state", className=CLS)
    check("reload of a result OMEdit cannot show (no scene file) fails loudly; window, path and label unchanged",
          not r["ok"] and "scene file" in r.get("error", "") and after["path"] == cur["path"] and after["generation"] == cur["generation"]
          and after["label"] == cur["label"], reply=r.get("error"))
    # Invalid case values never reach the simulation (Neon review #3, #17).
    for name, case, needle in (("non-numeric value", {"name": "bad", "variables": {"R": "abc"}}, "not a number"),
                               ("injected newline", {"name": "bad", "variables": {"R": "1.3\nomega=9"}}, "not a number"),
                               ("reserved name", {"name": "baseline", "variables": {"R": 1.3}}, "reserved"),
                               ("misspelt variable", {"name": "bad", "variables": {"Rr": 1.3}}, "not a variable")):
        e = anim_err("animation_cases", className=CLS, cases=[case])
        check(f"cases: {name} is refused", e is not None and needle in e, error=e)
    # A partly invalid resimulate changes nothing (Neon review #13).
    r_before = json.loads(om("getSimulationResultVariables", className=CLS, filter="^R$"))["R"]["value"]
    e = anim_err("animation_resimulate", className=CLS, variables={"R": 1.65, "noSuchParameter": 1})
    r_after = json.loads(om("getSimulationResultVariables", className=CLS, filter="^R$"))["R"]["value"]
    check("resimulate with an invalid variable is refused and changes nothing", e is not None and "nothing changed" in e and r_before == r_after,
          error=e, before=r_before, after=r_after)
    # Re-running cases while a case is shown (Neon review #8).
    r = anim("animation_cases", className=CLS, cases=[{"name": "R15", "variables": {"R": 1.5}}])
    st = anim("animation_state", className=CLS)
    s = anim("animation_case", className=CLS, case="R15")
    check("cases re-run while a case is shown: window back to baseline first, new case usable", st["consistent"] and s["label"].startswith("CASE R15"))
    # A new set that fails part-way keeps the previous set intact and usable (Neon review H2).
    e = anim_err("animation_cases", className=CLS, cases=[{"name": "OK1", "variables": {"R": 1.45}}, {"name": "BAD", "variables": {"q": 2.0}}])
    s2 = anim("animation_case", className=CLS, case="R15")
    left = sorted(f.name for f in Path(anim("animation_status")["sessions"][CLS]["manifest"]).parent.glob("*_res.mat"))
    check("a failing new case set leaves the previous set intact and usable", e is not None and s2["label"].startswith("CASE R15")
          and "OK1_res.mat" not in left and not (Path(anim("animation_status")["sessions"][CLS]["manifest"]).parent / "_staging").exists(),
          error=(e or "")[:200], left=left)
    for cases_, needle in (([{"name": "PreviewA", "variables": {"R": 1.4}}], "reserved"),
                           ([{"name": "Case1", "variables": {"R": 1.4}}, {"name": "case1", "variables": {"R": 1.5}}], "duplicated")):
        e = anim_err("animation_cases", className=CLS, cases=cases_)
        check(f"case names: {cases_[-1]['name']} refused ({needle}, case-insensitive)", e is not None and needle in e, error=e)
    # A resimulate returns to the baseline and discards cases computed from the old baseline (Neon review #1).
    r = anim("animation_resimulate", className=CLS, variables={"R": 1.6})
    check("resimulate while a case is shown returns to the consistent baseline first", r["consistent"] and r["animation"]["label"] == ""
          and "back_to_baseline_s" in r["timings"] and "casesDiscarded" in r, timings=r["timings"])
    e = anim_err("animation_case", className=CLS, case="R15")
    check("cases from before a resimulate are refused (stale baseline)", e is not None and "no current precomputed cases" in e, error=e)

    # --- compact results, cleanup and exact on-demand previews ----------------------------------------------------------
    r = anim("animation_cases", className=CLS, cases=[{"name": f"C{i}", "variables": {"R": 1.4 + 0.1 * i}} for i in range(3)])
    r2 = anim("animation_cases", className=CLS, cases=[{"name": "D0", "variables": {"R": 1.45}}])
    cdir = Path(r2["manifest"]).parent
    left = sorted(f.name for f in cdir.glob("*_res.mat"))
    check("cases are compact (scene + top-level, single precision) and a new set removes the previous one",
          r["storedMB"] / 3 < 2.0 and r2["previousFilesRemoved"] > 0 and left == ["D0_res.mat"], perCaseMB=r["storedMB"] / 3, left=left)
    anim("animation_control", className=CLS, time=1.0, play=False)
    t = time.perf_counter()
    texts, imgs = rpc(ANIM, "animation_preview", {"className": CLS, "variables": {"R": 1.62}, "frame": True})
    meta = json.loads(texts[-1])
    METRICS["preview_with_frame_s"] = round(time.perf_counter() - t, 3)
    METRICS["preview_timings"] = meta["timings"]
    check("preview: exact run shown in place, labelled, inconsistent, time kept, frame returned", imgs and meta["label"].startswith("PREVIEW")
          and meta["consistent"] is False and meta["case"] == "preview" and abs(meta["time"] - 1.0) < 1e-9, label=meta.get("label"))
    p1 = anim("animation_preview", className=CLS, variables={"R": 1.5})
    p2 = anim("animation_preview", className=CLS, variables={"R": 1.62})
    check("preview: alternating result slots (the shown file is never overwritten)", Path(p1["result"]).name != Path(p2["result"]).name,
          slots=[Path(p1["result"]).name, Path(p2["result"]).name])
    e = anim_err("animation_preview", className=CLS, variables={"R": "abc"})
    check("preview: invalid value refused", e is not None and "not a number" in e, error=e)
    s = anim("animation_case", className=CLS, case="D0")
    check("preview then case: the case set stays usable", s["label"].startswith("CASE D0"))
    pf = anim("animation_preview", className=CLS, variables={"R": 1.62}, full=True)
    check("preview full=true writes a complete result for inspection", pf["resultMB"] > 5 * p2["resultMB"], full=pf["resultMB"], compact=p2["resultMB"])
    r = anim("animation_resimulate", className=CLS, variables={"R": 1.6})
    check("resimulate after previews returns to the consistent baseline", r["consistent"] and r["animation"]["label"] == "")

    # --- Preview back to the baseline without a case set ----------------------------------------------------------------
    anim("animation_preview", className=CLS, variables={"R": 1.58})
    s = anim("animation_case", className=CLS, case="baseline")
    check("preview -> case 'baseline' without any case set returns to OMEdit's result", s["consistent"] and s["label"] == "")

    # --- camera follow ----------------------------------------------------------------------------------------------------
    sys.path.insert(0, str(HERE))
    import sollab_animation_mcp as server  # OMEdit's own result reader, to check what the camera follows

    def point_in_result(path, names, t):
        r = server.Result(path)
        try:
            tt = r.traj("time")
            return [float(numpy_interp(t, tt, r.traj(n))) for n in names]
        finally:
            r.close()

    def numpy_interp(t, xs, ys):
        i = max(0, min(len(xs) - 2, next((k for k in range(len(xs) - 1) if xs[k] <= t <= xs[k + 1]), len(xs) - 2)))
        w = 0.0 if xs[i + 1] == xs[i] else (t - xs[i]) / (xs[i + 1] - xs[i])
        return ys[i] + w * (ys[i + 1] - ys[i])

    wheel = ["port[20].wheel.r[1]", "port[20].wheel.r[2]", "port[20].wheel.r[3]"]
    anim("animation_control", className=CLS, time=0.5, play=False)
    before = anim("animation_state", className=CLS)["camera"]
    f = anim("animation_follow", className=CLS, object="port[20].wheel")
    res = [anim("animation_control", className=CLS, time=t) for t in (0.7, 1.9)]
    path = anim("animation_state", className=CLS)["path"]
    exp = [point_in_result(path, wheel, t) for t in (0.7, 1.9)]
    err = max(abs(a - b) for st, e in zip(res, exp) for a, b in zip(st["camera"]["center"], e))
    same_view = all(not differs(st["camera"]["orientation"] + [st["camera"]["distance"]],
                                before["orientation"] + [before["distance"]], 1e-6) for st in res)
    check("follow object: camera centre = the object's position from the result at each time; orientation and zoom kept",
          f["follow"]["mode"] == "object" and err < 1e-4 and same_view and differs(res[0]["camera"]["center"], res[1]["camera"]["center"]),
          err=err, mode=f["follow"])
    frame(className=CLS, time=1.2)  # a grabbed frame at another time also follows, then playback returns
    v = anim("animation_follow", className=CLS, variables=wheel)
    st = anim("animation_control", className=CLS, time=1.3)
    e2 = max(abs(a - b) for a, b in zip(st["camera"]["center"], point_in_result(path, wheel, 1.3)))
    check("follow variables (a point of the result): camera centre = the point", v["follow"]["mode"] == "variables" and e2 < 1e-4, err=e2)
    anim("animation_follow", className=CLS, object="port[20].wheel")
    r = anim("animation_resimulate", className=CLS, variables={"R": 1.55})
    st = anim("animation_control", className=CLS, time=1.4)
    p2 = anim("animation_state", className=CLS)["path"]
    e3 = max(abs(a - b) for a, b in zip(st["camera"]["center"], point_in_result(p2, wheel, 1.4)))
    pv = anim("animation_preview", className=CLS, variables={"R": 1.7})
    st2 = anim("animation_control", className=CLS, time=1.4)
    e4 = max(abs(a - b) for a, b in zip(st2["camera"]["center"], point_in_result(pv["result"], wheel, 1.4)))
    check("follow continues through resimulate and preview (on the new results)", st["follow"]["mode"] == "object"
          and st2["follow"]["mode"] == "object" and e3 < 1e-4 and e4 < 2e-3, errResim=e3, errPreview=e4)
    anim("animation_case", className=CLS, case="baseline")
    k = anim("animation_follow", className=CLS, object="port[20].wheel", keepOffset=True)
    off = k["follow"]["offset"]
    st = anim("animation_control", className=CLS, time=2.2)
    e5 = max(abs(st["camera"]["center"][i] - point_in_result(st["path"], wheel, 2.2)[i] - off[i]) for i in range(3))
    check("follow keepOffset keeps the framing offset", e5 < 1e-4, err=e5, offset=off)
    s0 = anim("animation_follow", className=CLS, stop=True)
    c0 = s0["camera"]["center"]
    c1 = anim("animation_control", className=CLS, time=0.3)["camera"]["center"]
    check("follow stop: a stationary camera stays put", s0["follow"]["mode"] == "stationary" and not differs(c0, c1, 1e-9))
    anim("animation_follow", className=CLS, object="port[20].wheel")
    e = anim_err("animation_follow", className=CLS, object="noSuchObject")
    st = anim("animation_state", className=CLS)
    check("a failed follow request leaves the current follow in force", st["follow"].get("object") == "port[20].wheel", follow=st["follow"])
    disc = ["body21.r[1]", "body21.r[2]"]  # not a scene reference, not top-level: kept in compact output only because followed
    anim("animation_follow", className=CLS, variables=disc)
    r = anim("animation_resimulate", className=CLS, variables={"R": 1.56})
    st = anim("animation_control", className=CLS, time=1.6)
    e6 = max(abs(a - b) for a, b in zip(st["camera"]["center"][:2], point_in_result(st["path"], disc, 1.6)))
    pv = anim("animation_preview", className=CLS, variables={"R": 1.66})
    st2 = anim("animation_control", className=CLS, time=1.6)
    e7 = max(abs(a - b) for a, b in zip(st2["camera"]["center"][:2], point_in_result(pv["result"], disc, 1.6)))
    check("follow variables continues through resimulate and a compact preview (followed variables are kept)",
          st2["follow"].get("active") is True and e6 < 1e-4 and e7 < 2e-3, err=[e6, e7], follow=st2["follow"])
    anim("animation_case", className=CLS, case="baseline")
    anim("animation_follow", className=CLS, stop=True)
    e = anim_err("animation_follow", className=CLS, object="noSuchObject")
    check("follow: unknown object is an error", e is not None and "noSuchObject" in e, error=e)

    # --- co-rotating frames (absolute attachment to the target; user camera moves kept) ------------------------------------
    def qmul(a, b):
        w1, x1, y1, z1 = a; w2, x2, y2, z2 = b
        return [w1*w2 - x1*x2 - y1*y2 - z1*z2, w1*x2 + x1*w2 + y1*z2 - z1*y2, w1*y2 - x1*z2 + y1*w2 + z1*x2, w1*z2 + x1*y2 - y1*x2 + z1*w2]

    def rz(phi):
        return [math.cos(phi/2), 0.0, 0.0, math.sin(phi/2)]

    def rotz(v, phi):
        c, s_ = math.cos(phi), math.sin(phi)
        return [c*v[0] - s_*v[1], s_*v[0] + c*v[1], v[2]]

    def qdiff(a, b):  # sign-invariant distance of two unit quaternions
        return 1 - abs(sum(x*y for x, y in zip(a, b)))

    body = ["body21.r[1]", "body21.r[2]", "body21.phi"]
    anim("animation_control", className=CLS, time=0.4, play=False)
    anim("animation_camera", className=CLS, view="Front")
    c = anim("animation_follow", className=CLS, variables=body[:2], angle="body21.phi", keepOffset=True)
    path = anim("animation_state", className=CLS)["path"]
    st1, st2 = (anim("animation_control", className=CLS, time=t) for t in (0.4, 1.7))
    (x1, y1, f1), (x2, y2, f2) = (point_in_result(path, body, t) for t in (0.4, 1.7))
    o1 = [st1["camera"]["center"][0] - x1, st1["camera"]["center"][1] - y1, st1["camera"]["center"][2]]
    o2 = [st2["camera"]["center"][0] - x2, st2["camera"]["center"][1] - y2, st2["camera"]["center"][2]]
    eo = max(abs(a - b) for a, b in zip(o2, rotz(o1, f2 - f1)))
    eq = qdiff(st2["camera"]["orientation"], qmul(rz(f2 - f1), st1["camera"]["orientation"]))
    check("co-rotating planar body (angle = body21.phi): the camera is rigidly attached (offset and view turn with the body)",
          c["follow"].get("frame") == "co-rotating" and abs(f2 - f1) > 0.1 and eo < 1e-4 and eq < 1e-9
          and abs(st1["camera"]["distance"] - st2["camera"]["distance"]) < 1e-9, offsetErr=eo, orientationErr=eq, turn=f2 - f1)
    a = anim("animation_control", className=CLS, time=1.1)["camera"]
    anim("animation_control", className=CLS, time=2.5)
    b = anim("animation_control", className=CLS, time=1.1)["camera"]
    frame(className=CLS, time=0.2)
    b2 = anim("animation_state", className=CLS)["camera"]
    # float32 camera state: centres of tens of metres resolve to about 2e-6
    check("co-rotating: the view at a time does not depend on the path (seek detour, frame(time) round trip)",
          not differs(a["center"] + [a["distance"]], b["center"] + [b["distance"]], 1e-4) and qdiff(a["orientation"], b["orientation"]) < 1e-7
          and not differs(a["center"], b2["center"], 1e-4) and qdiff(a["orientation"], b2["orientation"]) < 1e-7, a=a, b=b, afterFrame=b2)
    anim("animation_camera", className=CLS, pan=[60, 25])  # a user move while co-rotating
    pa = anim("animation_state", className=CLS)
    xa, ya, fa = point_in_result(path, body, pa["time"])
    oa = [pa["camera"]["center"][0] - xa, pa["camera"]["center"][1] - ya, pa["camera"]["center"][2]]
    pb = anim("animation_control", className=CLS, time=2.0)
    xb, yb, fb = point_in_result(path, body, 2.0)
    ob = [pb["camera"]["center"][0] - xb, pb["camera"]["center"][1] - yb, pb["camera"]["center"][2]]
    ep = max(abs(u - v) for u, v in zip(ob, rotz(oa, fb - fa)))
    anim("animation_follow", className=CLS, variables=body[:2], keepOffset=True)  # translating
    anim("animation_camera", className=CLS, pan=[-40, 10])
    ta = anim("animation_state", className=CLS)
    xa, ya, _ = point_in_result(path, body, ta["time"])
    tb = anim("animation_control", className=CLS, time=0.9)
    xb, yb, _ = point_in_result(path, body, 0.9)
    et = max(abs((ta["camera"]["center"][0] - xa) - (tb["camera"]["center"][0] - xb)), abs((ta["camera"]["center"][1] - ya) - (tb["camera"]["center"][1] - yb)))
    check("a user pan while following is kept (co-rotating: it turns with the body; translating: a fixed offset)",
          ep < 1e-4 and et < 1e-4 and qdiff(ta["camera"]["orientation"], tb["camera"]["orientation"]) < 1e-9, coRotating=ep, translating=et)
    spoke = anim("animation_follow", className=CLS, object="port[20].spoke", rotate=True)
    s1, s2 = (anim("animation_control", className=CLS, time=t) for t in (0.6, 1.5))
    g1, g2 = (point_in_result(path, ["port[20].disk.phi"], t)[0] for t in (0.6, 1.5))
    es = qdiff(s2["camera"]["orientation"], qmul(rz(g2 - g1), s1["camera"]["orientation"]))
    check("co-rotating with an object's own rotation (rotate = true on a spinning spoke)",
          spoke["follow"].get("rotate") is True and abs(g2 - g1) > 0.1 and es < 1e-6, orientationErr=es, turn=g2 - g1)
    anim("animation_follow", className=CLS, variables=body[:2], angle="body21.phi")
    pv = anim("animation_preview", className=CLS, variables={"R": 1.62})
    q1, q2 = (anim("animation_control", className=CLS, time=t) for t in (0.5, 1.8))
    h1, h2 = (point_in_result(pv["result"], ["body21.phi"], t)[0] for t in (0.5, 1.8))
    ec = qdiff(q2["camera"]["orientation"], qmul(rz(h2 - h1), q1["camera"]["orientation"]))
    check("co-rotating continues through a compact preview (the angle variable is kept)",
          q2["follow"].get("active") is True and ec < 2e-6, orientationErr=ec, follow=q2["follow"])
    anim("animation_case", className=CLS, case="baseline")
    e1 = anim_err("animation_follow", className=CLS, variables=body[:2], rotate=True)
    e2 = anim_err("animation_follow", className=CLS, variables=body[:2], angle="noSuchAngle")
    e3 = anim_err("animation_follow", className=CLS, variables=body[:2], angle="body21.phi", axis=[0, 0, 0])
    st = anim("animation_state", className=CLS)
    e4 = anim_err("animation_follow", className=CLS, variables=body[:2], angle="")
    e5 = anim_err("animation_follow", className=CLS, variables=body[:2], angle=45)
    e6 = anim_err("animation_follow", className=CLS, variables=body[:2], axis=[0, 1, 0])
    st = anim("animation_state", className=CLS)
    check("co-rotating: invalid requests are errors and leave the current follow in force",
          all(e is not None for e in (e1, e2, e3, e4, e5, e6)) and st["follow"].get("angle") == "body21.phi",
          errors=[e1, e2, e3, e4, e5, e6])
    # Neon camera review H1: an untouched camera is never recaptured, so seeks return the identical camera, and a zoom
    # (distance only) neither moves nor turns the view.
    anim("animation_follow", className=CLS, variables=body[:2], angle="body21.phi", offset=[1.5, -0.8, 0])
    ref = anim("animation_control", className=CLS, time=0.7)["camera"]
    for k in range(200):
        anim("animation_control", className=CLS, time=0.05 + 0.0123*k)
    back = anim("animation_control", className=CLS, time=0.7)["camera"]
    z = anim("animation_camera", className=CLS, zoom=2)["camera"]
    check("co-rotating: 200 seeks return the bit-identical camera; a zoom changes only the distance (no recapture)",
          back["center"] == ref["center"] and back["orientation"] == ref["orientation"]
          and z["center"] == ref["center"] and z["orientation"] == ref["orientation"] and abs(z["distance"] - ref["distance"]/2) < 1e-6*ref["distance"],
          ref=ref, back=back, zoomed=z)
    anim("animation_camera", className=CLS, zoom=0.5)
    # Neon H2: the reported follow.offset is the current world offset (it turns with the body and includes a pan).
    def reported_offset_error(state):
        x, y, _ = point_in_result(path, body, state["time"])
        actual = [state["camera"]["center"][0] - x, state["camera"]["center"][1] - y, state["camera"]["center"][2]]
        return max(abs(a - b) for a, b in zip(actual, state["follow"]["offset"]))
    o_turned = reported_offset_error(anim("animation_control", className=CLS, time=1.9))
    o_panned = reported_offset_error(anim("animation_camera", className=CLS, pan=[80, -40]))
    check("follow.offset reports the current world offset (after the body turns, and in the reply to a pan)",
          o_turned < 1e-4 and o_panned < 1e-4, turned=o_turned, panned=o_panned)
    anim("animation_follow", className=CLS, stop=True)

    # --- structural parameter (panel's generic rebuild) -------------------------------------------------------------------
    import param_panel as panel
    panel.URL, panel.BRIDGE = f"http://127.0.0.1:{OMEDIT}/mcp", f"http://127.0.0.1:{ANIM}/mcp"
    om("simulate", className="StructuralBalls")
    anim("animation_open", className="StructuralBalls")
    found = panel.structural_parameters("StructuralBalls", panel.top_level("StructuralBalls", True))
    anim("animation_control", className="StructuralBalls", time=1.1, play=False)
    anim("animation_follow", className="StructuralBalls", variables=["com[1]", "com[2]"])
    anim("animation_camera", className="StructuralBalls", pan=[60, -30])  # a user pan must survive the rebuild (Neon H2)
    st0 = anim("animation_state", className="StructuralBalls")
    cam0 = st0["camera"]
    com0 = point_in_result(st0["path"], ["com[1]", "com[2]"], 1.1)
    pan0 = [cam0["center"][0] - com0[0], cam0["center"][1] - com0[1]]
    src0 = om("getSourceCode", className="StructuralBalls")
    refused = []
    for bad in (0, 5, 2.5, float("nan")):
        try:
            panel.rebuild("StructuralBalls", "n", bad, {})
            refused.append(False)
        except ValueError:
            refused.append(True)
    st_b = anim("animation_state", className="StructuralBalls")
    check("structural rebuild: out-of-range, non-integer and NaN values are refused; model source and animation unchanged",
          all(refused) and om("getSourceCode", className="StructuralBalls") == src0 and st_b["loaded"], refused=refused)
    anim("animation_visibility", className="StructuralBalls", hide=["ball[1]"])
    t = time.perf_counter()
    panel.rebuild("StructuralBalls", "n", 3, {"speed": 1.5})
    METRICS["structural_rebuild_s"] = round(time.perf_counter() - t, 2)
    st = anim("animation_state", className="StructuralBalls")
    sp = json.loads(om("getSimulationResultVariables", className="StructuralBalls", filter="^speed$"))["speed"]["value"]
    check("structural rebuild: n detected, rebuilt to 3 balls; time, camera orientation/zoom, follow and overrides restored",
          "n" in found and "speed" not in found and st["objects"] == 3 and abs(st["time"] - 1.1) < 1e-9
          and st["follow"]["mode"] == "variables" and abs(float(sp) - 1.5) < 1e-12
          and not differs(st["camera"]["orientation"] + [st["camera"]["distance"]], cam0["orientation"] + [cam0["distance"]], 1e-6),
          found=found, objects=st.get("objects"), time=st.get("time"), follow=st.get("follow"), speed=sp)
    check("structural rebuild restores hidden objects", st["hiddenObjects"] == ["ball[1]"], hidden=st["hiddenObjects"])
    com1 = point_in_result(st["path"], ["com[1]", "com[2]"], st["time"])
    ek = max(abs(st["camera"]["center"][0] - com1[0] - pan0[0]), abs(st["camera"]["center"][1] - com1[1] - pan0[1]))
    check("structural rebuild keeps a user pan while following (offset from the target unchanged)", ek < 1e-4 and abs(pan0[0]) + abs(pan0[1]) > 0.01,
          err=ek, pan=pan0)
    anim("animation_close", className="StructuralBalls")

    # --- HTTP framing (Neon review #7) ----------------------------------------------------------------------------------
    import socket

    def raw(data, read=True):
        with socket.create_connection(("127.0.0.1", BRIDGE), timeout=10) as k:
            k.sendall(data)
            if not read:
                return b""
            out = b""
            while chunk := k.recv(65536):
                out += chunk
            return out
    for _ in range(3):  # aborted partial requests must not poison later ones
        raw(b"POST /api HTTP/1.1\r\nContent-Length: 500\r\n\r\n{\"op\":", read=False)
    ok_after = all(b"200 OK" in raw(b"GET /status HTTP/1.1\r\n\r\n") for _ in range(5))
    neg = raw(b"POST /api HTTP/1.1\r\nContent-Length: -5\r\n\r\n")
    big = raw(b"POST /api HTTP/1.1\r\nX: " + b"a" * 20000 + b"\r\n\r\n")
    chunked = raw(b"POST /api HTTP/1.1\r\nTransfer-Encoding: chunked\r\n\r\n")
    check("HTTP framing: aborted requests do not poison later ones; bad Content-Length, huge header and chunked are rejected",
          ok_after and b" 400 " in neg and b" 431 " in big and b" 400 " in chunked,
          neg=neg[:40].decode(errors="replace"), big=big[:40].decode(errors="replace"), chunked=chunked[:40].decode(errors="replace"))

    # --- concurrency ---------------------------------------------------------------------------------------------------
    errors, counts = [], {"bridge": 0, "omedit": 0, "resim": 0}
    stop = threading.Event()

    def hammer_bridge():
        i = 0
        while not stop.is_set():
            try:
                op = i % 5
                w = {"window": anim_path}
                if op == 0:
                    br("state", **w)
                elif op == 1:
                    assert br("frame", **w, maxWidth=320)["ok"]
                elif op == 2:
                    br("control", **w, time=(i % 30) / 10)
                elif op == 3:
                    br("camera", **w, orbit=[1, 0])
                else:
                    br("visibility", **w, hide=["marker"]) if i % 2 else br("visibility", **w, show=["marker"])
                counts["bridge"] += 1
            except Exception as ex:  # noqa: BLE001
                errors.append(f"bridge: {ex}")
            i += 1

    def hammer_omedit():
        while not stop.is_set():
            try:
                om("getSimulationResultVariables", className=CLS, filter="^R$")
                counts["omedit"] += 1
            except Exception as ex:  # noqa: BLE001
                errors.append(f"omedit: {ex}")

    anim_path = anim("animation_state", className=CLS)["path"]
    anim("animation_visibility", className=CLS, show=["marker"])
    ths = [threading.Thread(target=hammer_bridge), threading.Thread(target=hammer_bridge), threading.Thread(target=hammer_omedit)]
    for th in ths:
        th.start()
    gens = []
    for i in range(6):
        try:
            r = anim("animation_resimulate", className=CLS, variables={"R": 1.5 + 0.02 * i})
            gens.append(r["animation"]["generation"])
            counts["resim"] += 1
        except Exception as ex:  # noqa: BLE001
            errors.append(f"resimulate: {ex}")
    stop.set()
    for th in ths:
        th.join()
    br("visibility", window=anim_path, show=["marker"])
    alive = br("status")["ok"]
    final = anim("animation_state", className=CLS)
    check("concurrency: 6 resimulates while 2 bridge clients and 1 OMEdit MCP client hammer; no errors, OMEdit alive",
          not errors and alive and counts["resim"] == 6 and gens == sorted(gens) and len(set(gens)) == 6,
          errors=errors[:5], counts=counts, generations=gens)
    check("concurrency: final state consistent (5 hidden rings kept, parameter matches)", len(final["hiddenObjects"]) == 5 and final["consistent"]
          and abs(float(json.loads(om("getSimulationResultVariables", className=CLS, filter="^R$"))["R"]["value"]) - 1.6) < 1e-12,
          hidden=final["hiddenObjects"])
    METRICS["concurrency_counts"] = counts


def fail_closed():
    """A byte-different executable must disable every pinned op."""
    src = OM / "bin" / "OMEdit.exe"
    tam = src.with_name("OMEdit-qualtamper.exe")
    shutil.copy(src, tam)
    with open(tam, "ab") as f:
        f.write(b"\0")  # PE overlay byte: runs identically, hash differs
    try:
        launch("OMEdit-qualtamper.exe")
        ok = wait(lambda: br("status")["ok"], timeout=120)
        st = br("status")
        e = br("state")
        check("fail closed: mismatched executable disables all pinned ops", ok and st["pinnedBuild"] is False and not e["ok"]
              and "unsupported" in e["error"], status=st, state=e)
    finally:
        stop_started()
        wait(lambda: not tam.exists() or tam.unlink() is None, timeout=30, step=0.5)


def smooth_smoke():
    """The same bridge on OMEdit-smooth.exe (96-sided pipes): open, frames, resimulate with restore."""
    launch("OMEdit-smooth.exe")
    try:
        if not wait(lambda: CLS in om("getClassNames"), timeout=240):
            return check("-Smooth: OMEdit came up", False)
        st = anim("animation_status")
        om("simulate", className=CLS)
        s = anim("animation_open", className=CLS)
        anim("animation_layout", className=CLS, mainWindow=[1400, 900], lower=True)
        a = [h(frame(className=CLS, time=0.7)[0]) for _ in range(2)]
        anim("animation_control", className=CLS, time=1.0, play=False)
        r = anim("animation_resimulate", className=CLS, variables={"R": 1.55})
        check("-Smooth: allow-listed, opens, deterministic frames, resimulate keeps the view",
              st["exe"] == "OMEdit-smooth.exe" and st["pinnedBuild"] and s["loaded"] and a[0] == a[1]
              and abs(r["animation"]["time"] - 1.0) < 1e-9 and not r["animation"]["playing"], exe=st["exe"], frames=a)
    finally:
        stop_started()


def fresh_open():
    """Opening a headless result in an OMEdit that has not simulated yet (Welcome perspective) shows real frames."""
    from native_toolchain import environment
    d = OUT / "fresh"
    d.mkdir(exist_ok=True)
    (d / "b.mos").write_text(f'loadFile("{(HERE / "fixtures" / "StructuralBalls.mo").as_posix()}");\n'
                             'setCommandLineOptions("-d=visxml");buildModel(StructuralBalls);getErrorString();\n')
    subprocess.run([str(OM / "bin" / "omc.exe"), "b.mos"], cwd=d, env=environment(), capture_output=True, timeout=600)
    subprocess.run([str(d / "StructuralBalls.exe")], cwd=d, env=environment(), capture_output=True, timeout=120)
    path = str(d / "StructuralBalls_res.mat")
    check("status reports ready once OMEdit's main window is shown", wait(lambda: br("status").get("ready"), timeout=120))
    s = br("open", path=path)
    br("layout", window=path, mainWindow=[1400, 900], maximize=True, lower=True)
    f = br("frame", window=path, time=1.0)
    png = base64.b64decode(f.get("png", ""))
    check("fresh OMEdit (no simulate yet): open switches to Plotting and frames are real images",
          s.get("ok") and f.get("ok") and len(png) > 2000 and f["frameSize"][0] > 600, frameSize=f.get("frameSize"), error=f.get("error"))
    # a second result opens as the current tab; the first becomes a background tab
    other = d / "Second_res.mat"
    shutil.copy(d / "StructuralBalls_res.mat", other)
    shutil.copy(d / "StructuralBalls_visual.xml", d / "Second_visual.xml")
    br("open", path=str(other))
    bg = br("frame", window=path)
    br("layout", window=path, lower=True)
    fg = br("frame", window=path)
    check("frame of a background tab is an error (not a squashed image); after layout it is a real frame",
          not bg.get("ok") and "background tab" in bg.get("error", "") and fg.get("ok") and fg["frameSize"][0] > 600,
          background=bg.get("error"), after=fg.get("frameSize"))
    br("close", window=str(other))
    br("close", window=path)


def main():
    OUT.mkdir(exist_ok=True)
    setup_profile()
    stop_anim_server()
    launch()
    try:
        if not wait(lambda: CLS in om("getClassNames"), timeout=240):
            sys.exit("OMEdit did not come up")
        fresh_open()
        suite()
    except Exception as ex:  # noqa: BLE001
        check("suite ran to completion", False, error=repr(ex))
    finally:
        if "--keep" not in sys.argv:
            stop_started()
            stop_anim_server()
    if "--keep" not in sys.argv:
        stop_anim_server()
        fail_closed()
        stop_anim_server()
        smooth_smoke()
        stop_anim_server()
    passed = sum(c["pass"] for c in CHECKS)
    report = {"passed": passed, "total": len(CHECKS), "metrics": METRICS, "checks": CHECKS, "when": time.strftime("%Y-%m-%d %H:%M:%S")}
    (OUT / "report.json").write_text(json.dumps(report, indent=1))
    md = [f"# Bridge qualification {report['when']}: {passed}/{len(CHECKS)} passed", "", "| Check | Result |", "|---|---|"]
    md += [f"| {c['check']} | {'pass' if c['pass'] else 'FAIL'} |" for c in CHECKS]
    md += ["", "## Metrics", "", "```json", json.dumps(METRICS, indent=1), "```"]
    (OUT / "report.md").write_text("\n".join(md), encoding="utf-8")
    print(f"\n{passed}/{len(CHECKS)} checks passed")
    sys.exit(0 if passed == len(CHECKS) else 1)


if __name__ == "__main__":
    main()
