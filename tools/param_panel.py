"""Parameter panel for a model simulated in OMEdit, with the animation kept in view.

Built from the model's own Modelica declarations, with no per-model code:

    parameter Real thetaDeg(min = 35, max = 80, unit = "deg") = 60 "Ramp angle";

- **Sliders.** Every top-level Real parameter that OMEdit can re-simulate gets a slider (when min and max are declared) or a
  number field. Calculated (final or derived) parameters are not offered.
- **Modes** (the animation keeps its time, play state, camera and hidden objects in every mode):
  - **Live:** releasing a slider re-simulates exactly with OMEdit's own `resimulate`.
  - **Preview:** while dragging, each value is a genuine headless simulation shown in place, labelled PREVIEW (OMEdit's
    Variable Browser stays at the baseline); releasing applies the value exactly.
  - **Cached:** pressing a slider precomputes N genuine cases over its range; dragging shows the nearest one (for heavy
    models).
- **Structural parameters.** A top-level `parameter Integer|Real name(min = …, max = …) = <literal>` that OMEdit cannot
  re-simulate (e.g. an array size) gets its own control and an explicit "Rebuild" button. Rebuilding edits that literal in
  OMEdit's copy of the model (save it in OMEdit to keep it), recompiles, and restores time, play state, camera, follow and
  the applied parameter values.
- **Camera.** Reference frame: Stationary, Translating or Co-rotating with a target, a planar body (co-rotating by its
  angle), a scene object (by its own rotation) or a point such as `com[1..2]` (translating only). Orbit, pan and zoom
  made while following are kept; a Zoom slider.

Needs OMEdit started with the animation bridge (`tools/omedit-bridge/launch-omedit-1.28-dev.ps1 -Bridge`). Without it,
the panel falls back to plain OMEdit `resimulate`.

Usage: python tools/param_panel.py [ModelName] [--port 3001] [--preview]
  (default: the model active in OMEdit; simulate it once first)
"""
import argparse
import json
import math
import re
import time
import tkinter as tk
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tkinter import ttk
from urllib.request import Request, urlopen
from xml.etree import ElementTree

URL = "http://127.0.0.1:3001/mcp"     # OMEdit MCP (P)
BRIDGE = "http://127.0.0.1:3031/mcp"  # sollab-animation MCP (P + 30)


def call(tool, _url=None, **arguments):
    payload = dict(jsonrpc="2.0", id=1, method="tools/call", params=dict(name=tool, arguments=arguments))
    request = Request(_url or URL, json.dumps(payload).encode(),
                      {"Content-Type": "application/json", "Accept": "application/json, text/event-stream"})
    with urlopen(request, timeout=300) as response:
        reply = json.load(response)
    if "error" in reply:
        raise RuntimeError(reply["error"]["message"])
    result = reply["result"]
    text = " ".join(part.get("text", "") for part in result["content"] if part.get("type") == "text")
    if result.get("isError") or text.startswith("Error:"):
        raise RuntimeError(text)
    return text


def top_level(model, editable):
    """Top-level result variables; editable=True keeps only those OMEdit can re-simulate (each entry's own 'editable'
    flag: OMEdit's onlyEditable argument is not applied by its MCP server)."""
    values = json.loads(call("getSimulationResultVariables", className=model, filter=r"^[^.]*$", onlyEditable=editable))
    return {name: info for name, info in values.items() if "." not in name and (not editable or info.get("editable"))}


def declarations(model):
    """Description, min, max and unit of the top-level Real parameters, from the compiled <model>_init.xml."""
    result = Path(call("getSimulationResultPath", className=model).strip().strip('"'))
    init = result.with_name(result.name.replace("_res.mat", "_init.xml"))
    declared = {}
    for variable in ElementTree.parse(init).getroot().iter("ScalarVariable"):
        real = variable.find("Real")
        name = variable.get("name", "")
        if (real is None or "." in name or variable.get("variability") != "parameter"
                or variable.get("isValueChangeable") == "false"):  # calculated (final/derived) parameters
            continue
        bounds = [float(real.get(key)) if real.get(key) is not None else None for key in ("min", "max")]
        declared[name] = dict(description=variable.get("description", ""), unit=real.get("unit", ""),
                              low=bounds[0], high=bounds[1])
    return declared


def step(low, high):
    return 10 ** math.floor(math.log10((high - low) / 200))


NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
STRUCTURAL = re.compile(r"(?m)^(\s*parameter\s+(Integer|Real)\s+(\w+)\s*\(([^()]*)\)\s*=\s*)(" + NUMBER + r")(?=\s*(?:\"|;|annotation\b))")


def _blank_comments(source):
    """The source with comments replaced by spaces (same length, so match offsets stay valid in the original)."""
    return re.sub(r"/\*.*?\*/|//[^\n]*", lambda m: re.sub(r"[^\n]", " ", m[0]), source, flags=re.S)


def _bounds(mods):
    low = re.search(r"\bmin\s*=\s*(" + NUMBER + r")\s*(?:,|$)", mods)
    high = re.search(r"\bmax\s*=\s*(" + NUMBER + r")\s*(?:,|$)", mods)
    if not (low and high) or re.search(r"\bfixed\s*=\s*false\b", mods):
        return None
    lo, hi = float(low[1]), float(high[1])
    return (lo, hi) if math.isfinite(lo) and math.isfinite(hi) and hi > lo else None


def _structural_matches(source):
    """(match, kind, name, low, high) for each top-level literal Integer/Real parameter with valid min < max."""
    out = []
    for m in STRUCTURAL.finditer(_blank_comments(source)):
        b = _bounds(m[4])
        if b:
            out.append((m, m[2], m[3]) + b)
    return out


def structural_parameters(model, editable):
    """Top-level literal Integer/Real parameters with declared min < max that OMEdit cannot re-simulate."""
    return {name: dict(kind=kind, low=low, high=high, value=float(m[5]))
            for m, kind, name, low, high in _structural_matches(call("getSourceCode", className=model)) if name not in editable}


def set_enabled(widget, on):
    """Enable or disable a tk or ttk widget; ttk state flags keep a read-only combobox read-only."""
    if isinstance(widget, ttk.Widget):
        widget.state(["!disabled"] if on else ["disabled"])
    else:
        widget.config(state="normal" if on else "disabled")


def _restore_view(model, state, new_stop):
    """Best-effort: camera, time and play state, hidden objects and follow as they were before a rebuild."""
    camera = state["camera"]
    call("animation_camera", _url=BRIDGE, className=model, set={k: camera[k] for k in ("center", "orientation", "distance")})
    t = min(state["time"], new_stop)
    play = state["playing"] and (t < new_stop or state["repeat"])
    call("animation_control", _url=BRIDGE, className=model, time=t, speed=state["speed"], repeat=state["repeat"])
    for pattern in state.get("hiddenPatterns", []):
        try:  # an object may not exist in the new structure
            call("animation_visibility", _url=BRIDGE, className=model, hide=[pattern])
        except RuntimeError:
            pass
    follow = state.get("follow", {})
    if follow.get("mode") in ("object", "variables"):
        target = {"object": follow["object"]} if follow["mode"] == "object" else {"variables": follow["variables"]}
        target.update({k: follow[k] for k in ("rotate", "angle", "axis") if k in follow})
        try:
            call("animation_follow", _url=BRIDGE, className=model, offset=follow.get("offset", [0, 0, 0]), **target)
        except RuntimeError:
            pass  # the followed object may not exist in the new structure
    call("animation_control", _url=BRIDGE, className=model, play=play)


def rebuild(model, name, value, overrides):
    """Set the literal of a structural parameter in OMEdit's copy of the model, recompile, and restore the view.
    Validated first; on any failure the model source and the previous animation are restored before the error is raised."""
    source = call("getSourceCode", className=model)
    found = [x for x in _structural_matches(source) if x[2] == name]
    if len(found) != 1:
        raise ValueError(f"{name} needs exactly one literal declaration with min < max")
    match, kind, _, low, high = found[0]
    value = float(value)
    if not math.isfinite(value) or not low <= value <= high or (kind == "Integer" and value != round(value)):
        raise ValueError(f"{name} = {value:g} is outside its declared range [{low:g}, {high:g}]"
                         + (" or not an integer" if kind == "Integer" else ""))
    text = str(int(round(value))) if kind == "Integer" else repr(value)
    try:
        state = json.loads(call("animation_state", _url=BRIDGE, className=model))
    except (OSError, RuntimeError):
        state = {}
    loaded = bool(state.get("loaded"))
    call("setSourceCode", className=model, code=source[:match.start(5)] + text + source[match.end(5):])
    try:
        if loaded:
            call("animation_close", _url=BRIDGE, className=model)
        call("simulate", className=model)
    except Exception:
        call("setSourceCode", className=model, code=source)  # roll back the model source
        if loaded:  # and show the previous result again (best effort: the failed build did not replace it)
            try:
                old = json.loads(call("animation_open", _url=BRIDGE, className=model))
                _restore_view(model, state, old["stopTime"])
            except (OSError, RuntimeError, ValueError, KeyError):
                pass
        raise
    current = top_level(model, True)
    changed = {k: v for k, v in overrides.items() if k in current and float(current[k]["value"]) != v}
    if not loaded:
        if changed:
            call("resimulate", className=model, variables=changed)
        return top_level(model, True)
    new = json.loads(call("animation_open", _url=BRIDGE, className=model))
    try:
        if changed:
            call("animation_resimulate", _url=BRIDGE, className=model, variables=changed)
    finally:
        _restore_view(model, state, new["stopTime"])  # also when re-applying the overrides failed
    return top_level(model, True)


def follow_choices(model):
    """{label: (translating args, co-rotating args or None)} for animation_follow:
    - body: planar bodies in the result (X.r[1], X.r[2] and X.phi): the point, co-rotating by the angle X.phi
      (also bodies drawn with symmetric shapes, or not drawn at all);
    - object: scene objects (each object id and its top-level component), co-rotating with the object's own rotation;
    - point: top-level time-varying arrays of exactly 2 or 3 elements (e.g. com[1..2]); translating only."""
    choices = {}
    try:
        names = set(json.loads(call("getSimulationResultVariables", className=model, filter=r"^.+\.(r\[[12]\]|phi)$")))
        for n in sorted(names):
            if n.endswith(".phi") and f"{n[:-4]}.r[1]" in names and f"{n[:-4]}.r[2]" in names:
                body = n[:-4]
                point = dict(variables=[f"{body}.r[1]", f"{body}.r[2]"])
                choices[f"body: {body}"] = (point, dict(point, angle=f"{body}.phi"))
    except (OSError, RuntimeError, ValueError):
        pass
    try:
        ids = json.loads(call("animation_visibility", _url=BRIDGE, className=model, list=True)).get("objectIds", [])
        for obj in sorted({re.split(r"[.\[]", i, 1)[0] for i in ids} | set(ids)):
            choices[f"object: {obj}"] = (dict(object=obj), dict(object=obj, rotate=True))
    except (OSError, RuntimeError, ValueError):
        pass
    try:
        parameters = set(top_level(model, False)) - set(_time_varying(model))
        arrays = {}
        for n in json.loads(call("getSimulationResultVariables", className=model, filter=r"^[^.]+\[[0-9]+\]$")):
            base, idx = n.rsplit("[", 1)
            arrays.setdefault(base, set()).add(int(idx.rstrip("]")))
        for base, idx in sorted(arrays.items()):
            if idx in ({1, 2}, {1, 2, 3}) and f"{base}[1]" not in parameters:
                choices[f"point: {base}"] = (dict(variables=[f"{base}[{i}]" for i in sorted(idx)]), None)
    except (OSError, RuntimeError, ValueError):
        pass
    return choices


def _time_varying(model):
    """Top-level variables that are not parameters (from the compiled <model>_init.xml)."""
    result = Path(call("getSimulationResultPath", className=model).strip().strip('"'))
    init = result.with_name(result.name.replace("_res.mat", "_init.xml"))
    return {v.get("name") for v in ElementTree.parse(init).getroot().iter("ScalarVariable")
            if v.get("variability") not in ("parameter", "constant")}


def main():
    global URL, BRIDGE
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("model", nargs="?")
    parser.add_argument("--port", type=int, default=3001, help="OMEdit's MCP port (the animation server is port + 30)")
    parser.add_argument("--preview", action="store_true", help="start in Preview mode")
    options = parser.parse_args()
    URL, BRIDGE = f"http://127.0.0.1:{options.port}/mcp", f"http://127.0.0.1:{options.port + 30}/mcp"
    model = options.model or call("activeModel").strip()
    root = tk.Tk()
    root.title(f"{model} · parameters")
    frame = ttk.Frame(root, padding=12)
    frame.grid(sticky="nsew")
    worker = ThreadPoolExecutor(max_workers=1)
    status = tk.StringVar(value="Reading the model's parameters…")
    initial_mode = "preview" if options.preview else "live"
    mode = tk.StringVar(value=initial_mode)
    density = tk.IntVar(value=33)        # cached solutions per slider
    camera = tk.StringVar(value="")
    controls, applied, bounds = {}, {}, {}
    locked = []                          # widgets disabled while a structural rebuild runs
    rebuilding = False
    cache = dict(key=None, ready=False, building=False, values=[])
    shown = dict(index=None, want=None, busy=False)
    preview = dict(want=None, shown=None, busy=False)

    def submit(action, done):
        """Run an MCP call on the single worker without blocking the GUI; done(result or exception)."""
        pending = worker.submit(action)

        def poll():
            if not pending.done():
                root.after(15, poll)
                return
            try:
                done(pending.result())
            except Exception as error:  # noqa: BLE001
                done(error)
        poll()

    def cache_key(name):
        return (name, density.get(), tuple(sorted(applied.items())))

    def ensure_cache(name):
        """Precompute the slider's grid for the current baseline (all other parameters as applied)."""
        if name not in bounds or (cache["key"] == cache_key(name) and (cache["ready"] or cache["building"])):
            return
        key, (low, high) = cache_key(name), bounds[name]
        n = max(2, density.get())
        values = [low + (high - low) * i / (n - 1) for i in range(n)]
        cache.update(key=key, ready=False, building=True, values=values)
        shown.update(index=None, want=None)
        status.set(f"Building {n} cached solutions for {name} ({low:g} to {high:g}) at the current baseline…")
        started = time.perf_counter()
        cases = [dict(name=f"{name}_{i:03d}", variables={name: v}) for i, v in enumerate(values)]

        def done(result):
            if cache["key"] != key:
                return
            cache["building"] = False
            if isinstance(result, Exception):
                status.set(f"Cache not built: {result}")
                cache["key"] = None
                return
            cache["ready"] = True
            status.set(f"Cached: {n} solutions for {name} in {time.perf_counter() - started:.1f} s. Drag the {name} slider.")
            if mode.get() == "cached" and controls[name].get() != applied[name]:
                on_drag(name)  # the slider was moved while building
        submit(lambda: call("animation_cases", _url=BRIDGE, className=model, cases=cases), done)

    def show(index_or_baseline):
        shown["want"] = index_or_baseline
        if shown["busy"] or shown["want"] == shown["index"]:
            return
        target = shown["want"]
        shown["busy"] = True
        name = cache["key"][0] if cache["key"] else ""
        case = "baseline" if target == "baseline" else f"{name}_{target:03d}"
        started = time.perf_counter()

        def done(result):
            shown["busy"] = False
            if isinstance(result, Exception):
                status.set(f"Switch failed: {result}")
                return
            shown["index"] = target
            if target == "baseline":
                preview["shown"] = None
            took = (time.perf_counter() - started) * 1000
            if target == "baseline":
                status.set(f"Showing OMEdit's baseline result ({took:.0f} ms).")
            else:
                status.set(f"CACHED CASE {name} = {cache['values'][target]:.4g} (nearest of {len(cache['values'])}; "
                           f"switch {took:.0f} ms). OMEdit's Variable Browser and plots still show the baseline "
                           f"{name} = {applied[name]:.4g}. Apply makes the slider value exact.")
            if shown["want"] != shown["index"]:
                show(shown["want"])
        submit(lambda: call("animation_case", _url=BRIDGE, className=model, case=case), done)

    def send_preview():
        if mode.get() != "preview" or preview["busy"] or preview["want"] is None or preview["want"] == preview["shown"]:
            return
        target = preview["want"]
        p, v = target
        if v == applied[p]:
            preview["shown"] = target
            show("baseline")
            return
        preview["busy"] = True
        started = time.perf_counter()

        def done(result):
            preview["busy"] = False
            if isinstance(result, Exception):
                status.set(f"Preview failed: {result}")
                return
            preview["shown"] = target
            shown["index"] = "preview"
            t = json.loads(result).get("timings", {})
            status.set(f"PREVIEW {p} = {v:.4g} (exact; Variable Browser: baseline {p} = {applied[p]:.4g}) | "
                       f"sim {t.get('simulate_s', 0) * 1000:.0f} ms, reload {t.get('reload_s', 0) * 1000:.0f} ms, "
                       f"server {t.get('total_s', 0) * 1000:.0f} ms, total {(time.perf_counter() - started) * 1000:.0f} ms")
            if mode.get() == "preview" and preview["want"] is not None and preview["want"] != preview["shown"]:
                send_preview()  # latest value wins
        submit(lambda: call("animation_preview", _url=BRIDGE, className=model, variables={p: v}), done)

    def on_drag(name):
        if rebuilding:
            return
        if mode.get() == "preview":
            preview["want"] = (name, controls[name].get())
            send_preview()
            return
        if mode.get() != "cached" or not cache["ready"] or cache["key"] != cache_key(name):
            return
        values, x = cache["values"], controls[name].get()
        if x == applied[name]:  # resting on the baseline value: show OMEdit's exact result
            show("baseline")
            return
        show(min(range(len(values)), key=lambda i: abs(values[i] - x)))

    def on_press(name):
        if rebuilding:  # no animation window during a structural rebuild; disabled tk.Scale still fires bindings
            return
        if mode.get() == "cached":
            ensure_cache(name)

    def on_release(_name):
        if rebuilding:
            return
        if mode.get() == "preview":
            preview["want"] = None
            apply()
        elif mode.get() == "live":
            apply()

    def on_mode():
        if rebuilding:
            return
        if mode.get() == "live":  # back to the exact baseline: OMEdit, sliders and animation agree again
            preview["want"] = None
            for n, var in controls.items():
                var.set(applied[n])
            if shown["index"] not in (None, "baseline") or preview["shown"] is not None:
                show("baseline")
            status.set("Live: each slider release re-simulates exactly.")
        elif mode.get() == "preview":
            status.set("Preview: drag any slider for exact headless previews; release applies the value to OMEdit.")
        else:
            preview["want"] = None
            status.set("Cached: press a slider to build its solutions at the current baseline, then drag.")

    targets = {}
    followed = {"choice": None}  # target of the frame last applied, so switching frames on it keeps the framing
    frame_kind = tk.StringVar(value="stationary")
    zoom_level = tk.DoubleVar(value=0)
    applied_zoom = 0.0
    zoom_busy = False

    def update_zoom(_value=None):
        nonlocal zoom_busy
        level = zoom_level.get()
        if rebuilding or zoom_busy or level == applied_zoom:  # no animation window during a structural rebuild
            return
        zoom_busy = True
        factor = 2 ** (level - applied_zoom)

        def done(result):
            nonlocal applied_zoom, zoom_busy
            zoom_busy = False
            if isinstance(result, Exception):
                status.set(f"Camera zoom failed: {result}")
                return
            applied_zoom = level
            update_zoom()

        submit(lambda: call("animation_camera", _url=BRIDGE, className=model, zoom=factor), done)

    def on_camera(_event=None):
        """Apply the reference frame: stationary, or translating / co-rotating with the chosen target (kept when the
        frame changes)."""
        if rebuilding:  # no animation window during a structural rebuild
            return
        kind, choice = frame_kind.get(), camera.get()
        if kind != "stationary" and choice not in targets:
            refresh_camera_choices()
        if kind == "stationary" or choice not in targets:
            args, label = dict(stop=True), "stationary" if kind == "stationary" else "stationary (choose a target)"
        else:
            translating, rotating = targets[choice]
            co_rotating = kind == "co-rotating" and bool(rotating)
            args = dict(rotating if co_rotating else translating)
            if followed.get("choice") == choice:  # same target, other frame: keep the current framing (pan)
                args["keepOffset"] = True
            label = f"{'co-rotating' if co_rotating else 'translating'} with {choice}"
            if kind == "co-rotating" and not rotating:
                label += " (a point has no rotation)"

        def done(result):
            if isinstance(result, Exception):
                status.set(f"Camera follow failed: {result}")
                return
            followed["choice"] = None if args.get("stop") else choice
            status.set(f"Camera: {label}")
        submit(lambda: call("animation_follow", _url=BRIDGE, className=model, **args), done)

    def refresh_camera_choices():
        targets.clear()
        targets.update(follow_choices(model))
        camera_box["values"] = list(targets)

    def run(action, done):
        set_enabled(apply_button, False)
        pending = worker.submit(action)

        def poll():
            if not pending.done():
                root.after(100, poll)
                return
            try:
                done(pending.result())
            except Exception as error:  # noqa: BLE001
                status.set(f"Stopped: {error}")
            finally:
                set_enabled(apply_button, True)
        poll()

    def build(found):
        nonlocal camera_box
        editable, fixed, declared, structural = found
        row = 0
        for name in sorted(n for n in editable if n in declared):  # parameters only, not start values
            meta = declared.get(name, {})
            unit = meta.get("unit") or editable[name].get("unit", "")
            label = meta.get("description") or name
            ttk.Label(frame, text=f"{label} ({name}{', ' + unit if unit else ''})").grid(row=row, column=0, sticky="w", padx=(0, 10))
            value = tk.DoubleVar(value=float(editable[name]["value"]))
            low, high = meta.get("low"), meta.get("high")
            if low is not None and high is not None and high > low and math.isfinite(low) and math.isfinite(high):
                scale = tk.Scale(frame, from_=low, to=high, resolution=step(low, high), variable=value,
                                 orient="horizontal", length=280)
                scale.grid(row=row, column=1, sticky="ew")
                scale.bind("<ButtonPress-1>", lambda _e, n=name: on_press(n))
                scale.bind("<ButtonRelease-1>", lambda _e, n=name: on_release(n))
                value.trace_add("write", lambda *_a, n=name: on_drag(n))
                bounds[name] = (low, high)
                locked.append(scale)
            else:
                entry = ttk.Entry(frame, textvariable=value, width=14)
                entry.grid(row=row, column=1, sticky="w")
                locked.append(entry)
            controls[name], applied[name] = value, value.get()
            row += 1
        for name, spec in sorted(structural.items()):  # changes the model's structure: explicit rebuild
            var = tk.DoubleVar(value=spec["value"])
            ttk.Label(frame, text=f"{name} (structural: needs a rebuild)").grid(row=row, column=0, sticky="w")
            cell = ttk.Frame(frame)
            cell.grid(row=row, column=1, sticky="ew")
            res = 1 if spec["kind"] == "Integer" else step(spec["low"], spec["high"])
            knob = tk.Scale(cell, from_=spec["low"], to=spec["high"], resolution=res, variable=var, orient="horizontal", length=200)
            knob.pack(side="left")
            button = ttk.Button(cell, text="Rebuild", command=lambda n=name, v=var: start_rebuild(n, v.get()))
            button.pack(side="left", padx=(6, 0))
            locked.extend([knob, button])
            row += 1
        for name in sorted((set(fixed) - set(editable) - set(structural)) & set(declared)):
            ttk.Label(frame, text=f"{name} = {fixed[name]['value']}  (needs rebuild: change it in OMEdit and Simulate)",
                      foreground="gray").grid(row=row, column=0, columnspan=2, sticky="w")
            row += 1
        modes = ttk.Frame(frame)
        modes.grid(row=row, column=0, columnspan=2, sticky="w", pady=(8, 0))
        ttk.Radiobutton(modes, text="Live: exact re-simulation on release", value="live", variable=mode, command=on_mode).pack(side="left")
        ttk.Radiobutton(modes, text="Preview: exact headless while dragging", value="preview", variable=mode, command=on_mode).pack(side="left", padx=(10, 0))
        ttk.Radiobutton(modes, text="Cached: precomputed cases while dragging", value="cached", variable=mode, command=on_mode).pack(side="left", padx=(10, 0))
        ttk.Label(modes, text="  cases per slider").pack(side="left")
        ttk.Spinbox(modes, from_=5, to=129, textvariable=density, width=5).pack(side="left")
        row += 1
        cam = ttk.Frame(frame)
        cam.grid(row=row, column=0, columnspan=2, sticky="w", pady=(6, 0))
        ttk.Label(cam, text="Frame").pack(side="left")
        for text, value in (("Stationary", "stationary"), ("Translating", "translating"), ("Co-rotating", "co-rotating")):
            radio = ttk.Radiobutton(cam, text=text, value=value, variable=frame_kind, command=on_camera)
            radio.pack(side="left", padx=(6, 0))
            locked.append(radio)
        ttk.Label(cam, text="  with").pack(side="left")
        camera_box = ttk.Combobox(cam, textvariable=camera, values=[], state="readonly", width=30,
                                  postcommand=refresh_camera_choices)
        camera_box.pack(side="left", padx=(6, 0))
        locked.append(camera_box)
        camera_box.bind("<<ComboboxSelected>>", lambda _e: (frame_kind.get() != "stationary" or frame_kind.set("translating"), on_camera()))
        ttk.Label(cam, text="Zoom").pack(side="left", padx=(12, 4))
        zoom_scale = ttk.Scale(cam, from_=-2, to=2, variable=zoom_level, command=update_zoom,
                               orient="horizontal", length=160)
        zoom_scale.pack(side="left")
        locked.append(zoom_scale)
        row += 1
        apply_button.grid(row=row, column=0, columnspan=2, sticky="ew", pady=(10, 4))
        ttk.Label(frame, textvariable=status, wraplength=480).grid(row=row + 1, column=0, columnspan=2, sticky="w")
        if initial_mode == "preview":
            on_mode()
        else:
            status.set("Adjust, then Apply. Parameters without declared min/max get a number field.")

    camera_box = None

    def start_rebuild(name, value):
        nonlocal rebuilding
        if rebuilding or apply_button.instate(["disabled"]):
            return
        rebuilding = True
        preview["want"] = None
        for widget in (*locked, apply_button):
            set_enabled(widget, False)
        status.set(f"Rebuilding with {name} = {value:g} and restoring the animation…")

        def done(result):
            nonlocal rebuilding
            try:
                if isinstance(result, Exception):
                    status.set(f"Rebuild failed: {result}")
                    return
                shown.update(index="baseline", want="baseline")
                preview.update(want=None, shown=None)
                cache.update(key=None, ready=False, building=False)
                for key, knob in controls.items():
                    if key in result:
                        applied[key] = float(result[key]["value"])
                        knob.set(applied[key])
                status.set(f"Rebuilt with {name} = {value:g}; time, play state, camera and follow restored. "
                           f"OMEdit's copy of the model changed: save it there to keep it.")
            finally:
                rebuilding = False
                for widget in (*locked, apply_button):
                    set_enabled(widget, True)
        overrides = dict(applied)
        submit(lambda: rebuild(model, name, value, overrides), done)

    def apply():
        if rebuilding:
            return
        changed = {name: var.get() for name, var in controls.items() if var.get() != applied[name]}
        if not changed:
            status.set("Nothing changed.")
            return
        if apply_button.instate(["disabled"]):  # one at a time; the next release applies the rest
            return
        status.set("Re-simulating…")

        def action():
            start = time.perf_counter()
            try:  # through the animation bridge when it runs: the animation updates in place
                message = call("animation_resimulate", _url=BRIDGE, className=model, variables=changed)
            except OSError:
                message = call("resimulate", className=model, variables=changed)
            return f"{(time.perf_counter() - start) * 1000:.0f} ms " + message, top_level(model, True)

        def done(result):
            message, now = result
            ok = [n for n, v in changed.items() if n in now and math.isclose(float(now[n]["value"]), v, rel_tol=1e-9, abs_tol=1e-12)]
            missed = [n for n in changed if n not in ok]
            for n in ok:
                applied[n] = changed[n]
            shown.update(index="baseline", want="baseline")
            preview.update(want=None, shown=None)
            last = cache["key"][0] if cache["key"] else None
            cache.update(key=None, ready=False, building=False)  # the bridge discards cases on resimulate
            if mode.get() == "cached" and last:
                root.after(10, lambda: ensure_cache(last))  # regenerate in the background for the new baseline
            report = f"Applied {', '.join(ok)}." if ok else ""
            if missed:
                report += f" NOT applied: {', '.join(missed)}."
            report += " Effects of geometry folded at compile time (e.g. MultiBody FixedRotation) cannot be confirmed here."
            first = message.strip().splitlines()[0] if message.strip() else ""
            status.set(f"{report}\n{first[:160]}" + ("\nRebuilding the cache for the new baseline…" if mode.get() == "cached" and last else ""))
        run(action, done)

    apply_button = ttk.Button(frame, text="Apply and re-simulate", command=apply)
    run(lambda: (top_level(model, True), top_level(model, False), declarations(model),
                 structural_parameters(model, top_level(model, True))), build)
    root.protocol("WM_DELETE_WINDOW", lambda: (worker.shutdown(wait=False), root.destroy()))
    root.mainloop()


if __name__ == "__main__":
    main()
