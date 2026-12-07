"""Sollab animation MCP server: direct LLM observation and control of the OMEdit 3D animation.

A small MCP server (Streamable HTTP, JSON responses, standard library only) that combines
  - OMEdit's own MCP server (simulate/resimulate/results; unchanged, reused), and
  - the in-process animation bridge plugin (sollabbridge.dll; frames, clock, camera, visibility, reload).

Ports follow OMEdit's MCP port P: bridge P+20, this server P+30 (owner session: 3001 / 3021 / 3031).

    python sollab_animation_mcp.py [--omedit-port 3001] [--bridge-port P+20] [--port P+30] [--log FILE]
    claude mcp add --transport http sollab-animation http://127.0.0.1:3031/mcp

Consistency rules (see README.md):
  - Default path: animation_resimulate = OMEdit's native resimulate, so the Variable Browser, plots and animation agree.
    The animation keeps its time, play state, hidden objects and camera across the rebuild.
  - Precomputed cases are explicit: animation_cases runs genuine simulations headless and refuses unless it can
    first reproduce OMEdit's current result exactly; animation_case shows one in the animation window, labels the
    window and every reply with the case, and states that OMEdit's Variable Browser still shows the baseline.
Tool calls are executed one at a time.
"""
import argparse
import concurrent.futures
import ctypes
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import threading
import time
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from native_toolchain import OM  # noqa: E402  (SOLLAB_OMHOME overrides the pinned install)
OMBIN = OM / "bin"
VERSION = "1.4.0"
args = None
LOCK = threading.Lock()
LOG = None
SESSIONS = {}  # className -> {"baseline": path, "case": id or None, "manifest": path}


def log(msg):
    if LOG:
        with open(LOG, "a", encoding="utf-8") as f:
            f.write(time.strftime("%H:%M:%S ") + msg + "\n")


class ToolError(Exception):
    pass


# ---------------------------------------------------------------------------------------------------------------------
# Backends
# ---------------------------------------------------------------------------------------------------------------------
def omedit(tool, **arguments):
    body = json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": tool, "arguments": arguments}}).encode()
    req = urllib.request.Request(f"http://127.0.0.1:{args.omedit_port}/mcp", body,
                                 {"Content-Type": "application/json", "Accept": "application/json, text/event-stream"})
    try:
        with urllib.request.urlopen(req, timeout=900) as r:
            reply = json.loads(r.read() or b"{}")
    except OSError as e:
        raise ToolError(f"OMEdit MCP on port {args.omedit_port} is not reachable: {e}")
    res = reply.get("result", {})
    text = "\n".join(c.get("text", "") for c in res.get("content", []) if isinstance(c, dict))
    if "error" in reply or res.get("isError") or text.startswith("Error:"):
        raise ToolError(f"OMEdit {tool}: {text or reply.get('error')}")
    return text


def bridge(op, **a):
    body = json.dumps({"op": op, **a}).encode()
    req = urllib.request.Request(f"http://127.0.0.1:{args.bridge_port}/api", body, {"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=120) as r:
            out = json.loads(r.read())
    except OSError as e:
        raise ToolError(f"animation bridge on port {args.bridge_port} is not reachable ({e}). Start OMEdit with "
                        f"launch-omedit-1.28-dev.ps1 -Bridge")
    if not out.get("ok", False):
        raise ToolError(out.get("error", "bridge error") + (f": {json.dumps(out.get('unmatched'))}" if out.get("unmatched") else ""))
    return out


def result_path(cls):
    p = omedit("getSimulationResultPath", className=cls).strip()
    if not os.path.isfile(p):
        raise ToolError(f"no result file for {cls}: {p}")
    return p


_SHA = {}


def sha256(p):
    """SHA-256 of a file, cached by (path, size, mtime) so repeated case switches do not re-hash unchanged files."""
    try:
        st = os.stat(p)
        key = (os.path.normcase(os.path.abspath(p)), st.st_size, st.st_mtime_ns)
        if key not in _SHA:
            h = hashlib.sha256()
            with open(p, "rb") as f:
                for chunk in iter(lambda: f.read(1 << 20), b""):
                    h.update(chunk)
            _SHA[key] = h.hexdigest()
        return _SHA[key]
    except OSError as e:
        raise ToolError(f"missing or unreadable file {p} ({e.strerror}); run animation_cases or the simulation again")


class Result:
    """OMEdit's own result reader (bin/omc_result.dll)."""
    _dll = None

    def __init__(self, path):
        if Result._dll is None:
            os.add_dll_directory(str(OMBIN))
            d = ctypes.CDLL(str(OMBIN / "omc_result.dll"))
            d.omc_result_open.restype = ctypes.c_void_p
            d.omc_result_open.argtypes = [ctypes.c_char_p, ctypes.POINTER(ctypes.c_char_p)]
            d.omc_result_close.argtypes = [ctypes.c_void_p]
            d.omc_result_has_variable.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
            d.omc_result_is_parameter.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
            d.omc_result_num_variables.restype = ctypes.c_size_t
            d.omc_result_num_variables.argtypes = [ctypes.c_void_p]
            d.omc_result_variable_name.restype = ctypes.c_char_p
            d.omc_result_variable_name.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
            d.omc_result_trajectory.restype = ctypes.POINTER(ctypes.c_double)
            d.omc_result_trajectory.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.POINTER(ctypes.c_size_t)]
            Result._dll = d
        e = ctypes.c_char_p()
        self.h = Result._dll.omc_result_open(str(path).encode(), ctypes.byref(e))
        if not self.h:
            raise ToolError(f"cannot read {path}: {e.value}")

    def parameters(self):
        """{name: is_parameter} for every variable in the file."""
        d = Result._dll
        names = [d.omc_result_variable_name(self.h, i).decode() for i in range(d.omc_result_num_variables(self.h))]
        return {n: bool(d.omc_result_is_parameter(self.h, n.encode())) for n in names}

    def has(self, v):
        return bool(Result._dll.omc_result_has_variable(self.h, v.encode()))

    def is_parameter(self, v):
        return bool(Result._dll.omc_result_is_parameter(self.h, v.encode()))

    def traj(self, v):
        n = ctypes.c_size_t()
        p = Result._dll.omc_result_trajectory(self.h, v.encode(), ctypes.byref(n))
        return [p[i] for i in range(n.value)] if p else None

    def close(self):
        if self.h:
            Result._dll.omc_result_close(self.h)
            self.h = None



def scene_of(res_path):
    """OMEdit's scene file for a result: <name>_visual.xml next to <name>_res.mat."""
    p = Path(res_path)
    if not p.name.endswith("_res.mat"):
        raise ToolError(f"not an OpenModelica MAT result name (<name>_res.mat): {p.name}")
    return p.with_name(p.name[: -len("_res.mat")] + "_visual.xml")


def visual_crefs(res_path):
    xml = scene_of(res_path)
    if not xml.exists():
        raise ToolError(f"no scene file {xml.name} next to {res_path} (the model must be simulated with -d=visxml)")
    return xml, sorted(set(re.findall(r"<cref>([^<]+)</cref>", xml.read_text(encoding="utf-8", errors="replace"))))


def compare(a_path, b_path, crefs):
    """Largest difference on time and every animated channel, relative to each channel's scale. A channel present in
    only one file, or missing from both, is a failure (never skipped)."""
    a, b = Result(a_path), Result(b_path)
    try:
        worst, compared = (0.0, None), 0
        for v in ["time"] + crefs:
            x, y = a.traj(v), b.traj(v)
            if x is None and y is None:
                if v == "time":
                    return float("inf"), "time missing"
                continue  # a parameter-only channel not stored as a trajectory in either file
            if (x is None) != (y is None):
                return float("inf"), f"{v}: present in only one result"
            if len(x) != len(y):
                return float("inf"), f"{v}: {len(x)} vs {len(y)} samples"
            scale = max(1e-12, max(abs(t) for t in x) if x else 1.0)
            d = max((abs(p - q) for p, q in zip(x, y)), default=0.0) / scale
            compared += 1
            if d > worst[0] or worst[1] is None:
                worst = (d, v)
        if crefs and compared < 2:
            return float("inf"), "no animated channel could be compared"
        return worst
    finally:
        a.close()
        b.close()


def read_overrides(p):
    out = {}
    if p.exists():
        for line in p.read_text(encoding="utf-8").splitlines():
            if "=" in line:
                k, v = line.split("=", 1)
                out[k.strip()] = v.strip()
    return out


NUM = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$")


def override_value(name, v):
    """A case value as OpenModelica override text. Only finite numbers and booleans: the runtime silently turns
    anything else into 0 (atof), and a newline would inject another override."""
    if isinstance(v, bool):
        return "true" if v else "false", float(v)
    if isinstance(v, (int, float)):
        if not math.isfinite(v):
            raise ToolError(f"{name}: value must be finite")
        return repr(float(v)) if isinstance(v, float) else str(v), float(v)
    if isinstance(v, str):
        t = v.strip()
        if t.lower() in ("true", "false"):
            return t.lower(), float(t.lower() == "true")
        if NUM.match(t) and math.isfinite(float(t)):
            return t, float(t)
    raise ToolError(f"{name}: {v!r} is not a number or boolean")


def windows():
    return bridge("status")["windows"]


def same_path(a, b):
    return bool(a and b) and os.path.normcase(os.path.abspath(a)) == os.path.normcase(os.path.abspath(b))


def shows(path):
    """True if an animation window shows this result: exact path, or (only for windows whose path the bridge does not
    know, e.g. opened by OMEdit's "Simulate with Animation") the same file name."""
    ws = windows()
    if any(same_path(w.get("path"), path) for w in ws):
        return True
    return any(not w.get("path") and w.get("file") == os.path.basename(path) for w in ws)


_PID = None


def session(cls):
    """Per-model state. Cleared when OMEdit restarts (its process id changes)."""
    global _PID
    pid = bridge("status")["pid"]
    if pid != _PID:
        SESSIONS.clear()
        _PID = pid
    return SESSIONS.setdefault(cls, {"baseline": None, "case": None, "casePath": None, "manifest": None})


def consistency(st):
    """Derived from what the animation window actually shows (its file and label), not from this server's memory, so it
    stays true without className, across server restarts and if the window was changed elsewhere."""
    path, label = st.get("path") or "", st.get("label") or ""
    if label.startswith(("CASE ", "PREVIEW")) or Path(path).parent.name == "sollab_cases":
        if label.startswith("CASE "):
            case = label[5:].split(":", 1)[0]
        elif label.startswith("PREVIEW") or Path(path).name.startswith("preview"):
            case = "preview"
        else:
            case = Path(path).name[: -len("_res.mat")]
        return {"case": case, "consistent": False,
                "note": "The animation shows a precomputed case or an exact preview; OMEdit's Variable Browser and plots show the baseline. "
                        "Read case values from the case result file, or return with animation_case(case='baseline')."}
    return {"case": "baseline", "consistent": True}


def slim(st):
    return {k: v for k, v in st.items() if k not in ("png", "ok")}


def manifest_of(s):
    return json.loads(Path(s["manifest"]).read_text()) if s.get("manifest") else None


def to_baseline(cls, s):
    """If a precomputed case of this model is shown, switch the window back to OMEdit's own result."""
    if s.get("case") and s.get("casePath") and shows(s["casePath"]):
        base = s.get("baseline") or result_path(cls)
        bridge("reload", window=s["casePath"], path=base, label="")
    s["case"], s["casePath"] = None, None


# ---------------------------------------------------------------------------------------------------------------------
# Tools
# ---------------------------------------------------------------------------------------------------------------------
def target_of(a):
    cls = a.get("className")
    if not cls:
        return None, {}
    s = session(cls)
    if s.get("case") and s.get("casePath"):
        return cls, {"window": s["casePath"]}
    return cls, {"window": s.get("baseline") or result_path(cls)}


def t_open(a):
    cls = a["className"]
    s = session(cls)
    path = result_path(cls)
    s["baseline"] = path
    if s.get("case"):  # the model's window shows a case: return it to the baseline instead of opening a duplicate
        to_baseline(cls, s)
    st = bridge("open", path=path)
    return slim(st) | consistency(st)


def t_close(a):
    cls, w = target_of(a)
    shown = bridge("state", **w).get("path")
    st = bridge("close", **w)
    for s in SESSIONS.values():  # whichever model's window it was, it no longer shows a case
        if cls is None and shown and (same_path(s.get("casePath"), shown) or same_path(s.get("baseline"), shown)):
            s["case"], s["casePath"] = None, None
    if cls:
        session(cls).update(case=None, casePath=None)
    return slim(st)


def t_state(a):
    cls, w = target_of(a)
    st = bridge("state", **w)
    return slim(st) | consistency(st)


def t_control(a):
    cls, w = target_of(a)
    st = bridge("control", **w, **{k: a[k] for k in ("time", "play", "speed", "repeat", "restore") if k in a})
    return slim(st) | consistency(st)


def t_camera(a):
    cls, w = target_of(a)
    st = bridge("camera", **w, **{k: a[k] for k in ("view", "fit", "orbit", "pan", "zoom", "set") if k in a})
    return slim(st) | consistency(st)


def t_visibility(a):
    cls, w = target_of(a)
    st = bridge("visibility", **w, **{k: a[k] for k in ("hide", "show", "showAll", "list") if k in a})
    return slim(st) | consistency(st)


def t_layout(a):
    cls, w = target_of(a)
    st = bridge("layout", **w, **{k: a[k] for k in ("maximize", "mainWindow", "lower") if k in a})
    return slim(st) | consistency(st)


def t_follow(a):
    """Camera frame: stationary, translating with a target (an object or a point given by result variables), or
    co-rotating with it (rotate: the object's rotation; angle [+ axis]: a result angle). Keeps following through
    resimulate, previews and cases; the user's camera moves are kept."""
    cls, w = target_of(a)
    keys = {k: a[k] for k in ("object", "variables", "stop", "keepOffset", "offset", "rotate", "angle", "axis") if k in a}
    if "window" in w:
        keys["path"] = w["window"]  # lets the bridge read point variables also in windows OMEdit opened itself
    st = bridge("follow", **w, **keys)
    return slim(st) | consistency(st)


def t_frame(a):
    cls, w = target_of(a)
    keys = {k: a[k] for k in ("time", "restore", "maxWidth") if k in a}
    keys.setdefault("maxWidth", 1280)
    st = bridge("frame", **w, **keys)
    return {"__image__": st["png"], "meta": slim(st) | consistency(st)}


def t_resimulate(a):
    cls, variables = a["className"], a.get("variables", {}) or {}
    s = session(cls)
    path = result_path(cls)
    s["baseline"] = path
    timings, out = {}, {}
    # 1. Validate every variable before touching OMEdit (an invalid one must not leave others half-applied).
    if variables:
        known = json.loads(omedit("getSimulationResultVariables", className=cls,
                                  filter="^(" + "|".join(map(re.escape, variables)) + ")$"))
        bad = {k: ("not found" if k not in known else "not editable by resimulate (rebuild with simulate)")
               for k in variables if k not in known or not known[k].get("editable")}
        if bad:
            raise ToolError(f"resimulate refused, nothing changed: {json.dumps(bad)}")
    # 2. A shown case returns to the baseline first, so OMEdit's own reload finds its window.
    if s.get("case"):
        t = time.perf_counter()
        to_baseline(cls, s)
        timings["back_to_baseline_s"] = round(time.perf_counter() - t, 3)
    if s.get("manifest"):  # precomputed cases were relative to the old baseline: discard them
        s["manifest"] = None
        out["casesDiscarded"] = "the baseline changed; run animation_cases again for new cases"
    has_window = shows(path)
    g0 = bridge("state", window=path, path=path)["generation"] if has_window else None
    m0 = os.stat(path).st_mtime_ns
    t = time.perf_counter()
    omedit("resimulate", className=cls, variables=variables)
    timings["resimulate_s"] = round(time.perf_counter() - t, 3)
    if os.stat(path).st_mtime_ns <= m0:
        raise ToolError("OMEdit reported success but the result file was not rewritten")
    # 3. OMEdit reloads the window itself (if it was opened with "Simulate with Animation") before replying; the bridge
    #    restores the view on this request. Otherwise the bridge reloads it.
    if has_window:
        t = time.perf_counter()
        try:
            st = bridge("state", window=path, path=path)
            if st.get("generation", 0) > g0 and st.get("loaded"):
                out["reloadedBy"] = "omedit"
            else:
                st = bridge("reload", window=path, path=path)
                out["reloadedBy"] = "bridge"
            out["animation"] = slim(st)
        except ToolError as e:  # e.g. the window was closed meanwhile; the simulation itself succeeded
            out["animation"] = f"not updated: {e}"
        timings["reload_s"] = round(time.perf_counter() - t, 3)
    else:
        out["animation"] = "no animation window shows this result (use animation_open)"
    if variables:  # read back what OMEdit now holds
        vals = json.loads(omedit("getSimulationResultVariables", className=cls, filter="^(" + "|".join(map(re.escape, variables)) + ")$"))
        out["parameters"] = {k: v.get("value") for k, v in vals.items()}
    out["timings"] = timings
    return out | consistency(out["animation"] if isinstance(out.get("animation"), dict) else {})


# ---------------------------------------------------------------------------------------------------------------------
# Headless runs of the compiled model (precomputed cases and on-demand previews share this)
# ---------------------------------------------------------------------------------------------------------------------
COMPACT_STEP = 0.005  # output interval of compact results (s): <= 0.3 mm / 0.08 deg display error measured; events always kept


def folded_filter(crefs, keep=()):
    """-variableFilter for the scene references (array indices folded, so the regex stays short), every top-level
    variable (the model's own observables and parameters) and any extra names to keep (e.g. followed variables)."""
    pats = sorted({re.sub(r"\\\[[0-9]+\\\]", r"\\[[0-9]+\\]", re.escape(c)) for c in crefs} | {re.escape(k) for k in keep})
    return "^(time|[^.]+|" + "|".join(pats) + ")$"


def followed_variables(path):
    """Result variables the camera follows in the window showing `path` (point variables and a co-rotating frame's angle;
    kept in compact results so the follow continues)."""
    try:
        if path and shows(path):
            f = bridge("state", window=path).get("follow", {})
            return f.get("variables", []) + ([f["angle"]] if f.get("angle") else [])
    except ToolError:
        pass
    return []


class Model:
    """The compiled model behind OMEdit's current result, and how to run it headless."""

    def __init__(self, cls):
        self.cls = cls
        self.path = Path(result_path(cls))
        self.stem = self.path.name[: -len("_res.mat")]
        self.wd = self.path.parent
        self.exe = self.wd / f"{self.stem}.exe"
        if not self.exe.exists():
            raise ToolError(f"no compiled executable {self.exe}; simulate the model once in OMEdit")
        self.xml, self.crefs = visual_crefs(self.path)
        self.cdir = self.wd / "sollab_cases"
        om_home = OMBIN.parent
        self.env = dict(os.environ, PATH=os.pathsep.join([str(om_home / d) for d in ("bin", "lib/omc", "tools/msys/ucrt64/bin")]
                                                          + [os.environ.get("PATH", "")]))
        r = Result(self.path)
        try:
            self.vars = r.parameters()
            t = r.traj("time")
            self.start, self.stop = (t[0], t[-1]) if t else (0.0, None)
            rows = len(t) if t else 0
            self.interval = (t[-1] - t[0]) / max(1, rows - 1) if rows > 1 else COMPACT_STEP
            # Compact output interval: 5 ms, but at least 200 points over the run (short or fast runs), and never coarser
            # than needed nor finer than the model's own interval.
            span = (self.stop - self.start) if self.stop is not None else 0.0
            self.compact_step = max(self.interval, min(COMPACT_STEP, span / 200)) if span > 0 else self.interval
        finally:
            r.close()

    def values(self, variables, what):
        """Validated override text and numeric value per variable (parameters only, finite numbers or booleans)."""
        out = {}
        for k, v in (variables or {}).items():
            if k not in self.vars:
                raise ToolError(f"{what}: {k} is not a variable of {self.cls}")
            if not self.vars[k]:
                raise ToolError(f"{what}: {k} is not a parameter (only parameters can be overridden)")
            out[k] = override_value(k, v)
        return out

    def run(self, overrides, out, expect=None, compact=True, keep=()):
        out.parent.mkdir(parents=True, exist_ok=True)
        f = out.with_name(out.name[: -len("_res.mat")] + ".override.txt")
        f.write_text("".join(f"{k}={v}\n" for k, v in overrides.items()), encoding="utf-8")
        cmd = [str(self.exe), f"-r={out}"] + ([f"-overrideFile={f}"] if overrides else [])
        if compact:
            cmd += [f"-variableFilter={folded_filter(self.crefs, keep)}", f"-stepSize={self.compact_step:.9g}", "-single"]
        # CREATE_NO_WINDOW: under pythonw every console child would otherwise get a new console (~100 ms each)
        p = subprocess.run(cmd, cwd=self.wd, env=self.env, capture_output=True, text=True, timeout=1800,
                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        text = p.stdout + p.stderr
        if p.returncode != 0 or not out.exists():
            raise ToolError(f"simulation failed for {out.name} (exit {p.returncode}): {text[-800:]}")
        bad = [l.strip() for l in text.splitlines() if re.search(r"not possible to override|cannot override|override variable name not found", l, re.I)]
        if bad:
            raise ToolError(f"{out.name}: OpenModelica rejected override(s): {'; '.join(bad)[:600]}")
        if expect:  # the run really used every requested value (read back from its result)
            r = Result(out)
            try:
                for k, want in expect.items():
                    got = (r.traj(k) or [None])[0]
                    # relative to the value (compact results store single precision); exact zero for zero
                    tol = (1e-6 if compact else 1e-12) * abs(want) if want != 0 else 0.0
                    if got is None or abs(got - want) > tol:
                        raise ToolError(f"{out.name}: {k} = {got} in the result, requested {want}")
            finally:
                r.close()
        if compact:  # OMEdit needs the scene file next to every result it shows
            scene_of(out).write_bytes(self.xml.read_bytes())

    def baseline_overrides(self, s):
        """The overrides under which a headless run reproduces OMEdit's current result exactly (verified once per
        baseline and executable; any later change of either re-verifies)."""
        key = (sha256(self.path), sha256(self.exe))
        if s.get("verified", {}).get("key") == key:
            return s["verified"]["overrides"], s["verified"]["reproduced"]
        base = read_overrides(self.wd / f"{self.stem}_override.txt")
        tried = []
        for candidate in ([base, {}] if base else [{}]):
            probe = self.cdir / "baseline_check_res.mat"
            self.run(candidate, probe, compact=False)
            d, v = compare(probe, self.path, self.crefs)
            tried.append({"overrides": candidate, "maxRelDiff": d, "worst": v})
            probe.unlink(missing_ok=True)
            if d <= 1e-10:
                s["verified"] = {"key": key, "overrides": candidate, "reproduced": tried[-1]}
                return candidate, tried[-1]
        raise ToolError("cannot reproduce OMEdit's current result headless (refusing): " + json.dumps(tried))


_MODELS = {}


def model_of(cls, s):
    """Model(cls), reused while OMEdit's result file and the executable are unchanged (no MCP call, no re-read)."""
    m = _MODELS.get(cls)
    if m and s.get("baseline") and same_path(s["baseline"], m.path):
        try:
            if (m.path.stat().st_mtime_ns, m.exe.stat().st_mtime_ns) == m.stamp:
                return m
        except OSError:
            pass
    m = Model(cls)
    m.stamp = (m.path.stat().st_mtime_ns, m.exe.stat().st_mtime_ns)
    _MODELS[cls] = m
    return m


def prune(cdir, keep=()):
    """Delete every result in the case folder except `keep` (and their sidecars)."""
    if not cdir.exists():
        return 0
    keep = {Path(k).name[: -len("_res.mat")] for k in keep}
    n = 0
    for f in cdir.iterdir():
        stem = re.sub(r"(_res\.mat|_visual\.xml|\.override\.txt)$", "", f.name)
        if f.is_file() and stem not in keep and f.name != "manifest.json":
            f.unlink(missing_ok=True)
            n += 1
    return n


def t_cases(a):
    cls, cases = a["className"], a.get("cases") or []
    if not cases:
        raise ToolError("give at least one case")
    if len(cases) > 400:
        raise ToolError("at most 400 cases per set")
    s = session(cls)
    m = model_of(cls, s)
    s["baseline"] = str(m.path)
    plan, seen = [], set()
    for i, c in enumerate(cases):  # validate everything before running or changing anything
        cid = re.sub(r"[^A-Za-z0-9_.-]", "_", c.get("name") or f"case{i + 1}")
        # reserved: the baseline, the preview slots and the check run; Windows file names ignore case
        if cid.lower() in ("baseline", "preview", "previewa", "previewb", "baseline_check", "manifest") or cid.lower() in seen:
            raise ToolError(f"case name {cid!r} is reserved or duplicated (names are case-insensitive)")
        seen.add(cid.lower())
        plan.append((cid, c.get("variables") or {}, m.values(c.get("variables"), f"case {cid}")))
    to_baseline(cls, s)  # only after validation: a shown case of an older set must not survive a new set
    t0 = time.perf_counter()
    base, reproduced = m.baseline_overrides(s)
    keep = followed_variables(str(m.path))
    manifest = {"className": cls, "baseline": str(m.path), "baselineSha256": sha256(m.path), "exeSha256": sha256(m.exe),
                "visualXmlSha256": sha256(m.xml), "baselineOverrides": base, "compact": {"stepSize": m.compact_step,
                "single": True, "variableFilter": "scene + top-level", "kept": keep},
                "created": time.strftime("%Y-%m-%d %H:%M:%S"), "cases": {}}
    # Build the new set in a staging folder; it replaces the previous set only when every case has succeeded.
    staging = m.cdir / "_staging"
    shutil.rmtree(staging, ignore_errors=True)
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, min(len(plan), os.cpu_count() or 4))) as ex:
            jobs = {}
            for cid, raw, values in plan:
                ov = base | {k: text for k, (text, _) in values.items()}
                jobs[cid] = (ex.submit(m.run, ov, staging / f"{cid}_res.mat", {k: num for k, (_, num) in values.items()},
                                       True, keep), raw, ov)
            for cid, (fut, raw, ov) in jobs.items():
                fut.result()
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)  # the previous set and its manifest stay as they were
        raise
    removed = prune(m.cdir)  # one set per model: the previous set (and any preview) goes
    (m.cdir / "manifest.json").unlink(missing_ok=True)
    for f in staging.iterdir():
        shutil.move(str(f), str(m.cdir / f.name))
    staging.rmdir()
    for cid, (_, raw, ov) in jobs.items():
        out = m.cdir / f"{cid}_res.mat"
        manifest["cases"][cid] = {"variables": raw, "overrides": ov, "result": str(out), "resultSha256": sha256(out)}
    mpath = m.cdir / "manifest.json"
    mpath.write_text(json.dumps(manifest, indent=1))
    s["manifest"] = str(mpath)
    size = sum(Path(c["result"]).stat().st_size for c in manifest["cases"].values())
    return {"cases": {k: v["variables"] for k, v in manifest["cases"].items()}, "baselineReproduced": reproduced,
            "seconds": round(time.perf_counter() - t0, 2), "storedMB": round(size / 1e6, 2), "previousFilesRemoved": removed,
            "manifest": str(mpath), "next": "animation_case(className, case=<name>) shows a case; case='baseline' returns."}


def t_preview(a):
    """Exact on-demand exploration: simulate the model headless for these parameter values (on top of OMEdit's current
    ones) and show the result in the animation window, keeping time, play state, camera and hidden objects."""
    cls, variables = a["className"], a.get("variables") or {}
    t0 = time.perf_counter()
    s = session(cls)
    m = model_of(cls, s)
    s["baseline"] = str(m.path)
    values = m.values(variables, "preview")
    timings = {}
    base, _ = m.baseline_overrides(s)
    timings["prepare_s"] = round(time.perf_counter() - t0, 4)
    full = bool(a.get("full"))
    # Two alternating slots: the file being written is never the one the window shows.
    slot = "previewB" if (s.get("casePath") or "").endswith("previewA_res.mat") else "previewA"
    out = m.cdir / f"{slot}_res.mat"
    ov = base | {k: text for k, (text, _) in values.items()}
    t = time.perf_counter()
    m.run(ov, out, {k: num for k, (_, num) in values.items()}, compact=not full,
          keep=followed_variables(s["casePath"] if s.get("case") and s.get("casePath") else str(m.path)))
    timings["simulate_s"] = round(time.perf_counter() - t, 4)
    if full:
        scene_of(out).write_bytes(m.xml.read_bytes())
    label = "PREVIEW: " + ", ".join(f"{k}={v}" for k, v in variables.items()) + " (exact; Variable Browser: baseline)"
    current = s["casePath"] if s.get("case") and s.get("casePath") else str(m.path)
    out_info = {"variables": variables, "result": str(out), "resultMB": round(out.stat().st_size / 1e6, 3), "full": full}
    if shows(current):
        t = time.perf_counter()
        st = bridge("reload", window=current, path=str(out), label=label)
        timings["reload_s"] = round(time.perf_counter() - t, 4)
        s["case"], s["casePath"] = "preview", str(out)
        if a.get("frame"):
            t = time.perf_counter()
            f = bridge("frame", window=str(out), maxWidth=a.get("maxWidth", 1280))
            timings["frame_s"] = round(time.perf_counter() - t, 4)
            timings["total_s"] = round(time.perf_counter() - t0, 4)
            return {"__image__": f["png"], "meta": out_info | {"timings": timings} | slim(f) | consistency(f)}
        out_info["animation"] = slim(st)
    else:
        out_info["animation"] = "no animation window shows this model (use animation_open)"
    timings["total_s"] = round(time.perf_counter() - t0, 4)
    return out_info | {"timings": timings} | consistency(out_info["animation"] if isinstance(out_info["animation"], dict) else {})


def t_case(a):
    cls, which = a["className"], a["case"]
    s = session(cls)
    if which == "baseline":  # back to OMEdit's own result from a case or a preview (no case set needed)
        base = s.get("baseline") or result_path(cls)
        current = s["casePath"] if s.get("case") and s.get("casePath") and shows(s["casePath"]) else base
        st = bridge("reload", window=current, path=base, label="")
        s["case"], s["casePath"] = None, None
        return slim(st) | consistency(st)
    m = manifest_of(s)
    if not m:
        raise ToolError("no current precomputed cases for this model (animation_cases first; cases are discarded when the baseline changes)")
    base = m["baseline"]
    current = s["casePath"] if s.get("case") and s.get("casePath") else base
    if which not in m["cases"]:
        raise ToolError(f"unknown case {which}; have {sorted(m['cases'])}")
    c = m["cases"][which]
    exe = Path(base).with_name(Path(base).name[: -len("_res.mat")] + ".exe")
    if sha256(base) != m["baselineSha256"]:
        raise ToolError("OMEdit's result changed since the cases were computed (e.g. a resimulate); run animation_cases again")
    if sha256(exe) != m["exeSha256"] or sha256(scene_of(base)) != m["visualXmlSha256"]:
        raise ToolError("the model was rebuilt since the cases were computed (stale); run animation_cases again")
    if sha256(c["result"]) != c["resultSha256"]:
        raise ToolError(f"case result {c['result']} was modified; run animation_cases again")
    cx = scene_of(c["result"])
    if not cx.exists() or sha256(cx) != m["visualXmlSha256"]:
        raise ToolError(f"the case scene {cx.name} is missing or differs from the model's; run animation_cases again")
    label = "CASE " + which + ": " + ", ".join(f"{k}={v}" for k, v in c["variables"].items()) + " (Variable Browser: baseline)"
    st = bridge("reload", window=current, path=c["result"], label=label)
    s["case"], s["casePath"] = which, c["result"]
    return slim(st) | consistency(st) | {"caseVariables": c["variables"]}


def t_status(a):
    global _PID
    st = bridge("status")
    if st["pid"] != _PID:  # OMEdit restarted: earlier sessions are void
        SESSIONS.clear()
        _PID = st["pid"]
    return st | {"omeditPort": args.omedit_port, "bridgePort": args.bridge_port, "sessions": SESSIONS}


SCHEMA_CLS = {"className": {"type": "string", "description": "Model whose result is animated (default: the active animation window)"}}
TOOLS = {
    "animation_status": (t_status, "Bridge and OMEdit status: build pinning, ready (OMEdit's main window is shown; opening is refused before), open animation windows, precomputed-case sessions.", {}, []),
    "animation_open": (t_open, "Open OMEdit's native 3D animation for the model's current simulation result (simulate it first with "
                       "OMEdit's simulate tool; the model needs -d=visxml, e.g. annotation(__OpenModelica_commandLineOptions=\"-d=visxml\")). "
                       "No recompilation. Shows OMEdit's Plotting perspective if hidden and makes the window the current tab.", {"className": {"type": "string"}}, ["className"]),
    "animation_close": (t_close, "Close the model's animation window.", SCHEMA_CLS, []),
    "animation_state": (t_state, "Animation state: time, start/stop time, playing, speed, repeat, camera, objects, hidden objects, "
                        "which case is shown, and whether OMEdit's Variable Browser matches it.", SCHEMA_CLS, []),
    "animation_control": (t_control, "Seek, play/pause, speed and repeat. Order: speed, repeat, time, play.", SCHEMA_CLS | {
        "time": {"type": "number"}, "play": {"type": "boolean"}, "speed": {"type": "number"}, "repeat": {"type": "boolean"},
        "restore": {"type": "boolean", "description": "Keep time/play state/hidden objects across OMEdit's scene rebuilds (default true)"}}, []),
    "animation_camera": (t_camera, "Camera: preset view (Side, Front, Top, Isometric), fit, orbit [yawDeg, pitchDeg], pan [dxPx, dyPx], "
                         "zoom factor (2 = twice as close), or set {center[3], orientation[w,x,y,z], distance}.", SCHEMA_CLS | {
        "view": {"type": "string"}, "fit": {"type": "boolean"}, "orbit": {"type": "array", "items": {"type": "number"}},
        "pan": {"type": "array", "items": {"type": "number"}}, "zoom": {"type": "number"}, "set": {"type": "object"}}, []),
    "animation_visibility": (t_visibility, "Hide or show 3D objects by Modelica component name (exact id like port[3].ring, or a prefix "
                             "like port[3] or marker). Unknown names are an error. list=true returns all object ids.", SCHEMA_CLS | {
        "hide": {"type": "array", "items": {"type": "string"}}, "show": {"type": "array", "items": {"type": "string"}},
        "showAll": {"type": "boolean"}, "list": {"type": "boolean"}}, []),
    "animation_layout": (t_layout, "Make the animation the current tab and maximise it inside OMEdit (bigger frames); optionally resize OMEdit's main window "
                         "[width, height] or move it behind other windows (lower=true).", SCHEMA_CLS | {
        "maximize": {"type": "boolean"}, "mainWindow": {"type": "array", "items": {"type": "integer"}}, "lower": {"type": "boolean"}}, []),
    "animation_follow": (t_follow, "Camera reference frame, kept through playback, seeks, resimulate, previews and cases. Target: "
                         "object = a scene object id or prefix (ids from animation_visibility list=true), or variables = [x, y] or "
                         "[x, y, z] result variables of a point (e.g. ['com[1]','com[2]'], or a planar body ['ring.r[1]','ring.r[2]']). "
                         "Translating by default; co-rotating with rotate=true (the object's own rotation, e.g. a 3-D body shape or "
                         "a spoke) or angle = a result angle variable about axis (default [0,0,1]; a planar body: angle='ring.phi'). "
                         "keepOffset keeps the current framing instead of centring; stop=true returns to a stationary camera. The "
                         "camera is attached to the frame, so orbit, pan and zoom made while following are kept.", SCHEMA_CLS | {
        "object": {"type": "string"}, "variables": {"type": "array", "items": {"type": "string"}},
        "rotate": {"type": "boolean"}, "angle": {"type": "string"}, "axis": {"type": "array", "items": {"type": "number"}},
        "keepOffset": {"type": "boolean"}, "offset": {"type": "array", "items": {"type": "number"},
                                                       "description": "explicit camera-centre offset [dx, dy, dz] from the target"},
        "stop": {"type": "boolean"}}, []),
    "animation_frame": (t_frame, "Rendered frame of the OMEdit animation as an image, with its time, camera and case. With time: the "
                        "frame at that time, after which playback returns where it was (restore=false leaves it there). An error, not an empty or squashed image, when the viewer has no size or is a background tab (call animation_layout).", SCHEMA_CLS | {
        "time": {"type": "number"}, "restore": {"type": "boolean"}, "maxWidth": {"type": "integer", "description": "default 1280"}}, []),
    "animation_resimulate": (t_resimulate, "Change parameters and re-simulate with OMEdit's own resimulate (no recompilation); the open "
                             "animation keeps its time, play state, camera and hidden objects. All variables are validated first. "
                             "Returns timings and the parameters OMEdit now holds. Discards precomputed cases (their baseline changed).",
                             {"className": {"type": "string"}, "variables": {"type": "object"}}, ["className"]),
    "animation_cases": (t_cases, "Precompute parameter cases as genuine simulations (compiled model, run headless in parallel), after "
                        "verifying that the headless run reproduces OMEdit's current result exactly. Values: numbers or booleans; "
                        "each is read back from its case result.", {
        "className": {"type": "string"}, "cases": {"type": "array", "items": {"type": "object", "properties": {
            "name": {"type": "string"}, "variables": {"type": "object"}}}}}, ["className", "cases"]),
    "animation_preview": (t_preview, "Exact on-demand exploration: simulate the compiled model headless with these parameter values "
                          "(on top of OMEdit's current ones; no recompilation, a genuine solution) and show it in the animation window, "
                          "keeping time, play state, camera and hidden objects. Compact native output (scene + top-level variables, "
                          "events kept); full=true writes the complete result for inspection. frame=true also returns the rendered "
                          "frame. Timings give the complete request-to-render latency. Labelled PREVIEW; OMEdit's Variable Browser stays "
                          "at the baseline; animation_resimulate applies a value exactly.", {
        "className": {"type": "string"}, "variables": {"type": "object"}, "frame": {"type": "boolean"},
        "full": {"type": "boolean"}, "maxWidth": {"type": "integer"}}, ["className", "variables"]),
    "animation_case": (t_case, "Show a precomputed case in the animation window (or case='baseline' to return), keeping time, play "
                       "state, camera and hidden objects. The window title and every reply name the case shown.", {
        "className": {"type": "string"}, "case": {"type": "string"}}, ["className", "case"]),
}


def tools_list():
    return [{"name": n, "description": d, "inputSchema": {"type": "object", "properties": p, "required": r}}
            for n, (_, d, p, r) in TOOLS.items()]


def call(name, a):
    if name not in TOOLS:
        raise ToolError(f"unknown tool {name}")
    if a is not None and not isinstance(a, dict):
        raise ToolError("arguments must be an object")
    with LOCK:  # one tool call at a time: the window, OMEdit and the case files are shared state
        t = time.perf_counter()
        try:
            out = TOOLS[name][0](a or {})
        except KeyError as e:
            raise ToolError(f"missing argument {e}")
        log(f"{name} {json.dumps(a)[:200]} {time.perf_counter() - t:.3f}s")
    content = []
    if isinstance(out, dict) and "__image__" in out:
        content.append({"type": "image", "data": out["__image__"], "mimeType": "image/png"})
        out = out["meta"]
    content.append({"type": "text", "text": json.dumps(out, indent=1)})
    return content


MAX_BODY = 1 << 20


class Handler(BaseHTTPRequestHandler):
    timeout = 60

    def log_message(self, *a):
        pass

    def _send(self, code, obj=None):
        body = json.dumps(obj).encode() if obj is not None else b""
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        self._send(405, {"error": "POST JSON-RPC to /mcp"})

    def do_POST(self):
        if self.path.rstrip("/") != "/mcp":
            return self._send(404, {"error": "not found"})
        if self.headers.get("Transfer-Encoding"):
            return self._send(400, {"jsonrpc": "2.0", "id": None, "error": {"code": -32600, "message": "chunked requests are not supported"}})
        try:
            n = int(self.headers.get("Content-Length", "0"))
        except ValueError:
            n = -1
        if not 0 <= n <= MAX_BODY:
            return self._send(400, {"jsonrpc": "2.0", "id": None, "error": {"code": -32600, "message": "bad Content-Length"}})
        try:
            msg = json.loads(self.rfile.read(n) or b"{}")
        except ValueError:
            return self._send(400, {"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "parse error"}})
        if not isinstance(msg, dict):
            return self._send(400, {"jsonrpc": "2.0", "id": None, "error": {"code": -32600, "message": "a JSON-RPC request object is required"}})
        mid, method, params = msg.get("id"), msg.get("method"), msg.get("params") or {}
        if mid is None:  # notification
            return self._send(202)
        if not isinstance(params, dict):
            return self._send(200, {"jsonrpc": "2.0", "id": mid, "error": {"code": -32602, "message": "params must be an object"}})
        try:
            if method == "initialize":
                res = {"protocolVersion": params.get("protocolVersion", "2025-06-18"), "capabilities": {"tools": {}},
                       "serverInfo": {"name": "sollab-animation", "version": VERSION}}
            elif method == "ping":
                res = {}
            elif method == "tools/list":
                res = {"tools": tools_list()}
            elif method == "tools/call":
                try:
                    res = {"content": call(params.get("name"), params.get("arguments"))}
                except ToolError as e:
                    res = {"content": [{"type": "text", "text": f"Error: {e}"}], "isError": True}
            else:
                return self._send(200, {"jsonrpc": "2.0", "id": mid, "error": {"code": -32601, "message": f"unknown method {method}"}})
            self._send(200, {"jsonrpc": "2.0", "id": mid, "result": res})
        except Exception as e:  # never kill the server on one bad call
            log(f"internal error: {e!r}")
            self._send(200, {"jsonrpc": "2.0", "id": mid, "result": {"content": [{"type": "text", "text": f"Error: internal: {e!r}"}],
                                                                       "isError": True}})


def main():
    global args, LOG
    ap = argparse.ArgumentParser()
    ap.add_argument("--omedit-port", type=int, default=3001)
    ap.add_argument("--bridge-port", type=int)
    ap.add_argument("--port", type=int)
    ap.add_argument("--log")
    args = ap.parse_args()
    args.bridge_port = args.bridge_port or args.omedit_port + 20
    args.port = args.port or args.omedit_port + 30
    LOG = args.log
    log(f"sollab-animation {VERSION} MCP on {args.port} (OMEdit {args.omedit_port}, bridge {args.bridge_port})")
    ThreadingHTTPServer.daemon_threads = True
    ThreadingHTTPServer(("127.0.0.1", args.port), Handler).serve_forever()


if __name__ == "__main__":
    main()
