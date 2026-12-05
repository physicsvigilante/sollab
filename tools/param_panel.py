"""Parameter panel for a model simulated in OMEdit.

Builds its controls from the model's own Modelica declarations, with no per-model code:

    parameter Real thetaDeg(min = 35, max = 80, unit = "deg") = 60 "Ramp angle";

Every top-level Real parameter that OMEdit can re-simulate gets a slider (when min and max are
declared) or a number field. Parameters folded at compile time are listed as "needs rebuild".
Apply sends only the changed values in one OMEdit re-simulation through the local OMEdit MCP
server (127.0.0.1:3001), then reads the values back and reports which were applied. OMEdit still
does the animation and plots.

Usage: python tools/param_panel.py [ModelName]   (default: the model active in OMEdit; simulate it once first)
"""
import json
import math
import sys
import tkinter as tk
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tkinter import ttk
from urllib.request import Request, urlopen
from xml.etree import ElementTree

URL = "http://127.0.0.1:3001/mcp"


def call(tool, **arguments):
    payload = dict(jsonrpc="2.0", id=1, method="tools/call", params=dict(name=tool, arguments=arguments))
    request = Request(URL, json.dumps(payload).encode(),
                      {"Content-Type": "application/json", "Accept": "application/json, text/event-stream"})
    with urlopen(request, timeout=300) as response:
        reply = json.load(response)
    if "error" in reply:
        raise RuntimeError(reply["error"]["message"])
    result = reply["result"]
    text = " ".join(part.get("text", "") for part in result["content"])
    if result.get("isError") or text.startswith("Error:"):
        raise RuntimeError(text)
    return text


def top_level(model, editable):
    values = json.loads(call("getSimulationResultVariables", className=model, filter=r"^[^.]*$", onlyEditable=editable))
    return {name: info for name, info in values.items() if "." not in name}


def declarations(model):
    """Description, min, max and unit of the top-level Real parameters, from the compiled <model>_init.xml."""
    result = Path(call("getSimulationResultPath", className=model).strip().strip('"'))
    init = result.with_name(result.name.replace("_res.mat", "_init.xml"))
    declared = {}
    for variable in ElementTree.parse(init).getroot().iter("ScalarVariable"):
        real = variable.find("Real")
        name = variable.get("name", "")
        if real is None or "." in name or variable.get("variability") != "parameter":
            continue
        bounds = [float(real.get(key)) if real.get(key) is not None else None for key in ("min", "max")]
        declared[name] = dict(description=variable.get("description", ""), unit=real.get("unit", ""),
                              low=bounds[0], high=bounds[1])
    return declared


def step(low, high):
    return 10 ** math.floor(math.log10((high - low) / 200))


def main():
    model = sys.argv[1] if len(sys.argv) > 1 else call("activeModel").strip()
    root = tk.Tk()
    root.title(f"{model} · parameters")
    frame = ttk.Frame(root, padding=12)
    frame.grid(sticky="nsew")
    worker = ThreadPoolExecutor(max_workers=1)
    status = tk.StringVar(value="Reading the model's parameters…")
    controls, applied = {}, {}

    def run(action, done):
        apply_button.config(state="disabled")
        pending = worker.submit(action)

        def poll():
            if not pending.done():
                root.after(100, poll)
                return
            try:
                done(pending.result())
            except Exception as error:
                status.set(f"Stopped: {error}")
            finally:
                apply_button.config(state="normal")

        poll()

    def build(found):
        editable, fixed, declared = found
        row = 0
        for name in sorted(n for n in editable if n in declared):  # parameters only, not start values
            meta = declared.get(name, {})
            unit = meta.get("unit") or editable[name].get("unit", "")
            label = meta.get("description") or name
            ttk.Label(frame, text=f"{label} ({name}{', ' + unit if unit else ''})").grid(row=row, column=0, sticky="w", padx=(0, 10))
            value = tk.DoubleVar(value=float(editable[name]["value"]))
            low, high = meta.get("low"), meta.get("high")
            if low is not None and high is not None and high > low and math.isfinite(low) and math.isfinite(high):
                tk.Scale(frame, from_=low, to=high, resolution=step(low, high), variable=value,
                         orient="horizontal", length=280).grid(row=row, column=1, sticky="ew")
            else:
                ttk.Entry(frame, textvariable=value, width=14).grid(row=row, column=1, sticky="w")
            controls[name], applied[name] = value, value.get()
            row += 1
        for name in sorted((set(fixed) - set(editable)) & set(declared)):
            ttk.Label(frame, text=f"{name} = {fixed[name]['value']}  (needs rebuild: change it in OMEdit and Simulate)",
                      foreground="gray").grid(row=row, column=0, columnspan=2, sticky="w")
            row += 1
        apply_button.grid(row=row, column=0, columnspan=2, sticky="ew", pady=(10, 4))
        ttk.Label(frame, textvariable=status, wraplength=480).grid(row=row + 1, column=0, columnspan=2, sticky="w")
        status.set("Adjust, then Apply. Parameters without declared min/max get a number field.")

    def apply():
        changed = {name: var.get() for name, var in controls.items() if var.get() != applied[name]}
        if not changed:
            status.set("Nothing changed.")
            return
        status.set("Re-simulating…")

        def action():
            message = call("resimulate", className=model, variables=changed)
            return message, top_level(model, True)

        def done(result):
            message, now = result
            ok = [n for n, v in changed.items() if n in now and math.isclose(float(now[n]["value"]), v, rel_tol=1e-9, abs_tol=1e-12)]
            missed = [n for n in changed if n not in ok]
            for n in ok:
                applied[n] = changed[n]
            report = f"Applied {', '.join(ok)}." if ok else ""
            if missed:
                report += f" NOT applied: {', '.join(missed)}."
            report += " Effects of geometry folded at compile time (e.g. MultiBody FixedRotation) cannot be confirmed here."
            first = message.strip().splitlines()[0] if message.strip() else ""
            status.set(f"{report}\nOMEdit: {first}\nPress Play in OMEdit.")

        run(action, done)

    apply_button = ttk.Button(frame, text="Apply and re-simulate", command=apply)
    run(lambda: (top_level(model, True), top_level(model, False), declarations(model)), build)
    root.protocol("WM_DELETE_WINDOW", lambda: (worker.shutdown(wait=False), root.destroy()))
    root.mainloop()


if __name__ == "__main__":
    main()
