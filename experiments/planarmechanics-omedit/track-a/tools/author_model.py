"""Author a PlanarMechanics model in a running OMEdit purely through its native MCP tools.

Usage: python -I author_model.py SPEC.json [--url http://127.0.0.1:3001/mcp]

SPEC.json:
  {"name": "SollabSlider",
   "components": [{"name": "support", "class": "PlanarMechanics.Parts.Fixed",
                   "x": -80, "y": 0, "rotation": 0, "mods": {"r": "{0,0}"}}, ...],
   "connections": [["support.frame", "slider.frame_a"], ...],
   "experiment": "StartTime = 0, StopTime = 6, Interval = 0.01, Tolerance = 1e-09"}  (optional)

Every step is a documented MCP tool call; a failed call aborts with its message.
The model is left unsaved inside OMEdit (MCP simulate handles unsaved classes).
"""
import json
import sys
import time
import urllib.request

args = sys.argv[1:]
url = "http://127.0.0.1:3001/mcp"
if "--url" in args:
    i = args.index("--url")
    url = args[i + 1]
    del args[i:i + 2]
spec = json.load(open(args[0], encoding="utf-8"))
_id = 0


def call(tool, **arguments):
    global _id
    _id += 1
    body = json.dumps({"jsonrpc": "2.0", "id": _id, "method": "tools/call",
                       "params": {"name": tool, "arguments": arguments}}).encode()
    req = urllib.request.Request(url, body, {"Content-Type": "application/json"})
    reply = json.loads(urllib.request.urlopen(req, timeout=600).read())
    result = reply.get("result", {})
    text = "\n".join(c.get("text", "") for c in result.get("content", []))
    if "error" in reply or result.get("isError"):
        sys.exit(f"{tool}({arguments}) failed: {reply.get('error') or text}")
    return text


name = spec["name"]
call("createClass", className=name)
for c in spec["components"]:
    call("addComponent", className=name, componentClassName=c["class"], componentName=c["name"],
         x=c["x"], y=c["y"], width=c.get("width", 20), height=c.get("height", 20),
         rotation=c.get("rotation", 0))
    for modifier, value in c.get("mods", {}).items():
        call("setElementModifierValue", className=name, component=c["name"], modifier=modifier, value=str(value))
for a, b in spec["connections"]:
    call("addConnection", className=name, first=a, second=b)
print(call("checkModel", className=name))   # also completes the class text incl. the uses annotation
if spec.get("experiment"):
    # e.g. "StartTime = 0, StopTime = 6, Interval = 0.01, Tolerance = 1e-09"
    old = 'uses(PlanarMechanics(version = "1.7.0")));'
    # OMEdit refreshes the class text asynchronously after diagram edits; wait until the uses annotation shows up.
    for _ in range(20):
        if old in call("getSourceCode", className=name):
            break
        time.sleep(0.5)
    else:
        sys.exit("class text still has no uses annotation after 10 s; cannot add the experiment annotation")
    call("editSourceCode", className=name, edits=[{
        "oldText": old,
        "newText": 'uses(PlanarMechanics(version = "1.7.0")),\n    experiment(' + spec["experiment"] + '));'}])
