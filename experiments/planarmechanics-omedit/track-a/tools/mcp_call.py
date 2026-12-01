"""Minimal JSON-RPC client for an OMEdit MCP endpoint.

Usage: python -I mcp_call.py [--url URL] TOOL '{"json":"arguments"}'
       python -I mcp_call.py [--url URL] --method initialize|tools/list
Default URL is the isolated 1.28-dev instance on port 3001.
"""
import json
import sys
import urllib.request

url = "http://127.0.0.1:3001/mcp"
args = sys.argv[1:]
if args[:1] == ["--url"]:
    url, args = args[1], args[2:]

if args[:1] == ["--method"]:
    method, params = args[1], json.loads(args[2]) if len(args) > 2 else {}
else:
    method = "tools/call"
    params = {"name": args[0], "arguments": json.loads(args[1]) if len(args) > 1 else {}}

body = json.dumps({"jsonrpc": "2.0", "id": 1, "method": method, "params": params}).encode()
req = urllib.request.Request(url, body, {"Content-Type": "application/json",
                                         "Accept": "application/json, text/event-stream"})
with urllib.request.urlopen(req, timeout=600) as r:
    reply = json.loads(r.read() or b"{}")
if "result" in reply and "content" in reply["result"]:
    for c in reply["result"]["content"]:
        print(c.get("text", c) if isinstance(c, dict) else c)
    if reply["result"].get("isError"):
        sys.exit(2)
else:
    print(json.dumps(reply, indent=1)[:20000])
