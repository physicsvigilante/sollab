# Sollab experiment 4: JSXGraph + OpenModelica

**Status: runnable integration candidate, not yet validated with real OMC or native JSXGraph in this sandbox.** No repository changes. The browser has no analytical physics fallback.

## Run on Windows (Python 3.10+ and OpenModelica with MSL 4.x)

Extract the ZIP. Open PowerShell in the extracted `sollab-omc-jsxgraph` folder.

```powershell
py -3 server.py --smoke
py -3 server.py
```

The first command runs three genuine OpenModelica simulations and checks their trajectories, force, and acceleration against a separate analytical test oracle. The second opens the local workbench at http://127.0.0.1:8765/ (if it does not open, enter that address in your browser). Keep the terminal running. Ctrl+C stops the server. If `py` is not available, use `python` instead. If OMC is installed outside PATH or OPENMODELICAHOME, supply the real installed executable:

```powershell
py -3 server.py --omc "C:\Program Files\OpenModelica1.27.1-64bit\bin\omc.exe" --smoke
py -3 server.py --omc "C:\Program Files\OpenModelica1.27.1-64bit\bin\omc.exe"
```

The paths above are examples only; use the actual location. The server requires the native compiler/toolchain and Modelica Standard Library 4.x to be correctly installed. Check OMC diagnostics in the UI if a simulation fails. `--port 8766` selects a different local port if needed. Linux/macOS: `python3 server.py` with an appropriate local OMC installation.

The viewer loads pinned JSXGraph from jsDelivr. To use an installed offline copy instead, place `jsxgraphcore.js` and `jsxgraph.css` from the JSXGraph 1.12.2 distribution in a `vendor` folder next to `server.py`. If JSXGraph is absent, the labeled SVG fallback renders OMC results; **there is no alternative physics solver**. The native JSXGraph path has not been exercised here.

## Use

1. Initially wait for OMC results; click Run.
2. Drag C (6 kg) from the rack to the moving carrier, then back or to the free-end carrier. Green dots are attachment points. You can also use the selectors.
3. Each edit regenerates Modelica connections and calls OMC. Results stay blank until the new run succeeds. Replay does not invoke OMC.
4. Expand Generated Modelica model and OMC diagnostics to inspect the exact generated source and solver log. The status shows the OMC version and total request solve latency (includes compilation, execution, parsing, and possible wait for earlier request).

## Architecture and model scope

- `IdealPulley.mo`: one reusable ideal constraint, two upward-axis translational flanges. `freeEnd.s = -2*moving.s`; `moving.f = 2*freeEnd.f`. Tension is `-freeEnd.f`. These equations enforce both inextensibility and virtual power balance. Three fixed pulleys redirect the rope visually; their ideal massless dynamics introduce no further degrees of freedom.
- `server.py`: validates data, generates actual `connect()` statements to one of three ports, uses MSL `Mass`, `ConstantForce` and `Fixed`, invokes `omc run.mos` in a fresh temp directory and reads native CSV. No handwritten dynamical integration. Each request currently translates and compiles again, including mass changes. No caching, executable overrides, or persistent OMC process yet.
- `model.js`/`geometry.js`: attachment editing, sums of masses, drawing geometry, rope tangent and arc calculations. Both carrier displacements come from OMC CSV in playback. The only physics-like expression retained in geometry is the ideal geometric constraint used by the offline layout compiler to check allowable travel; it does not generate simulation trajectories.
- `viewer.js`: asynchronous requests, playback interpolation, native JSXGraph construction and explicitly labeled SVG fallback. Clearing old results on edit prevents stale animation from being presented as new physics.
- `workbench.html`: assembled front end, served by server; do not open it directly as a standalone file. Rebuild with `python build.py` after changing source modules.

Two permanent carriers are 0.5 kg each. There are three removable masses with 0.5–10 kg values; rack is fixed, both axes positive up in Modelica; the UI displays the free-end acceleration positive down. All edits start a new experiment from rest, not a physical mid-motion reconnection. Travel is clipped for display using returned samples (not a collision event). No friction, slack, pulley inertia, rope elasticity, arbitrary routing, extra movable pulleys or other topologies. The fixed routing and two-leg ratio are not derived from arbitrary visual geometry. The reusable geometry code has not yet been replaced with native JSXGraph tangent constructions.

## Verified in this environment

- `python test_bridge.py`: 6 tests passed; all 27 attachment topologies, 16,227 synthetic CSV rows, malformed inputs and missing solver, CSV cropping, mocked subprocess transport. **Not OMC execution.**
- `python browser_test.py`: passed with offline SVG fallback and a test-only fetch bridge (sandbox blocks browser loopback navigation). Real HTTP missing-solver response checked; drag-and-drop and playback tested using explicitly labeled synthetic CSV. Requires Playwright and Chromium; not a runtime dependency.
- `python server.py --smoke`: blocked because `omc` is absent. A real smoke test is included to check the Modelica implementation on your installed runtime. Native JSXGraph package downloads are also blocked here.
- No performance conclusions. First real smoke test and native browser checks remain necessary before any comparison to OMEdit/Rerun or integration into Sollab main.
