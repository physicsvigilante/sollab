# Native OMEdit MCP on Windows

Tested the installed OpenModelica 1.27.1 on Windows with MSL and ModelicaServices 4.1.0 and the isolated PlanarMechanics 1.7.0 checkout at `8cfd91913caf663ee4b7918790165a266f477f95`. [OpenModelica MCP source](https://github.com/OpenModelica/OpenModelica/tree/v1.27.1/OMEdit/OMEditLIB/MCP)

## Setup and protocol

OMEdit stores its INI in `%APPDATA%\openmodelica\omedit.ini`. Back up the existing file, append this section and restart OMEdit once. The existing INI bytes were preserved. The live listener bound to `127.0.0.1:3000`, initialization returned `OMEdit` server version `1.0.0` and protocol `2025-11-25`, and a POST to `/mcp/admin` returned HTTP 404. OMEdit was left running.

```ini
[modelContextProtocol]
enabled=true
enableAdminTools=false
port=3000
```

Register the live `http://localhost:3000/mcp` in Codex configuration as follows. The existing Codex user configuration was backed up before adding the table. This chat used approved direct HTTP requests from Codex. A fresh Codex-managed registration handshake remains unverified. The raw endpoint replies with `Invalid request ID` to a standard `notifications/initialized` message without an ID. The dispatcher checks the ID before checking the method. HTTP returned 200, and subsequent direct request/response calls worked. Check client initialization behavior before treating this as a connection blocker. [Codex MCP configuration](https://developers.openai.com/codex/mcp) · [OMEdit dispatcher](https://github.com/OpenModelica/OpenModelica/blob/v1.27.1/OMEdit/OMEditLIB/MCP/MCPServer.cpp#L467-L519)

```toml
[mcp_servers.omedit]
url = "http://localhost:3000/mcp"
tool_timeout_sec = 120
```

## Live catalog and PlanarMechanics test

`tools/list` returned 35 tools:

- Classes and source: `getClassNames`, `getSourceCode`, `getTotalModel`, `setSourceCode`, `createClass`, `activeModel`, `checkModel`.
- Components and connections: `addComponent`, `deleteComponent`, `listComponents`, `setElementModifierValue`, `listComponentParameters`, `getComponentPlacement`, `setComponentPlacement`, `addConnection`, `removeConnection`, `listConnections`, `listConnectors`, `setConnectionPlacement`.
- Diagram and icon: `classDiagram`, `iconDiagram`, `addRectangle`, `addEllipse`, `addLine`, `addPolygon`, `addText`, `listShapes`, `removeShape`, `getCoordinateSystem`, `setCoordinateSystem`.
- Simulation and plots: `getSimulationResultVariables`, `simulate`, `resimulate`, `showPlot`, `plot`.

1. Load the pinned `PlanarMechanics/package.mo` through OMEdit. The live catalog has no package-load or save tool. `getClassNames` for `PlanarMechanics.Examples` returned the examples from the active session.
2. Call `createClass` for a fresh model. Use `addComponent` for the world, support, pivot, rod and bob, supplying diagram coordinates. OMEdit inserted `inner` for `planarWorld` using the component's default prefix. Use `setElementModifierValue` for `rod.r`, `bob.m`, `bob.I`, and the pivot's `phi.start`, `phi.fixed`, `w.start` and `w.fixed`. The MCP source export confirmed all modifiers. Use `addConnection` for the three connections shown in the saved [probe model](SollabMCPPendulumProbe.mo).
3. `listConnections` and `getSourceCode` confirmed the graph. `checkModel` and `simulate` succeeded while the model was unsaved. The source initially had `bob.m=1.2` kg. `getSimulationResultVariables` marked it editable. `resimulate` with `variables={"bob.m":1.8}` succeeded and the result variable showed 1.8 kg. A repeat at 1.7 kg succeeded with the executable SHA-256 and modification timestamp unchanged. This checks native compilation reuse and reported parameter values. The two trajectories were not independently compared for this probe.
4. The plain MCP simulation produced no `_visual.xml` and did not open an animation tab. Update the source mass to 1.7 kg through MCP, then use GUI **Simulation → Simulate with Animation**. OMEdit prompted to save the new class. After saving, it opened the native MAT/XML animation with the default Side camera. **Play** advanced the bob from one side of the pivot to the other. The animated run's MAT file recorded a mass of 1.7 kg and a pivot angle from 0.500 to −0.499 rad over 1 s. The source uses library visualizers. The matching result and scene files are in the local ignored `results/` directory.

For a direct request, send a JSON-RPC 2.0 POST to `/mcp`, for example `{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"checkModel","arguments":{"className":"SollabMCPPendulumProbe"}}}`. The result is under `result.content`; check `result.isError`. PowerShell parsing of the raw tool catalog may need `ConvertFrom-Json -AsHashtable` because the schema contains an empty key under `patternProperties`.

## Scope of an upstream extension

| Existing function | Source behavior | What exposing it would take |
| --- | --- | --- |
| `openAnimationFile()` | Public method. Loads the result with matching visual XML, enables playback controls, and defaults MAT files to Side view. Returns void even if the load fails. | Small UI integration. Resolve a specific simulation result and animation tab. Return explicit success or failure and report a missing scene. Prefer a known simulation result over accepting arbitrary paths and formats. |
| `cameraPositionSide()` | Protected method. Sets an OpenSceneGraph manipulator matrix using the distance to the origin. | Small. Use the public `setPerspective` slot and keep the toolbar selector in sync. Target an initialized animation tab. Camera fitting and panning are separate from the preset. |
| `playSlotFunction()` | Public slot. Clears pause on the visualization time manager. | Small. Validate that the chosen tab has a loaded visualization. Play and pause can use the existing slots. |
| `simulateWithAnimation()` | Validates edited model text and calls `directSimulate` with animation enabled. The success callback opens a MAT animation tab. | More involved. Add an animation option to the existing MCP simulation path so it keeps the build-only step, external-function checks, completion handling, and concurrent-run guard. Pass the animation settings through to the existing success callback. Test the behavior when OMEdit is built without OpenSceneGraph. |

[Animation implementation](https://github.com/OpenModelica/OpenModelica/blob/v1.27.1/OMEdit/OMEditLIB/Animation/AbstractAnimationWindow.cpp#L118-L155) · [Camera method](https://github.com/OpenModelica/OpenModelica/blob/v1.27.1/OMEdit/OMEditLIB/Animation/AbstractAnimationWindow.cpp#L473-L486) · [Playback slots](https://github.com/OpenModelica/OpenModelica/blob/v1.27.1/OMEdit/OMEditLIB/Animation/AbstractAnimationWindow.cpp#L608-L623) · [Main window simulation](https://github.com/OpenModelica/OpenModelica/blob/v1.27.1/OMEdit/OMEditLIB/MainWindow.cpp#L1142-L1155) · [Result callback](https://github.com/OpenModelica/OpenModelica/blob/v1.27.1/OMEdit/OMEditLIB/Simulation/SimulationDialog.cpp#L1979-L1993) · [MCP simulation handler](https://github.com/OpenModelica/OpenModelica/blob/v1.27.1/OMEdit/OMEditLIB/MCP/MCPToolsSimulation.cpp#L366-L459)

## T3 handoff

Reuse native MCP for graph edits, checking, simulation and parameter resimulation. On this release, a desktop agent can finish the animation workflow with the existing OMEdit command and Play. An upstream change to the native server is a bounded path to covering those last operations without a separate automation service. Verify native Codex tool discovery on a fresh session and reproduce the notification behavior before proposing a transport fix. No OpenModelica source or build changes were made.
