# Sollab experiment: reconfigurable pulley + spring workbench

**Status:** incremental experiment on the previously published pulley workbench (`9da24ad55495f4a95398cea9949f96f01be110f8`). The owner reported local verification of that predecessor; no local logs or fixes were published to its branch. This extension still requires real OMC and native JSXGraph verification. No analytical production fallback.

## Why this experiment

The original workbench moves masses between carriers. Now one additional physical component can be added, reconnected, removed and parameterized using data alone. Use the native MSL `Modelica.Mechanics.Translational.Components.Spring`, not a second solver. The geometry adapter remains narrow; the existing rope geometry implementation is unchanged. The purpose is a practical composability probe, not a general-purpose editor.

## Run locally (Windows; Python 3.10+, OMC with MSL 4.x)

From this experiment directory:

```powershell
$omc = 'C:\path\to\OpenModelica\bin\omc.exe'
py -3 server.py --omc $omc --smoke
py -3 server.py --omc $omc
```

The smoke test runs nine actual OMC cases (three mass-only arrangements and six spring cases) and compares each trajectory, force, deflection and energy against an independent test oracle. The second command serves the workbench at http://127.0.0.1:8765/; Ctrl+C stops the server. `--port` selects another port. Supply your actual OMC path if different. Linux/macOS: `python3 server.py --omc /path/to/omc`.

Use pinned JSXGraph 1.12.2 assets: `vendor/jsxgraphcore.js` and `vendor/jsxgraph.css` if available; otherwise the page uses the pinned jsDelivr CDN. With neither, the explicitly labeled SVG fallback renders native OMC results; this is **not** native JSXGraph verification. No alternative physics solver is available. Rebuild generated `workbench.html` with `python build.py` after editing JS or HTML sources.

## Try it

1. Start with the spring removed. Drag masses between the movable carrier, free rope end and rack, or use the selectors.
2. Under **Spring module**, choose **Movable carrier**. The spring connects between the fixed floor and that carrier, initially relaxed. Change stiffness (1–200 N/m). Press Run to see the returned motion.
3. Reconnect the same spring to **Rope-end carrier**. No fresh source code from the LLM is required. The spring affects the generalized coordinate differently because the free end moves twice as far in the opposite direction.
4. Select **Remove spring** to recover the original system. Each physical change makes a new OMC request and resets to rest; playback/rewind do not call OMC. The spring uses a selector, not drag-and-drop; masses retain the original drag interaction.
5. Inspect Model data, Generated Modelica model and OMC diagnostics. Spring force (upward positive), signed deflection (extension positive) and energy are native OMC outputs, not JS predictions.

Example request (also see `PulleyExperiment.example.mo`):

```json
{"blocks":[{"id":"A","mass":3,"attachment":"moving"},{"id":"B","mass":2,"attachment":"free"},{"id":"C","mass":6,"attachment":"rack"}],"spring":{"attachment":"moving","stiffness":60}}
```

Changing only `spring.attachment` to `free` or `off` changes/removes the actual Modelica component and connection. The optional `spring` property defaults to `off` for earlier request data. Responses now include three new spring columns and echoed spring configuration.

## Scientific model and limits

- The predecessor's ideal pulley constraint is unchanged: `qFree=-2*qMoving`, `moving.f=2*freeEnd.f`, `tension=-freeEnd.f`, both axes positive up. Three fixed pulleys redirect the rope visually. Permanent carriers are 0.5 kg each. Removable masses use native MSL `Mass` and `ConstantForce` components and actual `connect()` statements. The rack is fixed; parked masses do not participate in motion.
- The spring uses MSL `Spring(c=k_spring,s_rel0=0)` between the existing `Fixed` connector and the selected carrier. Coordinates are deviations from the initial positions, so zero relative displacement corresponds to the spring's relaxed physical length in the drawing. The offset bracket is schematic, rigid and massless; no bending or extra torque is modeled. The output force exerted on the carrier is `-spring.flange_b.f`; energy is `0.5*k_spring*springDeflection^2` evaluated by Modelica. Production Python checks the returned values for consistency and never integrates dynamics.
- With the same masses, a spring on the free end contributes four times the generalized stiffness of the same spring on the movable side. This follows from the constraint and is tested by the independent oracle, not coded into the production solver.
- The only supported physical structure is the existing ideal rope with two carriers and one optional grounded linear spring. No arbitrary rope routing, multiple springs, damping, slack dynamics, spring preload, collision, pulley inertia or live reattachment impulses. Every edit restarts from rest; the drawing clips playback at existing display travel limits. Negative/nonpositive tension at ANY returned sample causes a clear rejection of the entire three-second run, even if after display clipping. Sampled checks cannot prove that tension stays positive between samples. This is a conservative limitation rather than simulation of slack.
- Geometry code is shared across spring placement, with a fixed collection of JSXGraph dependent segments and a matching labeled SVG fallback. Spring drawing geometry does not solve physics. Some existing pulley tangent calculations remain custom; native tangent substitution is still to be investigated.
- Recompiles on each edit, no caching or persistent compiler yet. Measure actual latency first. User's local verification of the earlier workbench does not establish the correctness of this extension.

## Verification commands

```powershell
py -3 test_bridge.py
node test_geometry.js
py -3 browser_test.py
py -3 server.py --omc $omc --smoke
```

`browser_test.py` is the existing sandbox-oriented test, uses synthetic CSV and explicitly labeled SVG fallback; its Chromium path is Linux-specific. Real native end-to-end browser test is optional and separate (requires Playwright and Chromium or the path of an installed Chrome/Edge):

```powershell
py -3 native_browser_test.py --omc $omc
```

`--browser` may supply a local Chrome or Edge executable. This test intentionally fails if the actual JSXGraph library is unavailable. It exercises spring add/reconnect/remove, stiffness edits, time scrubbing, a mass reattachment via selector, and checks actual OMC responses against the oracle. No mocks or analytical dynamics in that test's server. Actual native execution was not available in the authoring environment.

## Next decision

If the local real tests pass, measure edit-to-result latency and compare native OMEdit and Rerun using the same physical configuration. Then decide whether a second independently attachable spring/damper or a different pulley topology offers the highest-value composability probe. Avoid creating a generalized editor or duplicating native Modelica capabilities until the evidence justifies it.
