# Live Viewer acceptance | Milestone A

**Accepted for local integration and verified on the installed viewer.** The final pass used the library class directly in Live Viewer 0.5.1-overlays. No temporary Modelica wrapper is required. OMEdit playback, public connectivity and sustained frame rates remain outside scope.

## Scope and evidence

The isolated worktree on research/thermal-fluid-a matched the [offline qualification](QUALIFICATION.md) source hashes. The loopback server used a byte-identical copy of 12 viewer, shared and static files, a private build cache, SOLLAB_REPO set to the candidate worktree and no file watcher. Its local MCP status showed one browser client, the candidate library path, matching disk and OMC fingerprints, Modelica 4.1.0 and PlanarMechanics 1.7.0. A separate incognito WebGL tab was used. The test tab was closed and the isolated server shut down with no remaining listeners on 18940 or 18941.

All 11 examples acknowledged complete float64 scenes, accepted play and pause, advanced their clocks and returned run-matched snapshots. The [33 values](live-metrics.json) are one selected variable per model at start, an interior time and the endpoint. All matched the archived MAT samples. The 10 transient models showed movement or colour changes. Insulation is steady and correctly gave identical images. The ignored results/liveIntegrated/final directory in the qualification worktree contains the browser evidence. The same worktree retains the earlier results/liveA pass separately.

The generic 20-count RGB-change heuristic missed the low-contrast Hammer wave. The observed change in the red channel across the bar at 15 ms correlated 0.974 with horizontal position and exceeded 12 counts at the outlet. The final image matched the original after cancellation. A signed pressure readout makes the small signal easier to interpret. In the earlier interaction checks, with closure times 5, 40 and 60 ms, warm parameter edits gave outlet changes of -50, 0 and -16.667 kPa at 81 ms. Each received an incremental browser acknowledgement. The Live Viewer test compared selected times. The independent offline run checked the complete field.

## Earlier interaction tests

- Calorimetry reloaded from cache. Increasing waterStart from 313.15 to 323.15 K changed the final liquid fraction from 0.943114 to 1. The measured fill heights were 204 and 216 pixels. At 78.174479392 s the pre and post selectors addressed the same rows as explicit indices 159 and 160.
- Drainage loss, piston load and branch gauge load all accepted warm changes with verified values and refreshed frames. With gaugeLoad = 6.7943 J at 2 s, the plain rod had delivered 6.79960 J and the branched path 5.61875 J. The browser gauges and HUD agreed with those values.
- For small apparatus, use a stationary side view with zoom. The default Rise case was tiny at fit. A factor of 9 worked at the tested aspect ratio. Use a smaller zoom after changing dimensions. A factor of 2.4 cropped the taller test vessel, while 1.4 kept both wetting cases in frame. Check the whole vessel after changing scale.

## Integrated capillary controls

Load Sollab.Examples.ThermalFluid.Rise using viewer_load with stopTime 60, stepSize 0.01 and tolerance 1e-9 for the slow settling cases. Use viewer_camera with a stationary side view and zoom 1.4 at the tested aspect ratio. A suitable viewer_set_params request is

~~~json
{"variables":{"radius":0.0002,"sigma":0.075,"gravity":10,"theta":0,"density":1000,"pickup":0.75,"viscosity":0.0011}}
~~~

Use SI units and radians. Change theta to 1.0471975511965976 for the second case. For the third case restore theta to zero and set density to 1200. Send the complete parameter set for each comparison. The tube's entrance length follows radius by default. Query tube.h for the current height and tube.equilibrium for the static reference.

| Contact angle | Density (kg/m3) | Settled height (mm) | Measured fill (pixels) |
|---|---:|---:|---:|
| 0 degrees | 1000 | 75 | 116 |
| 60 degrees | 1000 | 37.5 | 58 |
| 0 degrees | 1200 | 62.5 | 97 |

All seven controls were discovered and verified at runtime. All three updates retained the compiled model generation and returned incremental browser acknowledgements with new run IDs. Heights agreed with the static formula within 2 micrometres. Pixel counts depend on viewport and zoom. These tests concern a uniform tube, with no contact-angle junction.

## Installation check

The installed 0.5.1-overlays service loaded the integrated library from main with matching disk and compiler fingerprints. A fresh WebGL client on the local MCP service repeated all 11 playback checks and 33 numerical comparisons against the archived native results. The pressure-wave colour test gave a correlation of 0.974. The three incremental Rise updates reproduced the heights and pixel counts above without recompiling.

At 900 s, Calorimetry with waterStart of 313.15 K gave a liquid fraction of 0.943114 and water at 273.15 K. Changing waterStart to 323.15 K melted all the ice and left the water at 278.309 K. These checks cover the local service only.
