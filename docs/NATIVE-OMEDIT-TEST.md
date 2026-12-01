# M1 — native OMEdit investigation

Goal: measure what native OpenModelica provides before building enhancements. This is an executable investigation protocol, not completed test evidence.

## Environment and isolation

Use a separate local checkout/worktree (never overwrite uncommitted work). Discover the owner's existing OMC installation and the matching OMEdit executable; verify OMC/OMEdit versions, OS, graphics backend, MSL/ModelicaServices versions and exact source revisions. Intended baseline is OMC 1.27.1 and MSL 4.1.0. Avoid changing other projects' installations or package versions; isolate any new library dependencies. Do not publish private filesystem paths or screenshots containing sensitive data. Use native .mo/.mos and existing assets. Do not build another renderer or solver.

Read the [version-matched OMEdit guide](https://openmodelica.org/doc/OpenModelicaUsersGuide/v1.27.1/omedit.html) and [release notes](https://openmodelica.org/doc/OpenModelicaUsersGuide/v1.27.1/githubreleases.html). 1.27.1 release notes describe re-simulation of compiled artifacts without model source/recompilation; test that on the actual installation. Do not assume newer development-build graphics capabilities.

## A. Replay and render baseline

Use sources pinned in [CAPABILITIES](CAPABILITIES.md). Load model packages in dependency order, use each experiment's simulation settings and first reproduce its numeric results. Use actual OMEdit **Simulate with Animation**; then separately try opening the matching MAT and visual XML pair from a command-line run (+d=visxml). Capture actual GUI screenshots or short recordings. Record a test even if it fails.

| ID | Model / task | Required observation |
|---|---|---|
| A1 | Unmodified MSL pendulum/double pendulum and one spatial multibody example | Automatic body/joint rendering, world orientation, motion vs result variables |
| A2 | Experiment 04 NativePendulum | Open and replay native outputs; side/top/isometric views; seek, pause, restart, speed |
| A3 | Experiment 05 VisibleStickSlip | Changing spring length, force arrow direction/scale, event jumps, body alignment |
| A4 | Experiment 05 GearProbe | Actual gear shape vs documented/source fallback; capture error messages |
| A5 | Experiment 09 Tackle variants n=1,2,3 | Rope joins and rotation markers, moving group, geometric approximation, no shape-specific browser code |
| A6 | Experiment 10 CompoundAtwood and swapped masses | Two independent ropes and consistent motion; compare native tensions and numeric traces |
| A7 | Experiments 13/14 incline and moving wedge | Oblique geometry, visual alignment and motion vs model variables |
| A8 | MSL visualizer examples plus minimal shape/vector/surface probe only if missing | Position, orientation, dynamic dimensions/color, transparency, labels/trails where supported; distinguish authored vs renderer-controlled |
| A9 | Existing DynamicSelect examples | Schematic (2D diagram) animation, text/color/position support and relation to 3D animation |
| A10 | Native plots and animation | Plot displacement, force, energy as available; time navigation, whether simultaneous viewing/synchronization works |
| A11 | Native thermal / piston / fluid visual examples or tiny Modelica-only adapters | Color / moving boundary / liquid-level driven by physical variables; no custom frontend |

Do not mark GUI checks passed based on a successful compilation, exported XML or screenshots from another viewer. Test visual-off control where appropriate. Compare selected times to native variables; check dimensions and units, physical sign and geometry, events including duplicate time samples. Log unsupported types and malformed artifact behavior. A rendering discrepancy is not automatically a physical discrepancy.

## B. Editing, manipulation and latency

Distinguish replay, changing appearance, pre-run model editing, parameter re-simulation, live input/state changes and structural changes. Start from the same simple pendulum or spring system and one pulley model.

| ID | Task | Observation |
|---|---|---|
| B1 | Change mass/stiffness/initial conditions through normal OMEdit UI | Which parameters are editable; rerun behavior and correct trajectory |
| B2 | Re-simulate using compiled artifacts | Whether translation/compilation is skipped; compare cold/warm timing |
| B3 | Drag component in schematic and edit connection; add/delete component | Difference between diagram placement, physical coordinate and connectivity; recompile requirement |
| B4 | Try picking/dragging a physical mass in 3D animation | Camera/selection vs actual physical state changes. Do not assume picking edits state. |
| B5 | Export supported Model Exchange FMU with visualization XML and run native animation | Versions, native solver choices, live stepping, restart |
| B6 | Documented Modelica_DeviceDrivers input example | Keyboard/joystick/mouse only where supported; input changes must affect actual solved state; no fake playback |
| B7 | Native interactive simulation with OPC UA on loopback | Synchronous/asynchronous operation; safe writes to supported input/state/tunable parameter, resulting numerical trajectory |
| B8 | Native editing/scripting API | Coordinate with existing native-model-edit-discovery branch; use actual API evidence, not redundant source generation |
| B9 | Reopen and launch previously generated animation | Exact manual and scriptable operations, artifact requirements, process startup |
| B10 | Compare with existing browser viewers | Same source/configuration and equivalent tasks; record authoring effort, compile/run/export/open time, parameter-change and structural-edit time; note which tasks not comparable |

Do not expose interactive endpoints publicly. Do not install unreviewed native drivers or open unknown binaries. A live input to a deliberately instrumented model is not generic 3D drag-and-drop or live topology change.

## C. Evidence and deliverable

For every test log source commit, model class, environment, exact steps, settings, native numerical output/artifact locations, observed behavior, timing (cold/warm, multiple trials where practical), independent checks, failures and screenshots. Record added Modelica lines, per-model visualization code and manual actions. Use PASS / PARTIAL / FAILED / UNSUPPORTED / NOT-TESTED; label source-only/documented findings separately. Report both user experience and scientific correctness. GUI steps requiring owner interaction are marked pending, with explicit instructions; do not fabricate observations.

Deliver a reproducible results folder and findings matrix, prioritizing A1–A7 and B1–B4 first, then extend the matrix. Do not require new infrastructure to complete every optional test. Publish sanitized findings in a distinct lab branch after coordinating with other active work; no changes to main, existing branches or other projects.

Conclude: what can be reused unchanged; what Modelica-only components would help; what could use native APIs; what truly requires a frontend or upstream OMEdit change. No production architecture commitment yet.
