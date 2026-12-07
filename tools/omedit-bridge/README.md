# OMEdit animation bridge and sollab-animation MCP

This gives an LLM direct observation and control of OMEdit's native 3D animation (frames, clock, camera, visibility). Parameter changes and precomputed cases update the animation in place. OMEdit is **not modified or rebuilt**.

| Part | What it is |
|---|---|
| `plugin/bridge.cpp` → `plugins/generic/sollabbridge.dll` | A Qt generic plugin loaded into stock OMEdit 1.28.0-dev-2213 by environment variables set only for that process. It serves JSON on `127.0.0.1:P+20` (`POST /api`, `GET /status`) |
| `sollab_animation_mcp.py` | An MCP server (Streamable HTTP, standard library only) on `127.0.0.1:P+30/mcp`. It combines OMEdit's own MCP (`simulate`, `resimulate`, results; reused unchanged) with the bridge |
| `build.py` | Reproducible build: the bundled g++ 16.1 plus the pinned MSYS2 Qt 6.11.0 packages (SHA-256 checked; their DLLs are byte-identical to OMEdit's) |
| `qualify.py` | The qualification suite (fixtures in `fixtures/`). It runs in a disposable profile only and writes `qualification/report.{json,md}` |
| `launch-omedit-1.28-dev.ps1` | Starts the pinned OMEdit in an isolated profile; `-Bridge` loads the plugin from this folder and starts the MCP server |
| `explore_latency.py` | Slider-to-render latency benchmark of `animation_preview` |
| `../param_panel.py` | The generic parameter panel (Live, Preview and Cached modes, structural rebuild, camera follow), built on these tools |

**Local installation** (OpenModelica 1.28.0-dev-2213, profiles, Qt build cache) lives in `sollab-tools` next to the `sollab-viewer` folder, or `%SOLLAB_TOOLS%`. `SOLLAB_OMHOME` overrides the OpenModelica location (as in `tools/native_toolchain.py`). Built files (`plugins/`, `qualification/`) are not versioned.

`P` is the profile's OMEdit MCP port. In the owner's session that gives OMEdit MCP 3001, the bridge on 3021, and sollab-animation on 3031.

## Use

```powershell
python tools/omedit-bridge/build.py                               # once per checkout (about 30 s with the first Qt download)
tools/omedit-bridge/launch-omedit-1.28-dev.ps1 -Bridge [-Smooth]  # OMEdit with the bridge; starts sollab-animation if needed
python tools/param_panel.py [Model] [--preview]                   # the panel, for the investigator
claude mcp add --transport http sollab-animation http://127.0.0.1:3031/mcp   # or any MCP client
```

Without `-Bridge`, OMEdit starts exactly as before.

Typical LLM loop:
1. OMEdit MCP `simulate` (or the owner's "Simulate with Animation").
2. `animation_open`.
3. `animation_layout`.
4. `animation_frame`, `animation_camera`, `animation_follow`, `animation_visibility`.
5. `animation_resimulate {variables}`; the view stays where it was.
6. `animation_preview {variables}` to explore any value as a genuine run; `animation_case(case="baseline")` returns.
7. `animation_cases` and `animation_case` (heavy models) to compare precomputed genuine solutions.

## Tools

| Tool | Does |
|---|---|
| `animation_status` | Build pinning, open windows, case sessions, and `ready` (OMEdit's main window is shown; the bridge answers earlier, while OMEdit is still starting) |
| `animation_open {className}` | Opens the native animation for the current result. No recompilation. The model must be simulated with `-d=visxml` (e.g. `annotation(__OpenModelica_commandLineOptions="-d=visxml")`). Shows OMEdit's Plotting perspective if it is hidden and makes the window the current tab; refused while OMEdit is still starting |
| `animation_close` | Closes the window |
| `animation_state` | Time, start and stop time, playing, speed, repeat, camera (centre, orientation, distance, position), objects, hidden objects, the case shown, and whether the Variable Browser matches it |
| `animation_control` | `time`, `play`, `speed`, `repeat`, `restore` |
| `animation_camera` | `view` (Side, Front, Top, Isometric), `fit`, `orbit [yaw°, pitch°]`, `pan [dx, dy] px`, `zoom` factor, `set {center, orientation, distance}` (an exact round trip) |
| `animation_visibility` | `hide` / `show` by Modelica name or prefix (`port[3]`, `marker`), `showAll`, `list`. An unknown name is an error |
| `animation_layout` | Makes the animation the current tab and maximises it; optionally sizes OMEdit's main window or lowers it behind other windows (do this at once for disposable instances) |
| `animation_follow` | The camera's reference frame. **Stationary** (`stop`); **translating** with a target: `object` (a scene object id or prefix) or `variables` (`[x, y]` or `[x, y, z]` of the shown result, e.g. `com[1..2]` or a planar body `ring.r[1..2]`); **co-rotating** with it: `rotate = true` (the object's own rotation: 3-D shapes, spokes) or `angle` = a result angle variable about `axis` (default `[0, 0, 1]`; a planar body: `angle = "ring.phi"`). `keepOffset` or an explicit `offset`. The camera is attached to the frame, so orbit, pan and zoom made while following are kept, and the view at a given time does not depend on how it was reached. `state.follow` reports `frame`, `active` (false with `error` when the target cannot be resolved). A failed request leaves the current follow unchanged. It follows through seeks, playback, frames, resimulate, previews and cases |
| `animation_frame` | A PNG of the rendered view plus its time, camera and case. `time` gives the frame at that time, then playback returns to where it was. An error, not an empty or squashed image, when the viewer has no size or is a background tab (call `animation_layout`) |
| `animation_resimulate {className, variables}` | OMEdit's own `resimulate`. Time, play state, camera and hidden objects are kept, and the parameters OMEdit now holds are read back |
| `animation_preview {className, variables, frame?, full?}` | **Exact on-demand exploration.** Runs a genuine headless simulation and shows it in place, keeping the view, labelled PREVIEW. Two alternating result slots. `full=true` writes the complete result |
| `animation_cases {className, cases}` | Genuine simulations: the compiled model, headless, in parallel. Compact output. A new set is built aside and replaces the previous one only when every case succeeded (at most 400 per set; names are case-insensitive; `baseline`, `preview*` and `baseline_check` are reserved) |
| `animation_case {className, case}` | Shows a case; `baseline` returns to OMEdit's own result from a case **or a preview** |

## Storage and on-demand exploration (2026-12-07)

**Compact native results.** Every case and preview uses the runtime flags:
- `-variableFilter` = the scene references (array indices folded) plus all top-level variables;
- `-stepSize` = max(the model's interval, 5 ms); event rows are always kept;
- `-single`.

**What that gives:**
- **Interval:** 5 ms, but at least 200 points over the run, never finer than the model's own interval.
- **Size:** `FreeFloatingRingDisc` 12 MB → 0.27 MB per case. Display error measured there: ≤ 0.3 mm or 0.08° against the 1 ms result. That is not a universal bound: very fast dynamics need a finer model interval.
- **Followed point and angle variables** are kept in compact results, so follow continues.
- **Cleanup:** only one case set and two preview slots are kept per model.
- **Full results:** `animation_preview full=true` regenerates a complete result exactly.

**Slider-to-render latency** of `animation_preview` (disposable instance, `explore_latency.py`; median, every step a genuine simulation):

| Model | Frame returned to the LLM | Shown in the window | Simulation | OMEdit `resimulate` |
|---|---|---|---|---|
| FreeFloatingRingDisc | 170 ms | 124 ms | 62 ms | 412 ms |
| FiveFloatingRings | 191 ms | 170 ms | 98 ms | 577 ms |
| TwentyFloatingRings | 867 ms | — | 790 ms | 1.9 s |

For heavy models, `animation_cases` remains the bounded cache.

## Consistency rules (against plausible-wrong output)

- **Default: one consistent state.** `animation_resimulate` uses OMEdit's `resimulate`, so the Variable Browser, plots and animation agree.
  - If OMEdit does not reload the animation itself, the bridge reloads it. This happens when the window was not opened with "Simulate with Animation", or after an MCP `simulate` cleared that flag.
  - The tool fails if the result file was not rewritten.
- **Precomputed cases are explicit.**
  - **Before any case runs:** `animation_cases` first re-runs the baseline headless and requires it to match OMEdit's current result (max relative difference ≤ 1e-10 on every animated channel). Otherwise it refuses.
  - **When running:** a rejected override is an error. Each case gets the model's scene file, checked against its hash, and a manifest records the overrides and all hashes.
  - **When showing a case:** `animation_case` refuses if the model was rebuilt or a case file changed. The window title and every reply name the case and state that OMEdit's Variable Browser and plots still show the baseline.
  - `animation_resimulate` returns to the baseline first.
- **A reload OMEdit refuses fails loudly.** If a result has no `<name>_visual.xml`, OMEdit keeps the old scene and the bridge reports an error, never success.

## Safety model of the plugin

- **Pinning.**
  - **Reached through Qt:** public slots (play, pause, seek, speed, view) and the QML nodes for visibility.
  - **Reached at pinned addresses:** non-slot state, namely the clock (`TimeManager` getters), `updateSceneTime`, the camera state and `openAnimationFile`. The addresses and offsets come from `nm` and disassembly of this exact build.
  - **Allowlist:** pinned access is enabled only if the running executable's SHA-256 is allow-listed (stock `OMEdit.exe`, or the 8-byte-patched `OMEdit-smooth.exe`). Otherwise every op fails closed; this is qualified with a byte-different copy.
- **Threading.** Everything runs on OMEdit's GUI thread, like its own MCP server.
  - The plugin never spins an event loop. Requests run strictly one at a time; one that arrives while OMEdit spins its own loop (the first load of a window) is queued.
  - The MCP server serialises tool calls.
- **Follow.** Qt's `beforeSynchronizing` signal of the viewer's window runs on OMEdit's thread before each frame is assembled, after OMEdit has moved the nodes. The plugin then attaches the camera to the target frame (position p, orientation q; q = 1 when translating): centre = p + q(r_rel), orientation = q·q_rel, the distance as the user left it.
  - p: an object's scene-node `position` (scene coordinates are Modelica world coordinates), or point variables read at the animation time with OMEdit's own `omc_result.dll` (C API; no pinning);
  - q: the node's `rotation` (`rotate`), or an angle variable about an axis (`angle`, `axis`);
  - r_rel and q_rel are recaptured whenever the camera is not what the follow last set (mouse, `animation_camera`), so user moves are kept; otherwise the pose depends only on the target's pose (absolute, no drift; Neon's measurements in `assessments/camera-frames-2026-12-07`).
  - "Not what the follow last set" compares centre and orientation only. Orientation uses a sign-invariant quaternion distance, which is exactly zero for identical poses. A zoom changes only the distance, which the follow never sets.
  - The reported `follow.offset` is the current world offset of the camera centre from the target. A structural rebuild restores the follow from it, so pans and rotations survive.
  - While the target cannot be resolved (for example a result without its variables), the camera stays put. Once it resolves again, the attachment resumes and is not recaptured against the earlier pose. A reload does not count as a user move.

  Nodes are re-found and the reader reopened after every rebuild, so follow continues through reloads.
- **Restore after rebuilds.** Every OMEdit reload deletes and recreates the scene: time returns to the start, playback pauses, visibility is lost and the title is reset.
  - The plugin notices the destruction of the old scene (not a pointer comparison, since the allocator reuses addresses) and restores time, play state, hidden objects and the case label before the next request is answered.
  - While playing, the time is advanced by the elapsed wall time.

## Limits

- **Pinned to OpenModelica v1.28.0-dev-2213.** For a new build, re-derive the addresses (symbols are present: `nm -C OMEdit.exe`) and the three offsets (`playSlotFunction`, `setCameraState`, `getTimeManager`), update the allowlist, and re-run `qualify.py`.
- **The OMEdit share of `resimulate` stays.** OMEdit's Variable Browser reload (about 0.2–0.8 s) is part of every consistent `resimulate`. Only a native OMEdit change (phase 3, deferred) removes it.
- **One case path per model.** If you press OMEdit's own Re-simulate while a precomputed case is shown, OMEdit opens a second window for its result. Return to `baseline` first, or use `animation_resimulate`.
- **A locked or sleeping session slows OMEdit.** While the workstation is locked, an open animation window makes `resimulate` and playback much slower (Windows throttles rendering). This applies to OMEdit itself, with or without the bridge.
- **Orbit near ±90° camera roll.** OMEdit's mouse orbit yaws about world +Y. In a planar XY scene co-rotating near ±90° camera roll, its two orbit axes collapse (OMEdit's own behaviour). Pan and zoom are unaffected.
- **Visibility is bridge-only.** Hiding uses `Node.visible`. OMEdit's own Shift+right-click "Make Invisible" (transparency) is separate and is not restored after rebuilds.

## Qualification

The committed result is `QUALIFICATION.md`; a new run (`python tools/omedit-bridge/qualify.py`) writes `qualification/report.md`.

Run it in an **unlocked, active Windows session**. While the workstation is locked or the display sleeps, Windows throttles rendering, so any open animation window makes OMEdit's own `resimulate` take about 75 s instead of about 1.5 s, and playback runs slow. The timing checks then fail, although nothing is wrong (measured 2026-12-07; without an animation window, `resimulate` stays at 1.3 s). It was measured on `fixtures/TwentyFloatingRings.mo` (64 shapes, 15.6 MB result) and `fixtures/StructuralBalls.mo`, in the disposable profile `om-bridge-qual`, plus a `-Smooth` smoke run. Besides the table below it covers:
- camera follow (object, point variables, keepOffset, stop, across resimulate and preview, checked against the result file);
- preview back to the baseline;
- the panel's structural rebuild.

The review history (Opus and Neon) is kept outside this repository, in the local `sollab-viewer/assessments/` folders `animation-access-2026-12-06`, `storage-exploration-2026-12-07`, `consolidation-2026-12-07` and `camera-frames-2026-12-07`.

| | |
|---|---|
| Open the native animation of an existing result | 16 ms |
| Frame: grab + PNG | about 5 + 15 ms; deterministic, never stale after a seek |
| Camera (presets, orbit, pan, zoom, fit, exact set) | each checked by pose and pixels |
| `animation_resimulate` (20 rings), view preserved | 1.43–1.52 s OMEdit `resimulate` + 65–80 ms reload and restore |
| Native reload after "Simulate with Animation", restore | about 2.5 ms; near the stop time it ends paused at the end |
| 3 precomputed cases (after baseline reproduction; each value read back) | 2.6 s |
| Case switch, view kept | 40–72 ms |
| Refused, with nothing changed | non-numeric or injected values; reserved, misspelt or non-parameter names; stale or modified cases; a result without a scene file; a `resimulate` with any invalid variable |
| Consistency | reported from what the window shows (also without `className`); a `resimulate` discards cases from the old baseline |
| HTTP | aborted requests, bad Content-Length, huge headers and chunked bodies rejected |
| Concurrency: 6 resimulates while 2 bridge clients (283 ops) and 1 OMEdit MCP client (132 calls) ran | no errors, consistent final state |
| Mismatched executable | every pinned op refused; `/status` reads no pinned memory |
