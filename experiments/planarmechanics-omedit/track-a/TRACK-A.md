# Track A: from an agent-authored model to an open native OMEdit animation

> **Status (2026-12-01): Archived exploratory evidence.** Per the owner-approved direction ([docs/VISION.md](../../../docs/VISION.md)), Sollab now uses direct `.mo` source authoring via MCP (`createClass` + `setSourceCode`) and manual OMEdit **Simulate with Animation** / camera controls rather than JSON specs or Windows UI Automation. The scripts and evidence below are preserved as historical record.

Goal: an agent authors a PlanarMechanics model, checks and simulates it, and presents the native OMEdit animation without anyone clicking. Camera, zoom, playback and time navigation stay manual by design. Runs on the isolated OpenModelica 1.28-dev sidecar on port 3001 ([OMEDIT-1.28-DEV.md](../OMEDIT-1.28-DEV.md)). No OpenModelica source was modified or built, and nothing was proposed upstream.

## Result

`tools/show-animation.ps1 -Model <name> -Spec <spec.json>` took three different mechanical systems from a JSON spec to a confirmed open animation on the first attempt, starting from a freshly started OMEdit each time:

| System | Spec | Authored | Check + simulate gate | Click to confirmed animation | Total |
|---|---|---|---|---|---|
| Spring-damper-mass slider (`Prismatic`, `SpringDamper`, `Body`) | 5 components, 4 connections | 3.2 s | 3.9 s | 4.8 s | 14.6 s |
| Cart with pendulum (`Prismatic`, `Revolute`, `FixedTranslation`, 2 `Body`) | 7 components, 5 connections | 3.7 s | 3.6 s | 4.6 s | 14.6 s |
| Two spring-coupled pendulums (2 `Revolute`, 2 `FixedTranslation`, 2 `Body`, `Spring`) | 9 components, 8 connections | 5.3 s | 3.7 s | 4.6 s | 16.4 s |

Each run, in order: native MCP authoring (`createClass`, `addComponent`, `setElementModifierValue`, `addConnection`, `editSourceCode` for the experiment annotation); `checkModel`; MCP `simulate` as the validation gate (build-only, external-function allowlist, run); make the model current; the **Simulate with Animation** toolbar button; confirmation.

Confirmation requires all of: an animation window titled `<Model>_res.mat` exists, the result and `<Model>_visual.xml` are newer than the click, MCP `getSimulationResultPath` returns the result, and no dialog is open. The exit code is 0 only if all hold.

### Parameter change and refresh (`tools/verify_resim.py`)

MCP `resimulate` with one changed parameter, compared with the analytic oscillation period (small-amplitude theory, parameters read from the result file):

| System | Change | Period before → after (measured) | Analytic | Checks |
|---|---|---|---|---|
| Slider | `spring.c_x` 20 → 80 | 1.72331 s → 0.86068 s | 1.72331 s → 0.86068 s | exact to 6 digits (damped linear oscillator) |
| Cart pendulum | `cart.m` 2 → 0.5 | 1.60638 s → 1.27176 s | 1.60485 s → 1.26875 s | 0.10% and 0.24% (5° amplitude) |
| Coupled pendulums | `spring.c_x` 8 → 32 | in-phase 1.797 → 1.801 s, anti-phase 1.183 → 0.720 s | 1.794 s unchanged; 1.182 → 0.719 s | in-phase mode unchanged, anti-phase 0.09–0.37% |

For all three: the executable SHA-256 and timestamp were unchanged (no recompilation), the result holds the new value, and exactly one animation window shows the model before and after (it was reused).

## What exists natively, and what does not (1.28-dev, `c3316fef06`)

- **No keyboard shortcut** exists for Simulate with Animation (checked in `MainWindow.cpp`; the only action shortcut near it is F1 for help).
- **MCP `simulate` has no animation option and does not refresh the scene file.** The compiler flag (`-d=visxml`) is set per GUI run and does not persist, so an MCP-only run of an edited model leaves a stale `_visual.xml` from an earlier animated run. There is no MCP tool to open, play, seek or select a camera.
- **Launching OMEdit with a result file** opens it only in the Variables browser, not as an animation.
- **Windows UI Automation works** against the native widgets, and OMEdit's toolbar buttons are named after their actions, so `Simulate with Animation` can be invoked by name.

## Reopening an existing animation without recompiling

1. **Same session, model animated once: `resimulate` reopens it.** After closing the animation window, MCP `resimulate` took 0.36 s, did not touch the executable, and the window came back. This follows from the stored simulation options keeping the animation flag. It needs no UI automation at all.
2. **Cold start or a result from elsewhere: the animation window's Animation File chooser.** Works with a matching `_visual.xml` and no compile. UI Automation into the native file dialog hangs, so `tools/fill_file_dialog.ps1` focuses the dialog and types the path. Scope the button to the intended animation window: the first match loaded `SollabSlider` into the cart-pendulum tab and replaced its content. Not wired into `show-animation.ps1`.

## Pitfalls found (each is handled in the scripts)

- **Perspective race.** The Simulate actions exist only in the Modeling perspective, and OMEdit switches to Plotting after a simulation finishes, possibly after the MCP call returns. Each attempt re-selects Modeling and the model, and checks MCP `activeModel`.
- **Narrow window hides the toolbar button.** Extra toolbar buttons collapse into an overflow; the window is maximized first. The menu route was dropped because popup menus were not reliably exposed.
- **Unsaved models prompt for a save location.** A native "Save model … as Modelica File" dialog blocks the GUI run. The profile has `simulation/saveClassBeforeSimulation=false`, the same option MCP `simulate` toggles internally. It appeared in the ini as a side effect of MCP runs, so set it explicitly.
- **Modal dialogs block UI Automation.** Every UI step runs in a child process with a timeout, and dialogs are detected with Win32 window enumeration (`list_windows.ps1`).
- **Class text refreshes asynchronously** after diagram edits. `getSourceCode` right after authoring can return an empty model, and `editSourceCode` then fails. The authoring script polls until the `uses` annotation appears.
- **Isolated profile needs the standard folders** (`Desktop`, `Documents`, and so on). Without `Desktop`, native file dialogs show "Location is not available".
- **PowerShell `-File` cannot pass list arguments.** Helpers take `a>b` or `x,y` strings.

## Limits

- Windows-only and tied to OMEdit's UI names. A rename in a later release breaks the click, but not authoring, check, simulate or resimulate.
- Authored models live only inside the running OMEdit (there is no MCP save). `models/` holds source exported with `getSourceCode`; the spec in `specs/` is the reproducible form.
- MCP `resimulate` can change only parameters marked editable, which are the literal component modifiers. Structural changes need re-authoring, and then another animated run, because the scene file is regenerated only by Simulate with Animation.
- Animation tabs accumulate, one per model.
- Not measured: behavior with a very large model, or with OMEdit minimized or on another virtual desktop.

## Reproduce

Prerequisite: the sidecar from [OMEDIT-1.28-DEV.md](../OMEDIT-1.28-DEV.md). Copy `tools/`, `specs/` into the `sollab-tools` folder next to the installation, then in PowerShell 5.1:

```powershell
.\launch-omedit-1.28-dev.ps1 -Files <path-to-PlanarMechanics\package.mo>      # wait for MCP on :3001
.\show-animation.ps1 -Model SollabSlider -Spec specs\slider.json              # prints a JSON summary, exit 0 on success
python -I verify_resim.py SollabSlider spring.c_x 80                          # needs numpy and scipy
```

Add the ini setting and the standard profile folders from the pitfalls list first. To present a model that is already in OMEdit (for example one authored by Codex), omit `-Spec`.

## Coordination

This work is in `track-a/` only. It does not touch Codex's PlanarMechanics models. Codex remains on 1.27.1 (port 3000) for authoring and uses 3001 only for the animation step.
