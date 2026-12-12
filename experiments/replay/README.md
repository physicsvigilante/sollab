# Live Viewer 0.6 comparison replay

Use only trusted local recipes and Modelica files. Run in a dedicated viewer with one browser and the installed checkout as SOLLAB_REPO. The command replaces the active model, comparison, camera, HUD and playback and may update the model's last overlay. Named presets are unnecessary. Failure after load can leave partial state.

From the workspace containing the sibling live-pilot directory and sollab-review-wt checkout, with the viewer running and the local MCP token configured, run

    python -B sollab-review-wt/experiments/replay/replay.py ring

Use piston or fog in place of ring. The port defaults to 8770. Set SOLLAB_VIEWER_PORT to select a separate server. Use a separate viewer directory for private caches and presets. To author a comparison copy a recipe beside replay.py under a new simple stem. Specify the baseline values explicitly and change at least one of them. Version 1 supports a stationary side view, one or two panels, HUD labels and one numeric comparison. The client validates structure before loading. Channel availability, metadata and actual parameter acceptance require the running model.

## Comparisons

- [Piston](piston.json) physical time, damping 20 to 30 N s/m. At 14 s the gas-heated piston rises about 14.56 mm. The other exports 7 J.
- [Fog](fog.json) warm dry-air share scan, inlet relative humidity 85% to 71%. The 1 s coordinate is a parameter sweep. At 71% the peak is 83.48 mg/kg dry air, but equal flows yield no condensate. At 85% the equal-flow value is 792.45 mg/kg dry air. This is an equilibrium liquid estimate.
- [Annulus](ring.json) physical time, radial gap 0.25 to 0.35 mm. Current and pinned results have the same plain bore. The equilibrium ordering alone misses two transient crossings.

Each file lists repository-relative sources in load order, simulation settings, controls, author-declared units, panels, HUD, camera and playback. Relative file names resolve under the repository root. The runner checks source existence and records SHA-256 digests without freezing a source revision. It checks metadata when present. Declared units for untyped channels remain the author's responsibility. The mode labels scan versus time and the fog HUD explicitly says Scan.

The runner checks both run identities, verified values, precision, browser acknowledgment, build identity, incremental delivery, pending status, HUD installation, view, playback and session identity. Camera zoom is requested but not independently measured. No arbitrary command list, external storage service, new preset format in production or general experiment database. Supports one warm comparison. Not a transactional recovery tool. Use a dedicated disposable session.

## Acceptance

From this directory use a fresh results name and Python with assertions enabled.

    python -B accept.py repeat
    python -B ring_check.py repeat

The acceptance scripts also exercise three warm changes of the original Rise model. The local results include absolute paths, session identifiers and source hashes. Keep them private. Record the Git revision and viewer version alongside results when comparing across machines.
