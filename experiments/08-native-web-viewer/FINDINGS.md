# Exploration 08 — Native OpenModelica browser viewer

## Scope and provenance

No new simulation, no main/runtime changes, and no mech_sb changes. Source inspection pinned OpenModelica master cd1403c6b3fb32261cc9491579114a54b138db1c. Official browser animation-only files acquired from playground.openmodelica.org/latest/anim on 2026-11-30 19:45:32 UTC, run [46498687305](https://github.com/physicsvigilante/sollab/actions/runs/46498687305), artifact 15416230337 SHA256 15e848ba5e74bf84fa1ca969514157103cb96b18abdb9cd648b21e505bb893fe. anim-core.js, anim-view.js, animation.js and OrbitControls.js match pinned source byte-for-byte; actual distributed WASM used, not independently rebuilt. Three.js revision 169. Source root OMCompiler/Compiler/OpenModelica.rs: openmodelica_animation, openmodelica_animation_wasm and wasm/anim. Inspect upstream licensing before redistribution; no upstream code incorporated into SolLab main.

Input archives experiment 04 artifact 15403569948 SHA256 286b30ecfbcc4e8caa260ade9c9035291f1ae345db58ed276afd58d62b566be4 and experiment 05 artifact 15404774874 SHA256 b7e992669ba13fb41442e317e08a4e2f7f8995a45247de4c51b96d6fe2c6c69b. MAT binTrans signed indices and exact names read; constants supplied as one-element arrays. Original XML passed directly to upstream buildAnimData. Independently checked resolved_scene files only used as references.

## Numerical interoperability

Actual official WASM executed locally in Node 22.16.0. 10,014 shape-frame comparisons across 2,730 recorded rows. Zero unresolved shape references in all cases.

| Model | Samples | Parsed shapes | Max endpoint error m | Max matrix entry error | RGB rows mismatched |
|---|---:|---:|---:|---:|---:|
| Pendulum | 502 | 4 | 4.280156e-8 | 2.979698e-8 | 0 |
| Stick-slip | 1926 | 4 | 2.622604e-7 | 0 | 8 |
| Gear | 302 | 1 | 8.940697e-10 | 2.979651e-8 | 0 |

The upstream parser omits the two vector objects in stick-slip. Eight earlier rows of duplicate-timestamp mode transitions receive the later colour because the WASM resolver looks up by time rather than exact row. Source frame arrays are f32. Deliberate omissions of actual shape references returned nonempty frame buffers with missing-name diagnostics, rather than refusal; wrapper checks missing list before displaying. Source parser also uses zero fallbacks for unsupported numeric syntax; not exhaustively tested. Midpoint rotation orthogonality residual calculated from upstream elementwise interpolation formula reached 0.0062034 (pendulum) and 0.00010011 (gear); not exact rigid rotation.

## Graphical evidence

Local browser navigation blocked by environment, in-memory startup reached WebGL context failure. Separate headless Chrome test on GitHub Actions [46499699686](https://github.com/physicsvigilante/sollab/actions/runs/46499699686), commit 3c87d12ce70950e6d924dd960a44ca418091f7fa, artifact 15415384301 SHA256 d59869cd94c43f4e3c9e1c0fd473d15d973f0c260b3bd1b8024af1ba92f6d729. Passed all three scenes, WebGL2, 36 selected mesh-translation comparisons (zero discrepancy), seek, play/pause, and camera presets. Screenshots show native pendulum geometry, solid cylinder spring and unmarked cylindrical gear. Identity of spring/gear geometry with cylinder verified in actual viewer. One console 404 unspecified resource, no JS page errors. Not full pixel qualification, performance test or local owner desktop verification. Full browser compiler not run.

## Interpretation

Strong evidence that upstream already supplies reusable scene parsing, transform math, Three.js backend and playback panel independent of compiler. Can consume OMC 1.27.1 archived data without changing physics runtime. However current snapshot omits vectors, approximates several shape types and collapses event states. Not a sufficient unchanged educational viewer. Consider using native transform core with strict admission and row-preserving replay, contributing renderer and event fixes upstream or a thin alternative adapter. Compare actual development effort before selecting. Official browser simulator has MSL double pendulum example at https://playground.openmodelica.org/latest/simulator/index.html?id=doublependulum and config-driven examples; full compiler path and Figure annotations are future experiments, not tested here. Local demonstration package with exact tested host, data, screenshots, Node test and hash-checked official asset downloader delivered to owner separately, not committed as binary artifacts.
