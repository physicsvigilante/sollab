# Exploration 09 — Native multi-pulley visualizations

The three layouts use one parametric Modelica Tackle model and visual-only TackleView. Variant declarations change n=1,2,3 only. Native MSL masses, gravity forces and two ideal rotational/translational transmissions solve the ideal rope's equivalent displacement constraint. Native Advanced.Shape components describe disks, rotation markers, rods, straight legs and 12 chords per semicircle. This is a limited family with explicitly authored routing, not an arbitrary rope solver or an automatically inferred scene.

[Physics run 46506148236](https://github.com/physicsvigilante/sollab/actions/runs/46506148236), commit 7941c0ea361d36b9180a07123366c910d03b303e, [artifact 15421106233](https://github.com/physicsvigilante/sollab/actions/runs/46506148236/artifacts/15421106233), SHA256 af0af0bf3e2baa13ab437ee6fb02783b90de0183165777cd06ee83dc814d5021. Four simulations passed first run. Each recorded 202 rows across two seconds.

| Ratio | Native shapes | Resolved XML references | Load travel m | Free-end travel m | Tension N |
|---|---:|---:|---:|---:|---:|
| 2:1 | 38 | 364 | 0.613125 | 1.22625 | 20.233125 |
| 4:1 | 70 | 701 | 0.363333 | 1.453333 | 9.991667 |
| 6:1 | 102 | 1037 | 0.258158 | 1.548947 | 6.626053 |

Max native rope-join discrepancy zero; geometry residual <=4.45e-16 m against authored layout relations. Conservation and analytical acceleration/tension checks passed. Visual-off 4:1 model exported zero shapes and agreed in all ten selected channels to roundoff. Chord length deficit 5.02 mm per moving/fixed pair; physical rope length uses circular wraps. Marker angles are ideal no-slip kinematics, not dynamically solved sheave inertia. Counterweights differ between layouts to keep a modest positive driving imbalance.

[Viewer run 46506627363](https://github.com/physicsvigilante/sollab/actions/runs/46506627363), commit a7a4a36eb44db7e51d73e11037d612a737770221, [downloadable viewer artifact 15421795222](https://github.com/physicsvigilante/sollab/actions/runs/46506627363/artifacts/15421795222), SHA256 07adae04f30eb70562b5b6f0db163196cb883ee87e44dd1bc41a5e783114d328. Contains complete web/ folder and README for localhost. Native animation core and Three.js renderer reused unchanged from experiment 08. Host page provides selector and recorded numerical readouts, no shape drawing. Chromium/WebGL smoke test passed: 1050 selected mesh translations, finite frame buffers, play/pause and side/isometric camera changes. Screenshots captured. User's PC not tested. Native interpolated display is approximate between rows; readouts are stored samples. The viewer does not model new physics.

Benefit: minimum per-variant authoring in this narrow family, after a one-time Modelica template. No new engine, schema, shared library or integration with mech_sb. Main and runtime unchanged. Next seek similarly low-effort native Modelica examples or a distinct pulley topology before generalizing.
