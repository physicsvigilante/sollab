# Native multi-pulley viewer

This artifact includes native OpenModelica 1.27.1 simulation data from run 46506148236, the unchanged upstream WebAssembly / Three.js browser animation modules acquired and checked in run 46498687305, and a small host page. Upstream source provenance and license are in upstream/. OpenModelica source commit cd1403c6b3fb32261cc9491579114a54b138db1c; the distributed WASM is not independently rebuilt. See https://github.com/OpenModelica/OpenModelica/tree/cd1403c6b3fb32261cc9491579114a54b138db1c/OMCompiler/Compiler/OpenModelica.rs for corresponding upstream code.

Extract locally and run in the extracted directory:
  python -m http.server 8765 --bind 127.0.0.1 --directory web
Open http://127.0.0.1:8765/ in your browser. Choose 2:1, 4:1 or 6:1. Native camera and playback controls; no install or new simulation. Stop server with Ctrl+C. All input data stays local. Artifacts retained seven days by GitHub.

This is a narrow ideal block-and-tackle family, not an arbitrary rope solver. All geometry was declared using native Modelica visualizers; no new drawing algorithms in the browser. Rope wraps are short cylinder chords, not exact circular mesh surfaces; load and pulley mount dimensions are schematic. The official viewer uses interpolated transforms for playback, while numerical readouts are whole recorded samples. No claim of validating arbitrary Modelica geometry or the owner's local machine.
