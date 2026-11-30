# Findings — Exploration 04: native OpenModelica visual export

## Scientific question

Can the geometry and motion for a native MultiBody model be obtained from the model itself, without separately authoring its scene? This probe modifies the standard MSL DoublePendulum's joint axes and initial states to produce spatial motion. No separate visual-only components are added. World axes and gravity decoration are disabled to isolate physical bodies and joints.

## Evidence

- First run [46475234202](https://github.com/physicsvigilante/sollab/actions/runs/46475234202), source `01f128c`: both simulations succeeded; four shapes exported, but the analyzer correctly refused 24 XML references missing from CSV. Their init XML alias chains lead to parameters, several of which have no numerical start value. Do not substitute guessed dimensions or initial metadata for evaluated values.
- Successful run [46475688667](https://github.com/physicsvigilante/sollab/actions/runs/46475688667), source [ece2c47](https://github.com/physicsvigilante/sollab/commit/ece2c47d787d97022fd0345a62be13eb60e98a90). Use native MAT output, with binTrans signed alias indices and data_1 parameters. [Artifact 15403569948](https://github.com/physicsvigilante/sollab/actions/runs/46475688667/artifacts/15403569948), downloaded archive SHA-256 verified: 286b30ecfbcc4e8caa260ade9c9035291f1ae345db58ed276afd58d62b566be4. Retention seven days.

| Check | Result |
|---|---|
| Recorded samples, 0–5 s | 502 |
| Native shapes | 2 boxes, 2 joint cylinders |
| XML variable references | 78, all resolved |
| Time-varying referenced channels | 20 |
| Literal numeric entries | 38 |
| MAT variables, animation enabled/disabled | 942 / 808 |
| Exported objects with animation disabled | 0 |
| Max difference in selected physical trajectories, enabled/disabled | 0 |
| Largest rotation orthogonality residual | 4.441e-16 |
| Max box endpoint discrepancy vs independently formulated angle-based kinematics | 0 m |
| Tip z excursion (sampled) | -0.499999977 to +0.499993960 m |

The exported boxes are 0.5 x 0.06 x 0.06 m, blue (0,128,255); joints are 0.1 m long and 0.05 m diameter, red (255,0,0). A local check of the resolved geometry additionally confirmed joint centers match their adjoining link origins within 5.56e-17 m.

The orientation matrix maps world coordinates to local coordinates; use its transpose for local-to-world column-vector conversion. The second joint exercises the collinear length/width direction fallback used by OMEdit. This is a visual basis convention, not a new physical constraint.

## Local browser probe

A temporary standalone SVG viewer was generated locally from resolved_scene.json. It draws boxes and circular cylinders from recorded origins, dimensions, colours and axes, with orthographic camera, playback, scrubbing and sample stepping. It uses no per-frame physics and selects whole recorded samples. In Chromium, 502 samples at each of three azimuths (1506 checks) produced finite nonempty polygon geometry; play/pause, stepping, reset, endpoint and camera controls were exercised. This viewer is a local demonstration, not a committed production renderer. Lighting, camera and cylinder tessellation are presentation choices; no equivalence to OMEdit's renderer is claimed. Approximate face depth sorting may not resolve all occlusion cases.

## Implications and limits

Native MultiBody components already carry visualization definitions. The compiler's +d=visxml output plus evaluated results can eliminate duplicate geometric scene authorship for this tested model. CSV alone is not a sufficient general input. The geometry is not automatically inferred for arbitrary equation-only or 1D component systems; use native visualizers or author an explicit scene binding there. The XML compiler template also describes vectors and surfaces, external shapes and expression nodes; their interpretation is not qualified by this two-shape probe. The kinematic reference validates visual geometry conditional on the simulated angles, not the full dynamic solution. No real-time solver, new scene language, shared renderer integration or changes to other projects. Local Windows OMEdit execution has not been tested.

Next investigate other native shapes (spring, gear, vector) and a 1D system with native visual-only shapes; compare the authoring effort with alternative viewers before committing to a general interface.
