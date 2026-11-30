# Findings — Exploration 05

## Evidence and correction

Original experiment 02 StickSlip.mo is copied byte-for-byte (blob 728483a94fef5e565cab82b26c8eb764ddb7de65). The extension adds only Advanced.Shape and Advanced.Vector inputs; the baseline has no visual objects. Separate GearProbe is unloaded native rotational inertia, not gear meshing.

First run [46477846775](https://github.com/physicsvigilante/sollab/actions/runs/46477846775), commit 9edc371, simulated all three cases but the analysis failed: the inherited MAT name parser stripped literal backslash, x and 0 characters instead of NUL. For example, friction.f0 and friction.f collided. Corrected both experiment 04 and 05 readers to strip space and chr(0). Local inspection of the actual experiment 04 visible MAT found only one affected channel, revolute1.fixed.phi0, which is not referenced by the visual XML or selected physical checks. No claim of a new experiment 04 CI run. The corrected experiment 05 also archives all native files before analysis.

Successful run [46478192154](https://github.com/physicsvigilante/sollab/actions/runs/46478192154), source [991b417](https://github.com/physicsvigilante/sollab/commit/991b4176c9b1cf64f57dc46265edab2041065182), artifact [15404774874](https://github.com/physicsvigilante/sollab/actions/runs/46478192154/artifacts/15404774874). Downloaded ZIP SHA256 verified: b7e992669ba13fb41442e317e08a4e2f7f8995a45247de4c51b96d6fe2c6c69b.

| Check | Result |
|---|---|
| Baseline / decorated samples | 1926 / 1926 |
| Difference in timestamps and all nine selected physical quantities | 0 |
| Native visual objects | 3 boxes, 1 spring, 2 force vectors |
| Stick-slip XML references | 11, all resolved; 10 vary with time |
| Maximum block/spring/driver alignment residual | 8.882e-16 m |
| Spring display length | 0.75 to 1.529508213 m; 10 windings |
| RGB and signed vector checks | 0 discrepancy |
| Analytical position / velocity error | 3.6222e-7 m / 7.3612e-7 m/s |
| Max energy balance residual | 2.9123e-7 J |
| Gear samples and XML references | 302; 4/4 resolved |
| Gear exported dimensions / extra | 0.08 x 0.8 x 0.8 m / 12 teeth |
| Gear angle error against 0.2+2t | 8.882e-16 rad |
| Gear rotating width axis and speed errors | 0 |

## Event semantics

All eight recorded friction mode transitions survive. In addition, four force-only duplicate-time jumps occur. For example at first release, near 3.0000000000004374 s, the force changes from about 3 N to 2 N while mode remains 0, then at 3.000000000000557 s mode changes from 0 to 1 with force already 2 N. Preserve original ordered rows and timestamps; the two samples at the mode transition are not the mathematical limits of the entire compound event. Do not invent interpolated forces or merge nearly equal times. The result JSON's incoming/outgoing keys refer only to the selected adjacent stored mode rows. A local SVG demonstration presents earlier/later rows for all 12 distinct recorded force/mode jump pairs, including force-only changes.

## Visual metadata versus render support

OpenModelica exports spring length, colour, axes and winding parameter, force quantity enum and signed vector coordinates, gear axis, angle-derived matrix, dimensions and tooth count. OMEdit v1.27.1 Visualization.cpp UpdateVisitor shape dispatch explicitly implements spring and several other types, but not gearwheel: its default reports unknown type and uses a capsule. This is a source-level finding, not a GUI execution test. Native metadata and actual viewer capability are distinct. The local browser demonstration creates a schematic gear outline, not an involute mesh or native OMEdit equivalent. Spring display rest length, driver offset and force arrow positions are schematic; force arrows use a uniform 0.20 m/N scale. Neither the visualizers nor browser computes new physics.

Local Chromium tests via HTML set_content exercised all 2228 samples for finite geometry, spring endpoints, colour, vector direction/magnitude, gear rotation/tooth vertices, all 24 selected jump rows, reset, step and play/pause. Direct file navigation was blocked by the test environment, not qualified on the owner's PC. The local standalone HTML/generator is a temporary demonstration, not part of a common renderer yet. No changes to mech_sb or other repositories.

## Implication

For a 1D system, authoring native visualization bindings requires only ordinary Modelica visualizer declarations. The physics source remains unchanged; actual evaluated shapes/poses/vectors are exportable without a model-specific rendering algorithm. Native XML does not infer visual geometry or full event semantics. This is evidence for trying a small common recorded-scene adapter, not a decision to build a general visualization framework. Next compare another viewer using the same resolved payload and a cylinder-on-plank native visual extension; consider whether a shared renderer earns its complexity.
