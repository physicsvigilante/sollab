# Native wedge investigation findings

## Scientific result

First source commit [ce9d355](https://github.com/physicsvigilante/sollab/commit/ce9d355c42345b2a721dbb62c3471ad23afcbf19), [run 46498539731](https://github.com/physicsvigilante/sollab/actions/runs/46498539731). Native Modelica execution and analysis passed; the Rerun readback gate failed on array element ropeArc[1]. The artifact [15413939399](https://github.com/physicsvigilante/sollab/actions/runs/46498539731/artifacts/15413939399) has the scientific evidence and unqualified recording; GitHub-reported ZIP SHA256 80f62b64c8b15a6fb2c407365bdd4be172a2a1935cc3baef5f9b31368fdd475c.

802 samples in each of three models, identical ordered time arrays. Compared all nine physical channels: q, v, a, tension, spring force, kinetic energy, spring energy, gravity potential and total energy relative to release. Component versus original equation model: exact equality in seven channels; gravity potential and total energy differ by at most 1.78e-15 J. Decorated versus undecorated component model: exact equality in all nine channels. Maximum analytical displacement error 2.21409e-7 m; velocity error 4.76223e-7 m/s; tension error 1.13867e-6 N; energy residual 1.31354e-6 J. Independent SciPy DOP853 position/velocity comparison also passed (maximum componentwise error 4.76223e-7 in respective SI units). Minimum tension 12.612857 N. These are observed sample discrepancies, not certified global bounds.

Native visual XML emitted 23 shapes and 5 vectors; all 239 cref bindings resolved (24 dynamic). Independent geometric checks for connected spring/rope endpoints, rope length, pulley marker and forces passed; largest length residual 8.882e-16 m. Read-only visualizers did not affect the checked physical trajectories.

## Viewer correction

First RRD was written and scalar readback passed, but geometry readback assertion failed for ropeArc[1]. Likely canonical entity path escaping for brackets; source [30af297](https://github.com/physicsvigilante/sollab/commit/30af297077fea1b0c6c45ffef4420f8a2ead5ff6) normalizes entity IDs to collision-checked ASCII and stores the mapping. It retains all geometry and scalar gates. [Correction run 46498860252](https://github.com/physicsvigilante/sollab/actions/runs/46498860252) is the evidence target; do not claim success without checking it.

## Scope

The MSL connection between the masses is a reduced-coordinate ideal taut-rope constraint, not a spatial pulley/contact solver. The pulley rotation, 12-chord rope arc, 3 wedge rails and displaced force arrows are authored Modelica schematic visualization bindings, not newly inferred physical geometry. The generic adapter handles its tested shape/vector subset only; Rerun uses float32 geometry and exact scalar logging. Scene presentation still requires a problem-specific chart layout, labels and visual bindings. No engine, shared schema, or runtime modification; all changes isolated to the experiment branch.

## Corrected recording outcome

[Run 46498860252](https://github.com/physicsvigilante/sollab/actions/runs/46498860252), source 30af297, passed native scientific checks and Rerun readback: 802 samples, 10 exact scalar channels, all 28 entities, maximum geometry readback endpoint/vector-coordinate error 1.6933e-7 m, RRD 3,675,944 bytes. Native Rerun rrd verify passed. [Artifact 15417390189](https://github.com/physicsvigilante/sollab/actions/runs/46498860252/artifacts/15417390189), GitHub-reported ZIP SHA256 412185694897cf2c405d83b3c60b00bbb4af1416368cb867fe860bc6142acaee. Optional screenshot command exited 1 (continue-on-error); job green is not evidence of rendered screenshot success. No visual appearance claim.
