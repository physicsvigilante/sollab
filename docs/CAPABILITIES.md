# Capability inventory — evidence snapshot, 2026-12-01

This is a consolidation of repository findings and branch inspection, not an independent rerun. Baseline main: `2d04cfc67060c1ff65b88a91cb82ce82dc0c7cd4`. Links pin source revisions. A run reported by an experiment is evidence at that scope only. Hosted artifacts may expire after seven days; preserve source, logs and durable findings. Desktop GUI behavior is not established by XML export or a browser screenshot.

## Physics and visualization

| Scope | Recorded evidence | Limit / next question |
|---|---|---|
| Native MultiBody export | [04 findings](https://github.com/physicsvigilante/sollab/blob/6cd7299c072a96e7b4119ea8e41d4fad47b23d4d/experiments/04-native-visual-xml/FINDINGS.md): two boxes, two joint cylinders, 78/78 native XML references resolved with MAT data, visual-off trajectories identical for selected variables | Native result and geometry check; not actual desktop OMEdit verification. CSV alone insufficient for that case. |
| Native visual-only bindings for 1D dynamics | [05 findings](https://github.com/physicsvigilante/sollab/blob/6cd7299c072a96e7b4119ea8e41d4fad47b23d4d/experiments/05-native-visual-primitives/FINDINGS.md): boxes, spring, force vectors; compared physical channels unchanged; event rows retained | Native gear metadata is not proof of gear rendering; recorded source inspection indicates fallback in 1.27.1. Test actual GUI. |
| Multipulley | [09 findings](https://github.com/physicsvigilante/sollab/blob/6cd7299c072a96e7b4119ea8e41d4fad47b23d4d/experiments/09-native-multipulley/FINDINGS.md): parametric 2:1, 4:1, 6:1; analytical acceleration/tension checks; visual-off control; browser smoke | Prescribed vertical routing, equal-radius layout conventions, chord approximation; no arbitrary tangency solver or inferred routing. |
| Compound Atwood | [10 findings](https://github.com/physicsvigilante/sollab/blob/eabc3a944075bb360e02afcd1e1242ac487db5c8/experiments/10-compound-atwood/FINDINGS.md): two ropes, three masses, two DOF; reused RodView and SheaveView; force/constraint/energy checks, visual-off control | Ideal taut/no-slip constraints, no slack/stretch/sag/collisions; schematic vertical legs. |
| Rapid movable pulley | [11 source](https://github.com/physicsvigilante/sollab/tree/0a24b17afb2c13a7cd79a1e710a63c26cd09c953/experiments/11-movable-pulley-quick) | Source inventory, not fresh run verification. |
| Native browser preview | [12 README](https://github.com/physicsvigilante/sollab/blob/b8bd4e28772774fcac3269d7fdccf54b91f7e464/native-preview/README.md): native MAT/init/visual XML packaging and supported shape admission | Rejects unsupported types including spring, gear and vector, and differing same-time shape values. Browser interpolation and rendering limitations; not a physics solver. |
| Inclined pulley / moving wedge | [13 source](https://github.com/physicsvigilante/sollab/tree/b8bd4e28772774fcac3269d7fdccf54b91f7e464/experiments/13-incline-spring-pulley), [14 source](https://github.com/physicsvigilante/sollab/tree/b8bd4e28772774fcac3269d7fdccf54b91f7e464/experiments/14-moving-wedge) | Existing models for next transfer tests; moving wedge uses a guided hanging mass and excludes swings/impacts. Do not infer broader coverage. |
| Native model editing and discovery | [probe README](https://github.com/physicsvigilante/sollab/blob/75ca95c405685c00864d350b3d4e223dcfe423ea/experiments/native-model-edit-discovery/README.md): planned native add/delete/connect/modifier/query experiments | README says initial run pending; inspect actual run evidence before classifying API coverage as verified. |
| Runtime cache | [15 branch](https://github.com/physicsvigilante/sollab/tree/4960febdf7459e512a092bf919f1cc648b2b30d5) | Existing speed experiment; no timing assertion here. |
| JSXGraph / Rerun | [JSXGraph workbench](https://github.com/physicsvigilante/sollab/tree/9da24ad55495f4a95398cea9949f96f01be110f8), [Rerun probe](https://github.com/physicsvigilante/sollab/tree/fb6288394682233d104e3aa419f1570397ac9036), [native web probe](https://github.com/physicsvigilante/sollab/tree/938726a4643aed90e5cd49683a6902cedbfbd2bb) | Preserve existing work; compare against same model, physical outputs and interaction tasks; no winner declared. |

## Open questions

- Actual OMEdit 1.27.1 desktop animation, renderer behavior, shape and vector support, schematic DynamicSelect, camera and plot workflow.
- Native re-simulation with compiled artifacts, parameter vs structural edits, live FMU input and OPC UA behavior.
- Automatic arbitrary planar rope tangencies and wrap-angle branches; moving endpoints, unequal radii, multiple separate ropes and tension reactions; invalid geometry and slack handling. Keep ideal schematic models distinct from finite-radius physical models.
- Existing library reuse before new component implementation.
- Cost of each approach: new model authoring lines, reusable component code, per-model visualization code, turnaround and manual operations. No arbitrary performance thresholds before measuring a baseline.

## Reporting vocabulary

DOCUMENTED / SOURCE-INSPECTED / EXPORTED / NUMERICALLY-CHECKED / GUI-OBSERVED / NOT-TESTED are evidence kinds, not interchangeable. Record PASS / PARTIAL / FAILED / UNSUPPORTED / NOT-TESTED separately with exact environment, source, commands, observations and scope. A confirmed limitation should be separated from a test blocked by environment or missing dependencies.
