# Findings: capability ledger for a catalogue-driven trial

## Already existed (no change)
`PlanarMechanics` joints/bodies/`FixedRotation` incline frame; cookbook §11 winding gear and §3 incline frame; `SupportFriction` with moving support and heat port (`03-cylinder-plank`); Sollab visualizers; `tools/native_run.build_models/run` with override guard; mech_sb snapshot solver (rolling_circle on a plank-owned surface, taut string between a world anchor and a body attachment).

## Required adaptation (one file, ~100 lines of Modelica)
Combining the above for a *moving* friction support and a *moving-centre* winding gear. The compile gave no state-selection or initialization trouble because the line, not a unilateral rope, is the constraint (cookbook: `Brake` + rope fails; gears + `SupportFriction` works). Initial-value pitfall: fix `phi`, `w`, `x_p`, `v_p`; leave `x_c` free (the winding gear determines it) or the system is over-determined.

## Missing / limits
1. No dynamic (time-domain) mech_sb path: its snapshot is instant-only, so it verifies t = 0 reactions and accelerations, not trajectories or regime changes.
2. Slack line is a guard (assert), not a native mode: `IdealGearR2T` holds in compression. `PlanarRope` would give unilateral tension but a stepped spool with a migrating tangent needs the virtual-tail pattern (cookbook §11).
3. Finite plank, wall and edge limits are authored as asserts; native friction does not know contact geometry (same as `03-cylinder-plank`).
4. `contact.mode` and slip sign conventions are not documented in the cookbook; here mode `-1` = spool surface moving up-slope relative to the plank.
5. Browser (live, `playground.openmodelica.org/1.28/` omc-terminal, v1.28.0-dev.2226 wasm, 2026-12-03): the *unchanged* `SpoolOnPlank.mo` built and ran (compile 1.2 s, run 0.25 s; `-override` re-runs 0.25 s total). Results equal desktop to all printed digits: `a_p=-0.4459090909090906`, `alpha=-2.972727272727271`, `T=16.94454545454545`, energy drift 5e-11; slipping case `a_p=1.506716315549861` (identical to desktop `resimulate`), friction mode -1. First attempt **failed to build**: the browser's persisted `/persist/Sollab` was a stale Dec-2 copy whose `DiskView` lacks `showSpoke` ("Modified element showSpoke not found"). Fix: `loadString` of the current `DiskView.mo` (library, not model, change). Not tested: OMEdit-qt 3D animation. Browser file upload through the automation tool timed out (hidden `<input type=file>` inside an iframe); models were loaded by typing `loadString(...)`. Lesson for the cookbook: refresh the browser's `/persist/Sollab` before a browser test and check library version first.
6. `matplotlib` in the pinned tool-env conflicts with system numpy; plotting is split into data (tool-env) and plot (system python) scripts.

## Authoring effort
One model, one oracle, one verifier, one cross-check, no new library code and no new infrastructure. The expensive part was the analytic derivation and sign conventions, not Modelica.
