# Findings: authoring record, trial 2 (spring–pulley lift-off)

**New Modelica code required:** one model, 83 lines (`SpringPulleyLiftoff.mo`), no library change. Everything below the visualizers is a re-assembly of `SpringRedirectedRope` (A, B, rope, normal force) plus the cookbook §2 radial-spring loop from `ObliqueSpringRing`; the only new element is the lift-off `when ... terminate`.

**Reused components and recipes:** `PlanarMechanics` Fixed/Prismatic/Body/Revolute; `Sollab.Ropes.PlanarRope`; MSL `Translational.Spring`; four Sollab visualizers; cookbook §2 (radial spring), §4 (visuals), §5 (right-sized checks); `tools/native_run` `build_models/run` with the override guard; mech_sb snapshot solver; the trial-1 verifier layout.

**Difficulties during authoring:**
- Initial angles of the spring `Revolute` pair for a vertical start (`-pi/2`, `+pi/2`) had to be chosen by hand; accepted first time.
- A stray `connect(railA.support, springK.flange_a)` (copied from the redirected-rope model) would have tied the table rail to the spring; caught on review before compiling.
- The derived lift-off parameters divide by `cos(theta*)`; for `k L <= m_A g` they are meaningless, so the final parameters needed a guard (`liftOffPossible`).
- Verification, not modelling, took the iterations: near the threshold `k L = m_A g` the lift-off point runs off any finite table, and with `m_B` below the reach limit A turns back; the boundary tests needed a long table (`x_pulley` override) and classification of "ran off the table" vs "turned back".
- mech_sb needs exact rational geometry (spring lengths chosen from Pythagorean triples, e.g. 3-4-5, 5-12-13, 8-15-17). Irrational spring lengths give an undecided residual.

**Compilation and initialization failures:** none for the model (first compile and first run succeeded; 1285 equations, init without homotopy). Tooling failures: Python argument-name mismatch in the oracle, a matplotlib/numpy clash in the pinned tool-env (plot in a separate script), pulley-clearance assert hit in sweeps (table too short for slow or far lift-off).

**New reusable capabilities genuinely required:** none. No slack-rope, finite-contact or contact-release infrastructure was needed: lift-off is detected by the support reaction of an ordinary `Prismatic`, the existing idiom.

**Opportunities to reduce future LLM work (candidates, not built):**
1. The third repetition of the same verifier skeleton (build once, `run` with overrides, oracle comparison, random sweeps, bracketing, negative control, `results.json`) justifies one small shared `verify_kit.py` with `check()`, `bracket()` and a random-point driver. Not created here (≥3 uses reached only now: mech2-practice, spool, lift-off).
2. A mech_sb snapshot builder helper for spring/pulley/contact on particles, including the rational-atom writer `q()` and a "choose Pythagorean positions" helper: both trials needed the same tricks.
3. A cookbook recipe "support-reaction guard and `terminate` for lift-off / release" (the `-frame_b.fy` normal force and the `when N <= 0`) and a note that boundary tests must keep the table long enough.
4. A scripted browser test (generate the `loadString` and `simulate` commands, refresh the persisted library first); trial 1 showed a stale browser-side library can masquerade as a model failure.
5. A split data/plot figure template (tool-env python + system python) so each trial does not rediscover the numpy clash.
