# Physically labelled relationships before backend reduction

Feasible for these typed components using native exports and a small amount of explicit interpretation. Headless OpenModelica v1.28.0-dev.2213+gc3316fef06.cmake with MSL 4.1.0 and PlanarMechanics 1.7.0. Sollab checkout 7027fa3. No animation session was used.

Run `python experiments/force-provenance/run.py` then `python experiments/force-provenance/verify.py` from the viewer workspace. The generated `export.mos` and `omc.log` record the exact native queries and diagnostics. The source snapshots use `list` and the log records `getClassInformation`. Each case has an instance JSON, flat Modelica, original native result MAT, simulation init XML and operations JSON. Model sources and checks are local scratch files. Numeric checks compare native channels, using the MAT signed alias table. They test interpretation and provenance, not numerical accuracy against an independent solver.

## Spring and damper sharing a mass port

Native flat equations, verbatim:

```modelica
damper.flange_b.f + spring.flange_b.f + body.flange_a.f = 0.0;
body.m * body.a = body.flange_a.f + body.flange_b.f;
spring.f = spring.c * (spring.s_rel - spring.s_rel0);
damper.f = damper.d * damper.v_rel;
```

The instance graph names wall, spring, damper, body and their individual flanges. The flat connection set supplies common displacement and a signed flow sum. In the regular operations JSON, equation 31 carries Spring.mo:9 and the spring law. Equation 33 gives `body.flange_a.f / body.m` for `body.a`, with Mass.mo:15 and substitution history. Thus the backend mass equation retains the aggregate and the individual terms can still be traced elsewhere. The unused body flange is zero.

Interpretation: forces **on the mass** are the negatives of the spring and damper flows at their connected b flanges. In the common one-dimensional coordinate, translation has no lever arm. At 0.50 s the separate forces are -0.912038 N and +0.334221 N. They sum to -0.577817 N, matching native m a. The constitutive and connection checks close across the trajectory.

## Cart, hinge, rod and bob, with and without a cart spring

Native flat excerpts from SpringCartPendulum:

```modelica
hinge.frame_a.fx + cart.frame_a.fx + rail.frame_b.fx = 0.0;
bob.f[2] + bob.m * planarWorld.g[2] = bob.m * bob.a[2];
rod.frame_a.t + rod.frame_b.t + rod.r0[1] * rod.frame_b.fy + rod.r0[2] * (-rod.frame_b.fx) = 0.0;
```

The shared proximal node connects the rail, cart COM and hinge. The rod's distal frame coincides with the bob COM; its world position minus the proximal position is the lever arm. Native frame definitions explicitly identify world-resolved x and y cut forces and CCW torque. The bob balance separates gravity from the frame force. The wrench shift is the 2-D signed cross product, and the unactuated hinge torque is zero. The measured rod offset equals (L sin(phi), -L cos(phi)) in the fixed upright rail frame used here. Neither the rod length nor the wrench shift needs a reduced mass matrix.

The structural variant adds the spring by enabling a conditional component and two flange connections. In the unmounted instance JSON, `cartSpring.condition` is false even though the authored connection inventory still contains its edges. The derived class has zero *direct* connections in the scripting inventory. Following the instance's `extends.baseClass` reveals inherited connections and an active spring binding. The mounted flat output adds the spring flow and law. Operations equation 132 resolves its displacement through rail.s, with Spring.mo:9 provenance. At release the unmounted cart and bob horizontal port forces cancel (+1.834347, -1.834347 N). Mounted, they are +0.115640 and -1.915640 N, summing to the spring's -1.8 N external force. The same cut, body and wrench checks apply to both configurations.

## Moving wedge with GuideFriction

The scratch assembly copies MovingWedgeGF from experiments/guide-friction/GuideFrictionSuite.mo with animation disabled. Native flat excerpts:

```modelica
slopeGuide.f_friction = -slopeGuide.brake.f;
slopeGuide.N = (-slopeGuide.joint.frame_b.fx) * slopeGuide.n0[1] + (-slopeGuide.joint.frame_b.fy) * slopeGuide.n0[2];
```

GuideFriction declares the signed tangent, supported normal, friction, mode and refusal guard. At the single block-side attachment the native world cut equals N*n0 + f_friction*e0. Gravity is added separately. The block position relative to the moving guide origin equals s*e0. Horizontal contact terms cancel between the block and wedge when summing their body balances. At 0.50 s N=11.197438 N and friction=-2.239488 N, giving world contact (+4.474220, +10.506154) N. Native mode is 0 at release and +1 during resolved downhill sliding. Positive N and no latched refusal held through 2 s. A mode flag alone would misdescribe the event-side release sample. The test checks the moving sliding branch and configured guard and makes no claim about general unilateral complementarity.

## Minimal gaps

- Direct native evidence identifies typed instances, declared endpoint pairs, component laws, flattened node sums and kinematics, source file/lines and selected transformation history. The MAT and init XML retain measured channels and aliases even when equations are eliminated as separate solve unknowns.
- Deterministic interpretation means traversing inherited declarations, filtering inactive conditions, grouping complete connection sets, interpreting positive flow at a cut, resolving local axes into a shared frame, choosing the receiving body, and evaluating wrench translation only where application points differ. A three-way node supplies a sum rather than independent pairwise forces.
- Physical meaning still needs component semantics or a declaration when the graph cannot resolve it. Examples include the intended subsystem boundary (what cancels internally), whether a bilateral reaction represents unilateral contact, which side is supported, whether measured force is net or attributable to a named source, and physical application points on custom or aggregated components. A single measured cut cannot recover multiple contributors unless distinct channels or constitutive relations survive. The force-arrow examples already encode these choices explicitly. The energy ledger's typed roles and audits and the symbolic extractor's scalar reductions solve different tasks, so this exercise reuses their evidence without extending either tool.
- The smallest transferable lesson for mech_sb is to retain named contributions and application points alongside the assembled balance. Modelica can recover those for known components using ports and source laws. mech_sb-style source labels make the chosen body, direction, and physical meaning explicit up front. A named native port is a useful witness for an interaction, not necessarily the interaction itself.
