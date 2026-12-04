# Symbolic relationships for ideal routed ropes

Exploratory reproduction on Sollab d2d586e with OMC 1.28-dev. See [INDEX.md](INDEX.md) for the exact pins and numeric comparison. Animation is disabled by modifiers on the repository examples, and a fourth wrapper shifts the terminal anchor on TwoPulleyOblique. The Python code re-expresses L(q) through a once-per-class transcription of PlanarRope tangent and wrap geometry using the native instance and sampled channels.

## Native evidence and interpretation

These are verbatim lines from RedirectedPulleySpring.flat.mo:

```modelica
rope.L_total = rope.L0;
rope.L_rate = rope.spanRate[1] + rope.spanRate[2] + rope.spanRate[3];
rope.frame_start.fx = -rope.T * rope.u[1,1];
```

The loaded PlanarRope class listing exposes the explicit lifted wrap ODE, span directions and flow signs. getModelInstance supplies typed instances, indexed connection endpoints and modifiers. It does not encode the physical meaning of those rows. The flat MathML dump contains a structured length sum (TwoPulleyOblique equation 84 uses L0 directly after aliasing). The regular operations JSON still traces L_rate to PlanarRope.mo:384 and frame_start.fx to :421, with substitutions/simplification. These are usable provenance witnesses. The probe did not parse MathML or solve compiler residual text.

The experiment transcribes the known class's signed-radius tangent and wrap diagnostic once, retaining source names and routes. For each supported receiver it substitutes the native fixed support position and constant rail direction into p(q)=p_fixed+e*q. An attached body frame has to coincide with the rope and prismatic ports. The graph must have a unique receiver and supported fixed-base rail. A shared carrier may occur twice in the route and both entries use the same q. Geometry parameters, including radii, are specialized to their measured constant native values for each build and represented as rationals. q and the tension multiplier remain symbolic. Signed tangent senses and offsets are taken from native channels. This is deterministic substitution for a known class, with a small amount of class semantics, rather than an automatic extraction of physics from arbitrary Modelica.

On the checked branch, substitute the native geometric wrap diagnostic (pi + atan2(-sin_wrap,-cos_wrap)) for the lifted angle in the exact straight-plus-arc length. Verify each against the native wrap channel. This is a local symbolic representation. The native OMC model still uses its continuous angle lift, never der(atan2). Differentiate the Python transcription of the compact span-rate row symbolically to obtain J(q) and H=d(J^T)/dq, then verify the derivative of the explicit branch length agrees. The physical relations are L(q)=L0, J*qdot=0 and J*qddot+qdot^T*H*qdot=0. Directed per-span force is +T*u at Ta and -T*u at Tb. The same rows give generalized rope load -J^T*T, checked against the projected signed mount cuts. Reported port identities, branch expressions and numeric witnesses are in the results JSON.

## Cases and independent checks

- **RedirectedPulleySpring (Q11):** qA is railA.s, down from y=6 m. qB here is railB.s, up from y=0 (6 m greater than the fixture's q_B). With qA > -6 and qB < 12, both wraps are pi. The simplified result is L=qA-2*qB+30+2*pi m, J=(1,-2), H=0. The native trajectory and tension agree with the independent Q11 closed-form harmonic solution within 1.81e-7 over 5 s.
- **TwoPulleyOblique:** both rail coordinates positive up. Initial J=(-0.923911,-1.723834). Acceleration bias reaches 0.521515 m/s^2 over 2 s. A constant 2:1 constraint would lose the varying ratio and the bias.
- **TwoPulleyShifted:** move the existing fixed terminal from (2.40,2.60) to (2.55,2.60) m, with the same connections and initial moving poses. The same class transcription and polar oracle give initial J=(-0.923911,-1.682773), initial inferred L0 6.677887 m versus 6.579500 m, and peak acceleration bias 0.344911 m/s^2. Marginal authoring was one anchor modifier, zero changed symbolic rows. This is not a topology change.
- **ThreeMovablePulley (Q10):** all rail coordinates positive down. Initial J=(1.955719,-0.966024,1.944621). Both Y ports contribute to the same coordinate. Bias reaches 0.355963 m/s^2 over 0.25 s. The specific span-5 versus pulley-2 mount exemption is retained.

For the three nonvertical runs a separate polar construction computes the tangent angle as centre bearing minus asin(signed offset/distance). Centred finite differences of its independently computed length supply J and H at five snapshots. The separate oracle solves one scalar acceleration constraint with gravity and the diagonal mass balance in the rail directions, using the sampled q and qdot, rather than integrating a second trajectory. Oracle tension differs by at most 1.36e-6 N from native. Its acceleration also agrees within the stated 1e-4 tolerance. Over the full native histories max length mismatch is 8.56e-9 m, with velocity and acceleration constraint residuals below 2.5e-14 in SI units.

All tested regular branches had positive tension, positive leg margin, wrap away from 0 and 2*pi, and positive disk and applicable nonincident-span margins. The numerical checks cover the sampled histories. The native length, derivative and projected-cut comparisons are same-solve consistency checks. The source guards remain authoritative. The two absolute-value branch assumptions in the vertical result are recorded explicitly.

## Boundary and next gap

The smallest missing input is a machine-readable declaration of the branch-aware geometry connection from a rope port to chosen coordinates: the receiving application point as a function of q, coordinate frame and sign, and which discrete route, wrap lift and guard conditions apply. Fixed-base prismatic receivers and the supported attachment types let the probe re-express the branch geometry with native channels and class knowledge. A general moving/rotating carrier or ambiguous shared receiver would need an explicit support-pose relation or refusal. An inertial sheave or split route would need a separate physical tension/shaft map. This experiment stops there.

Run the symbolic-rope pair with the same output directory as described in [INDEX.md](INDEX.md). The directory contains the emitted native commands, log, flat, MathML, instance and operations exports, and symbolic-results.json.
