# Routed-rope force attribution

Headless OMC 1.28.0-dev.2213 ran the qualified TwoPulleyOblique baseline for 2 s and ThreeMovablePulley for its published 0.25 s window. The only baseline source changes were making scratch class copies and disabling animation. A third run renamed the small model's rope instance from rope to line. Reproduce with `python experiments/force-provenance/rope_export.py` and `python experiments/force-provenance/rope_attribute.py`. No OMEdit session was used.

## What the native evidence supports

The instance JSON has the ordered pulley index in each connection endpoint's subscripts, plus the actual receiver frame path. Connected-set traversal identifies the body or fixed support. The native MAT exposes the signed port cuts, T, u, Ta/Tb, L_seg, wrap, L0, L_total and totalPower. It also exposes body velocities and accelerations. The protected nodeVel helper was not present in the tested MAT. The probe uses the receiving body velocity, or zero for a Fixed receiver, only after matching the port position to the receiver's centre frame. It does not assume that an arbitrary body attachment moves at COM velocity.

Verbatim from the compound flat export:

```modelica
rope.L_total = rope.L0;
rope.frame_start.fx = -rope.T * rope.u[1,1];
rope.frame_pulley[2].fx = rope.T * (rope.u[2,1] - rope.u[3,1]);
```

The class contract, rather than connectivity, supplies common tension and downstream orientation. The two ends of a straight span exert +T*u and -T*u on their receivers. At a pulley, incoming and outgoing contributions are -T*u_in and +T*u_out. Their tangent points are native channels. Transport the two forces to the centre with the signed cross product. The centre couple cancels in this ideal model. These are equivalent contact contributions, with no inferred pressure or traction distribution around the wrap. The support reaction on the rope is the opposite of the reported rope-on-support load. Carrier reactions can also include gravity or other loads.

## Observations

- TwoPulleyOblique at 1 s: the start received (+4.461,+14.798) N and moving pulley received (+5.336,+24.703) N. Their powers were -15.968 and +15.968 W. Fixed receivers carried load at zero power.
- ThreeMovablePulley at 0.125 s: body Y's hub received (+4.347,-16.754) N at pulley port 2, plus (+2.000,+8.423) N at the terminal anchor. Both ports resolve to the same body frame. Count each once, then add rail reaction and gravity to obtain the body balance. Their individual powers were +25.302 and -12.720 W. The other moving pulleys closed the power sum.
- Across the native histories, the checks reconstruct straight and arc length, verify the velocity-level row sum(u_i dot (v_next-v_previous)) = 0, compare power against both native totalPower and -T*lengthRate, and check body Newton/Euler, node flow sums, signed loads and net rope force/moment. All residuals were at most 1.2e-13 in their respective SI quantities. These are same-solve checks, not an independent dynamics oracle.
- Minimum tension was 14.661 N and 8.615 N respectively. Minimum straight-leg margin was 0.986 m and 2.911 m. Checked wrap, disk and nonincident-span margins stayed positive. The compound route explicitly exempts span 5 against pulley 2 because the end is mounted on that hub. No general clearance claim is made for that pair.
- The rename used exactly the same rule set and reproduced the compared trajectory channels within 6.8e-14. A synthetic two-receiver connection-set control refused assignment. The earlier SharedNode simulation and the independently reported ProLab result support keeping that refusal. One receiver with two distinct source ports is attributable; two receivers with several sources at one cut is a different problem.

## Where the rule stops

A PlanarRope instance is one taut, inextensible ideal rope. Its optional visual spin supplies no torque law. The existing M4 inertial-rope report documents SplitSheave with independent tensions (16.4404 and 19.8268 N initially), virtual tails, signed rack/gear conversion and a real Revolute/Body shaft. Its Oblique case also shows that an outgoing physical tension can require combining the rope and gear flange flows. Applying one common T across either physical inertial wheel would be incorrect.

The minimal missing semantics for those cases are an explicit mapping from exterior physical span to native rope and gear channels, identification of virtual-tail ports to cancel internally, and the shaft's winding sign and moment reference. With those semantics a through sheave receives centre resultant -T_in*u_in + T_out*u_out and torque s*R*(T_out-T_in). This probe does not infer a shaft map or assign displayed virtual-tail loads to physical receivers. No new inertial case was run. Stop at this boundary; the existing M4 evidence already shows why graph inference alone would overclaim.

Machine-readable 0.50-run-time-fraction samples and all residual maxima are in `routed-rope/rope-attribution.json`, alongside actual instance, flat, MAT, init and operations outputs and the native command log.
