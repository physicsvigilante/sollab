# Impulse mobility from a native linearization

## Review controls

| Fixture | Instantaneous law | Supported successor and limits |
|---|---|---|
| RailDisk | On the retained vertical rail, Newton normal restitution e = 0.5 and an arrest-first impulse cone. Measure both columns of the signed mobility by symbolic linearization and unit-force probes. | At μ = 0.4 the material point arrests tangentially, at 0.1 it slides, and at 12/41 the candidates coincide. All three native restarts separate. At e = 0.9, μ = 0.2 the diagnostic candidate gains 41/300 J. The passive recipe refuses it. |
| BeforeCapture → RetainedCapture | A 1 kg guided mass arrives at (0,1) m moving upward at 1 m/s. Its anchor is (−1,0) m. At prescribed full extension, solve plastic simultaneous capture with the horizontal-velocity row and the unit length gradient. A constant 1 N upward force acts on both phases. | The mass stops. The guide supplies +1 N·s horizontally and the string transmits √2 N·s. The event loses 0.5 J. A strict fixed-length successor maintains √2 N tension and +1 N guide force over the verified millisecond. |
| Retained-row counterexample | Unit Cartesian inertia, incoming (0,1), retained row (1,0), new row (1,1). Project onto both zero-rate constraints. | The compatible instantaneous velocity is (0,0). New-row-only projection gives (−½,½) and violates the guide. The case above supplies the physical successor. |
| Unequal-mass capture | Plastic length-rate arrest for free 1 and 3 kg masses. | Both coast at 0.25 m/s with the explicit zero-tension option. J = 0.75 N·s and ΔK = −0.375 J. The [B0 model and verifier](../transitions-b/verify_b0.py) also check sustained slackening refusals. |

RailDisk.mo retains the exact [public fixture](https://github.com/physicsvigilante/mech_sb/issues/1#issuecomment-7349613868) bytes (SHA-256 `89120fefb4003b7b7563d27b95ae79ba36e1ab822cb952a849b0a296c91b63ff`). The capture matches the [published guide geometry and load](https://github.com/physicsvigilante/mech_sb/issues/1#issuecomment-7351425172).

For a rigid strike on an existing, unchanged bilateral assembly, expose a work-conjugate force input and normal-speed output. At the pre-impact configuration the force column of B gives the jump in selected state per unit impulse. The normal-speed row gives inverse effective mass K = C_rate B in 1/kg. The velocity feedthrough D_rate was zero. Asking OMC for the derivative of that same output also exposed D_der_rate = K. Select rows by name. In the derivative-instrumented build OMC put the acceleration output first.

## Reproduce

From this directory run `python -B build.py <scratch>`, `python -B verify.py <scratch>` and `python -B verify_review.py <scratch>` using the [Milestone 3 Python environment](../../docs/milestone3/QUICKSTART.md) with OMPython, NumPy and the repository's pinned native toolchain. Use a short, writable scratch path dedicated to these builds. The nine binaries and their native CSVs, matrices and logs stay there. Each original strike trial starts at a specified contact boundary with a fixed smooth stop at the initial strike-point height. Impact localization is outside this experiment. Restitution is 0.55. Verification reads the first row after native reinitialization, then checks positive gap at every positive sample through 1 ms.

| Assembly | Symbolic K (1/kg) | Strike impulse (N s) | Consequence checked at restart |
|---|---:|---:|---|
| Hinged uniform rod, tilted 0.3 rad, strike 1.05 m from pivot | 0.6987612901 | 4.450189666 | Angular speed changes from -2 to +1.1 rad/s. Pivot impulse on the rod is (-1.64900275, +0.88058794) N s. |
| Same rod, horizontal, strike 0.8 m from pivot | 0.4444444444 | 5.58 | Both pivot impulse components vanish at the centre of percussion. |
| Two vertically guided masses, one taut rope over a fixed pulley | 0.2 | 13.175 | Left velocity changes from +1.7 to -0.935 m/s. Right velocity reverses to +0.935 m/s. Rope transmits +7.905 N s in tension. |

Angular momentum about the hinge gives pivot inertia 1.44 kg m² and vertical moment arm h = arm cos(q). Thus B_w = h/1.44 and K = h²/1.44. At horizontal incidence the percussion distance is 1.44/(3 × 0.6) m. At tilt the COM velocity rotates with the rod, so both components matter. On the rope, v_right = -v_left gives inertia 2+3 kg for the left coordinate. A downward impulse is required for this approaching left mass to maintain a tensile rope impulse. The native support force and tension differences between the unit and zero runs give independent reaction readbacks when multiplied by J.

## Effort per boundary

Counts below are core physical source lines or calculation statements. Build, logging, row selection, independent checks and common two-parameter restart are excluded. The rod has 21 model lines, the pair 24, including the probe instrument. Quantities that must agree across representations matter more than the line count.

| Assembly | Route | Core authoring over an existing assembly | What the run supplies |
|---|---|---|---|
| Rod | Linearize | 5 model lines for input, rate, world force, connection and signed binding. One linearization and three calculations for K, J and new state. | B, C, D, labels, operating state. No pivot inertia or moment arm calculation. |
| Taut pair | Linearize | Same 5 lines, with the left guide flange enabled. Same four operations. | Reduced velocity response, opposite mass motion reconstructed on restart, wrap state preserved. |
| Rod | Unit probe | Same force port and speed measurement, add one acceleration observable and a force offset parameter in the existing declaration. Two first-row evaluations, two acceleration differences, J and velocity update. | Differential angular and normal acceleration at identical pose and speed. |
| Taut pair | Unit probe | Same instrumentation and six operations. The left guide already carries the flange. | Differential left and normal acceleration with gravity bias cancelled. |
| Rod | Direct ambient solver | 4 statements for diagonal M, three assembled rows, velocity vector and solve. Supply COM mass/inertia, rotated pivot and strike arms, velocity order and signs. | Two pivot multipliers, strike impulse and three post velocities. |
| Taut pair | Direct ambient solver | 4 statements for diagonal M, two assembled rows, velocity vector and solve. Supply two masses, rope and strike signs, velocity order. | Rope and strike impulses and both post velocities. |
| Rod | Prepared joint snapshot | No matching producer measured. Existing hinged producer admits a free particle striking a surface on a hinged body. | Native mass binding and gradient rows for its own compiled source scene. |
| Taut pair | Prepared activation | No matching producer measured for this fixed-stop strike on an already taut rope. | On a separately admitted slack-string activation the prepared successor supplies generalized mass and activated length gradient. |

For the native route read the measured pre-impact speed and apply J = -(1+e) rate/K, then x_plus = x_minus + B J. This finite update requires force-affine rigid mechanics and selected velocities linear in physical speed at frozen pose. Both assemblies explicitly select their guide or hinge coordinate. The rope also selected its wrap angle with zero input response. Set only q0 and w0 in these restarts. Check the actual initialization map, position continuity, reconstructed body velocities, approach, compressive strike, restitution, separation, and tensile rope impulse and post tension where relevant. The compiler's state labels alone do not establish a writable runtime parameter for each state.

The numerical fallback changed K by at most 3.4e-9 /kg across the three trials. Symbolic linearization avoids choosing a perturbation size. The unit probe must difference accelerations at the same operating point because gravity and velocity-dependent acceleration persist at zero effort. Integrating constant force over finite time would move the tilted rod and change its moment arm.

For several ports use K = C_rates B_ports. For independent active rows under a simultaneous common Newton law solve K J = -(1+e) rates and check every multiplier, outgoing rate and inactive gap. TwoPorts applies downward force on the left and upward force on the right. Both speeds approach the paired stops at 1.7 m/s. The native 2-by-2 matrix has every entry 0.2 /kg and rank one. Any admissible nonnegative split totalling 13.175 N s gives the same post velocity under the rate equations. Right-body momentum requires rope impulse 7.905 minus the right strike impulse in N s. Strict tensile transmission permits right impulses from zero up to, but excluding, 7.905 N s. Both the left-only and equal splits satisfy that test. The rate law alone cannot choose it. Unilateral active-set selection, friction, changing geometry during a finite collision and conditioning need separate treatment.

A newly taut rope changes the velocity constraint. A pre-impact slack assembly can provide unconstrained mobility if the rope itself is exposed as a conjugate force and length-rate port. At full extension impose zero outward rate for plastic capture, verify tensile impulse, then initialize the taut successor and check its tension. Linearizing the already taut assembly in the length direction projects away precisely the velocity to be removed. A permanent PlanarRope component cannot model the slack approach. The fixed-active-set trials above do not localize or implement that transition.

Prefer symbolic linearization on an existing native assembly and the matched prepared producer when the reference engine already owns the complete scene. Direct ambient solves are economical when the masses, rows and reaction impulses are wanted explicitly. The symbolic rod and pair trials use `operating_point` to obtain B, C and D with ordered state, input and output labels from the same native linearization. Both trials share the impulse calculation in `trial` and verify it against the separate native unit-force probe.
