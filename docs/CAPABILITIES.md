# Sollab capability inventory

Scope at `main` `cf74a57`: the reviewed baseline `f462df6` plus Themes A–C, the review corrections and the promoted impact and capture fixtures (see §6–§7 for verification levels). Each row names a worked case and the evidence for its stated regime. **Dual** means native results on OpenModelica 1.27.1 and 1.28-dev. **Dev** means a native investigation on 1.28-dev. **Source** identifies a shipped interface. Browser evidence applies to the specific earlier snapshot in §7.

## 1. Supported physical regimes

| Regime | What the model can do, and where the result ends | Evidence and level |
|---|---|---|
| Ideal planar ropes | Conserve one taut, massless line's length with uniform tension through ordered straight spans and signed circular wraps. Endpoints and pulley centres may move. Routing is prescribed. Degenerate tangents, invalid wraps, clearance violations and loss of positive tension have guards. | `ThreeMovablePulley`, `SixPulleyOblique`, geometry and dynamic refusal controls, [M1 suite][m1] (Dual) |
| Massive sheaves and winding | Gears and shaft inertia transmit unequal tensions. A split route with geared virtual tails handles a migrating tangent. Constant-radius drums pay out and take up line. Verify physical rope power, positive span tensions, traction, winding inventory and tail travel on the selected branch. | `Atwood`, `SplitSheave`, `Yoyo`, `Hoist`, `ElevatedSpool`, [12-assembly study][m4] (Dev) |
| Dry friction and clutch | Native friction locks, breaks away and dissipates heat. For load-dependent friction, project the measured guide reaction onto the contact normal and feed signed load N to an MSL Brake through its normalization scale. The timed rotational Clutch exchanges angular momentum until the disks lock. | `RopeFrictionInclineOscillator`, `ObliqueRopeLoadDependentFriction` [CS1a/b][p2] (Dual). `CoaxialDiskClutch` [survey 2][practice2] (Dev) |
| Rolling and sliding | Material-point slip on a finite moving plank drives friction until rolling locks. Initial backspin is supported on an incline. On a circular bowl a gear imposes pure rolling. Check contact load and static traction along that trajectory. | `CylinderOnMovingPlank` [M2-01–03][m2] (Dual). `InclineBackspinSphere` [survey 2][practice2] and `SphereRollingInHemisphere` [survey 1][practice] (Dev) |
| Unilateral boundaries | A bilateral guide can sustain tension. Guard lift-off at N → 0, rope slack at T → 0 and finite-support edge exit. With friction feeding back into N, derive the sliding branch's normal well-posedness indicator D. CS1c refuses D ≤ 0 even for a positive-N initial state. | [M1 slack controls][m1], CS1b lift-off, CS1c singular/nonunique starts and CS2 plank edge [integration §§2–3][p2] (Dual) |
| Rigid impact | Reset independent free-body velocities at a closing strike. For an already constrained mechanism, symbolic linearization at the frozen strike pose gives normal mobility from the labelled force input and rate output (C·B). Apply a compressive restitution impulse and verify dependent rates, first restart row and departure. A rough strike with retained bilateral constraints uses the coupled normal/tangential two-port. A passive strike is admitted only with ΔK ≤ ε, so the +41/300 J Newton-with-arrest candidate is refused. | `ElasticImpactSlipToRoll` [M2-06/07][m2] (Dual, single strike). Hinged rod, taut pair, guided disk (arrest, slide, crossover), hinged-arm passivity and the rank-one two-port interval [mobility trials and review fixtures][jump] (Dev) |
| Planar compliant contact | `PointLinePort` maps a point and a rotating line to a 1-D normal gap and drives an MSL `ElastoGap`. It applies reciprocal forces and the line moment at the material contact point, with gap rate equal to the material normal speed. Check contact power: the rotating-face imbalance is 4.6e-13 W, while omitting the line torque gives a 399 W error. | `ObliqueWedgeImpact` (Source), fixed and rotating faces, rod on cart [planar-impact fixtures](../experiments/planar-impact/verify.py) (Dev) |
| Compliant and repeated impact | A 1-D ElastoGap at the contact port supplies finite force, stored energy and loss. It can reload and settle under load. The repeated rigid-floor study uses an explicit low-speed cutoff and bounds the omitted bounce tail. | Geared wheel and repeated floor [component trials][hybrid], [rigid cutoff investigation][impact] (Dev) |
| Smooth release and flight | At zero compressive reaction transfer the terminal lab-frame state, including moving-support motion, into a free-flight solve. A radial Prismatic and one-way Brake latch alternatively hold the radius until release in one solve. Check holding capacity, separation and clearance. | Fixed and translating circular supports, chain versus latch [component trials][hybrid] (Dev) |
| Topology-changing phases | Lift off a wall or ledge, merge rigid masses, split a projectile, pick up a chain or activate a string with a measured outward rate. Run each phase with native components and check the event map and the first successor row. String capture on a mechanism with an existing guide imposes the **retained and new rows together**. It then checks every retained velocity row, zero outgoing length rate, the tensile impulse, event energy and an admissible successor tension. Projecting only the new row breaks the retained one; this is a tracked counterexample. | [Topology-change recipes](../experiments/transitions-b/verify_b.py), [B0 capture](../experiments/transitions-b/verify_b0.py), retained-guide capture (√2 N·s, successor √2 N) and the retained-row counterexample in the [review fixtures][jump] (Dev) |
| Circular and corner contact | Couple circular friction to measured normal load, roll through native brake lock, and release at an open bowl rim. Check support margins, stationary corner tipping and sliding-corner release into flight. | [Circular and corner-contact recipes](../experiments/transitions-b/verify_c.py) (Dev) |
| Cutting a string | Open the Brake on an auxiliary radial tether at the cut time. The joint remains in the assembly while its tensile load falls to zero. | `TwinStringCutRodLive` versus post-cut reference, tension and trajectory [survey 2][practice2] (Dev) |
| Rotating frames and variable inertia | Sliding beads on a rotating carrier change the assembly's moment of inertia through their changing radius. The run checks axial angular momentum and the transverse guide reaction as the beads move. | `SlidingBeadsOnRotor` [survey 1][practice] (Dev) |
| 3-D steady rotation | A driven MultiBody rod admits vertical and conical steady branches. Pivot forces, gyroscopic torque and small-nutation frequency are checked over a speed sweep. | `ConicalRotatingRod` and static variant [survey 2][practice2] (Dev) |
| Central gravity and orbits | MultiBody PointGravity and PointMass propagate planar Kepler orbits, with a velocity reset for an impulsive burn or a phase restart for capture with changed mass. Stop at a configured central surface. ConicOrbitView draws the instantaneous osculating conic from the state. | Burn and capture, apsides and periods [orbit study §2][orbit] (Dev). [Promoted burn example](../Sollab/Examples/KeplerianBurnOrbit.mo) (Source) |
| Variable mass | OpenMass1D accepts signed mass inflow and inertial stream velocity through a 1-D control volume in constant axial gravity. Its flanges couple to loads. Check stream momentum, convected energy and mixing or propulsion work. Refuse mass below the positive floor. | `VerticalRocketBurn1D`, `AccretingCartSpringDamper1D` [cookbook §13][book], [mass-flow investigation][orbit] (Dev) |

## 2. Native analysis capabilities

| Question | Native route and evidence |
|---|---|
| Where is equilibrium and how does it change? | Release position starts, prescribe rope length where applicable and initialize zero acceleration per independent degree of freedom. Use symbolic linearization for labelled A/B/C/D, full-A eigenvalues, mode shapes and local stability within a smooth mode. Reinitialize at each branch seed for parameter sweeps and branch derivatives. Guard crossings and friction switches require nonlinear runs. `RopeRest`, `BistableRopeAbsorber`, pendulum and wedge [M3 results][m3] (Dev). |
| Which equations did OMC solve? | Inspect flattened equations with `instantiateModel`, DAE/MathML with `dumpXMLDAE`, and transformations in OMEdit or the generated info JSON. Small residual systems can be taken into SymPy. [Cookbook §9][book], [M3 equation investigation][m3] (Dev). |
| Does the energy budget close? | Read an event-sampled MAT and the same-build exported instance. Count kinetic, gravity and spring/gap energy, dissipator heat, source work and open-system fluxes. Test energy residual and each rope's power against explicit tolerances. Refine the output grid for heat/work. Close continuous phases separately and check rigid jump loss from event-side energies. CS1a/b, wedge, hybrid floor and open-mass examples [cookbook §§10, 12–13][book] (Dev). |
| What does the ledger admit? | The exact whitelist is `SUPPORTED_ENERGY_CLASSES` in the [helper][api]. It covers planar bodies in constant gravity, 1-D masses/inertias, OpenMass1D, linear springs, ElastoGap, supported brakes/frictions/clutches/dampers, force/torque sources, ropes, listed ideal joints/gears, sensors, views and directly connected calorimeters. MultiBody coverage is PointMass with PointGravity or NoGravity. Calorimeter heat is counted once at its source. [Cookbook §10][book], [refusal controls](../experiments/m3-native-analysis/ledger_refusals.py) (Dev). |
| What must the author audit? | Review exact assembly equations, algorithms, initial sections, bindings and physical working-variable modifiers beyond the connection and passive-view exemptions. Missing or stale approvals, unsupported classes/arrays, unresolved conditions, missing channels and histories extending past a latched refusal are rejected. An audit cannot account for custom forces or stores. [Cookbook §10][book] (Dev). |
| What happens at a mode boundary? | Native `when`/`reinit` handles selected-state resets. Ordered initial assertions, runtime refusal latches and termination preserve the boundary state. Check the expected diagnostic, physical boundary and event-side rows. [M2-03/06/07][m2], [CS1b/c and CS2][p2] (Dual), [restart checks][jump] (Dev). |
| What runs in a browser? | The pinned 1.28 WASM study simulated ten unchanged earlier examples, exercised event guards and parameter overrides, and inspected OMEdit-qt animation. Its lightweight Simulator simplified some shapes. The tested `/latest/` build failed WASM instantiation. [Browser report §§4–5][wasm]. |

## 3. Reusable authoring patterns

| [Cookbook section][book] | When to use it |
|---|---|
| §7 Composition | Feed measured N to a Brake, nest slides on moving carriers, couple slip to spin, guard initial/runtime contact and D, gear circular rolling, cut a locked tether or construct a 3-D steady rotor. |
| §8 Equilibrium and modes | Use recipe A for a static point and its local spectrum, B for reseeded parameter and branch sweeps. |
| §9 Equation inspection | Trace a component equation through flattening, symbolic operations and solver transformations. |
| §10 Energy | Export the instance and audit a supported assembly against its native trajectory. |
| §11 Sheaves and drums | Couple shaft inertia to signed load racks or migrating-tangent virtual tails and check traction, material travel and power. |
| §12 Impact and release | Select a reset, mobility-based jump, compliance, two-phase restart or one-way latch for the known contact law. |
| §13 Open mass | Couple signed stream momentum to ordinary translational components and account for boundary fluxes. |
| §14 Topology changes | Terminate at the physical boundary, map and audit the jump, then verify the successor's first native row with `phase_transfer`. For capture on an existing guide, impose the retained rows with the new row. |
| §15 Circular track and corners | Use the measured normal reaction and material slip for curved friction. Check footprint margin, corner tipping and sliding-corner release into flight. |

## 4. Library components

| Shipped interface (Source) | Purpose |
|---|---|
| [Sollab.Ropes.PlanarRope](../Sollab/Ropes/PlanarRope.mo) | Fixed-route ideal constraint, tangent and wrap geometry, frame forces, tension and power. Structural `animateSpan` and `animateSheave` masks hide virtual tails or a duplicate sheave under a spinning disk. Opt-in `allowZeroTension` admits a taut solution at zero tension for capture successors and still refuses compression beyond `zeroTensionTol` (≤ 1e-3 N). The default behaviour is unchanged. |
| [Sollab.Mechanics.PointLinePort](../Sollab/Mechanics/PointLinePort.mo) | Point-to-rotating-line normal-gap adapter (27 lines) for native 1-D contact laws such as `ElastoGap`. |
| [Sollab.Mechanics.OpenMass1D](../Sollab/Mechanics/OpenMass1D.mo) | Two translational flanges, mass and momentum states, stream inputs, power and cumulative balance diagnostics. |
| [Sollab.Visualizers](../Sollab/Visualizers) | BoxView, RodView, SpringView, WeightView, DiskView, ArcWrapView and SheaveView render bound poses or geometry. ConicOrbitView renders bounded, near-parabolic, hyperbolic and radial branches within its drawing window and hides invalid inputs. |
| [Sollab.Geometry](../Sollab/Geometry) | `framePoint`, `signedTangent`, `placeTangentNode` and `wrapSweep` construct parameter-coupled placements, tangents and wraps. |
| [tools/sollab_analysis.py][api] | `open_model` loads/builds, `operating_point` returns the initialized row and labelled linearization, `spectrum` classifies eigenvalues, `mode_shape` normalizes selected coordinates, `export_energy_instance` records the assembly, `energy_ledger` checks its budget and `phase_transfer` applies named restart starts and checks the successor's first row. 530 lines, with no physics beyond the ledger's listed classes. |

## 5. External reuse

Prefer PlanarMechanics bodies and joints, MSL translational/rotational components and MultiBody worlds and masses where they express the physical law. CS1/CS2 demonstrate native composition without new equations of motion. [Phase 2B report §1][p2] (Dual).

Use mech_sb as an independent oracle for a matching supported scene, comparing pose, reactions and tensions as well as frequencies. It can also supply the actual impulse through `solve_constraint_activation_impulse` when the author supplies the mass matrix, signed active rows and incoming velocities. The author must supply **all** retained active rows, not only the newly activated ones. Verify that jump independently, check the native restart, and do not use the same kernel as both the runtime jump and the sole oracle. [M3 decisions][m3], [geared-wheel comparison][hybrid], [cookbook §12][book] (Dev).

## 6. Remaining limitations and known gaps

| Boundary | Evidence and consequence |
|---|---|
| Contact and impact | Rigid re-entry and simultaneous unilateral strikes lack a general qualified active-set rule. The rank-one two-port leaves the impulse split nonunique: admissible J_right lies in [0, 7.905) N·s. Energetic (Stronge-type) restitution is cited from a matched collaboration calculation but not integrated natively. `PointLinePort` covers point-to-line compliant contact; curved-profile and multi-point contact are not covered. `IdealizedContact` is a candidate only where it would replace custom work. [Review fixtures][jump], [cookbook §12][book]. |
| Toppling | Footprint margin, the static corner pivot and sliding-corner release are checked separately. A continuous load ramp that activates the edge `Revolute` at the tipping threshold is not yet demonstrated. [Corner-contact recipes](../experiments/transitions-b/verify_c.py). |
| Rope capture and winding | A newly taut line needs a capture law, tensile impulse and consistent restart. The [native capture qualification](../experiments/transitions-b/verify_b0.py) recovers impulse, outgoing speed, and kinetic loss, and verifies the opt-in zero-tension successor. The rope retains its fixed route and length. A slack phase and its activation law are supplied separately. Changing winding radius, layering and re-engagement need additional laws. [Constrained-impact study][jump], [PlanarRope guard](../Sollab/Ropes/PlanarRope.mo), [cookbook §§11–12][book]. |
| Symbolics and ledger | Automatic symbolic reduced mass/stiffness matrices for rigid bodies joined by ropes remain open. The ledger covers listed 2-D/1-D assemblies and the MultiBody point-mass exception above. It cannot infer energy from custom equations or account automatically for impulsive losses. [M3 decisions][m3], [cookbook §§9–10, 12][book]. |
| Long-track viewing | Camera aspect and framing can make a moving body hard to resolve over a long track. The current workflow uses manual OMEdit camera controls. [Cookbook §1][book]. |
| Ledger regression for OpenMass1D and point gravity (resolved) | The earlier private validation stopped in SciPy's MAT v4 writer after its positive cases. It is repaired and tracked as [`ledger_openmass_orbit.py`](../experiments/m3-native-analysis/ledger_openmass_orbit.py): 8/8 positive closures and 8/8 negative controls (mis-signed `q`, `v_stream`, `E_int`; unaccounted impulse; unlisted force; impulsive orbit burn) pass on OMC 1.28-dev. |

## 7. Verification status

| Scope | Recorded coverage |
|---|---|
| M1 — Dual | 29/29 rope qualification cases on each runtime, including analytic mechanics, geometry, visualization and intentional refusals. [Suite and case results][m1] |
| Phase 2A — Dual | 7/7 on each runtime for plank slip/roll, rod reactions and elastic impact, including parameter overrides, animation invariance and refusal controls. [Suite and case results][m2] |
| Phase 2B — Dual | Rope/friction/rolling composition, event times, refusal and animation checks passed on both runtimes. The independent 1.28-dev rerun passed 51 oracle checkpoints. [Integration report §3][p2] |
| M3 and later investigations — Dev | M3 equilibrium, spectra, sweeps and ledger checks, 12 §11 assemblies and refusal controls, impact/release and constrained restarts, both practice surveys, orbit and mass-flow investigations. Promoted conic/open-mass checks pass, and the ledger-extension regression is tracked and complete (8 positive and 8 negative controls, §6). The practice surveys propagate failed checks. Ledger checks with reviewed audit lists report qualification evidence, and automatic audit probes report exploratory results. [M3][m3], [M4][m4], [hybrid][hybrid], [mobility][jump], [survey 1][practice], [survey 2][practice2], [orbits and mass flow][orbit] |
| Review corrections and consolidated tree — Dev | The independent review's false-success cases now fail: strict-taut and low-friction unexpected successes, a 1 W live-cut loss corruption and a two-sample free wedge all exit 1. The genuine wedge reaches its analytic boundary at 0.882285 s. Qualification fixtures use reviewed `expected_audits.json` lists. The combined tree `e2cf805` (identical to `main` `cf74a57`) passed 25/25 checks: M1 29/29, Phase 2A 7/7, Phase 2B 51/51, all experiment verifiers, `checkModel` over 28 classes, link integrity and a privacy scan. |
| Scaling — not measured | No claim for large rope networks (for example 100 pulleys). Measure on a real larger system before changing any algorithm. |
| Browser — pinned WASM | 10/10 examples from `4506c34` on the recorded 1.28 browser build. Browser qualification of the consolidated package remains open. [Build identity and model matrix][wasm] |

[m1]: ../tests/m1_planar_rope/README.md
[m2]: ../tests/m2_jee_mechanics/README.md
[p2]: phase2b/PHASE2B-INTEGRATION-REPORT.md
[m3]: milestone3/M3-STATUS.md
[m4]: ../experiments/m4-inertial-rope/M4-GAP-REPORT.md
[practice]: ../experiments/mech2-practice/README.md
[practice2]: ../experiments/mech2-practice-2/README.md
[hybrid]: ../experiments/hybrid-events/README.md
[jump]: ../experiments/constrained-impacts/README.md
[impact]: ../experiments/impacts/README.md
[orbit]: ../experiments/orbits-massflow/README.md
[wasm]: WASM-BROWSER-COMPATIBILITY.md
[book]: AUTHORING-COOKBOOK.md
[api]: ../tools/sollab_analysis.py
