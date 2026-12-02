# Hybrid events built from components

A reaction-triggered brake can release a circular constraint in a single native model. A reset of two independent component velocities can resolve a strike on a geared rolling wheel. Both conclusions apply to the geometries and active constraints below.

Run `python build.py <scratch>` followed by `python verify.py <scratch>` in the repository's OMPython analysis environment. The build uses the repository toolchain paths, OMC 1.28.0-dev-2213, MSL 4.1.0 and the pinned PlanarMechanics checkout. Each case has its own binary, unfiltered MAT and logs. The statistics below are CVODE steps at requested tolerance 1e-10. State counts and solver cost can change with the assembly, output grid and compiler.

## Decision table

Author effort is source lines including model delimiters and excluding inherited models. The shared circular setup takes 18 lines for the world, support and optional guide plus 11 for the pivot, spin bearing and body. The radial slider adds 9. The wheel transmission takes 22. The flight starts and the reset inputs are explicit.

| Component route | Written addition | Observed outcome and choice |
|---|---|---|
| Rigid circular support followed by free flight | 8 lines supported, 8 flight, 6 or 8 named values, 2 solves | Fixed release 1.45291249 s, landing x 1.54042031 m, 136 + 23 steps. Translating release 1.02887491 s, x 0.81657387 m, 156 + 23 steps. Choose when the next phase has different components. |
| One-way radial latch | 9 lines over radial assembly, 1 solve | MSL Brake held the radius until measured radial reaction crossed zero. Fixed/moving landings and release states agreed with the chain within 2e-6 SI. 252/277 steps. Applicable with sufficient static brake capacity and no subsequent re-entry. |
| Radial compliant contact | 8 lines over radial assembly | ElastoGap between radial joint and its support. At 100 kN/m, fixed/moving landing errors +90/+31 micrometres, 297/340 steps. The unilateral law can reload on compression. These trajectories each leave once. |
| Equal-mass elastic strike with a finite spring on the target | 13 lines total, 2 component resets | At 0.1 s the striker stops, target takes 2.7 m/s, third cart retains zero speed. Peak compression 0.410624 m. 124 steps to 0.55 s. |
| Rigid strike on a rolling hoop | 10 lines over wheel, 2 component resets | Position-level gearing enforces ideal rolling. Reset the selected wheel translation and projectile velocity with the projected impulse. OMC reconstructs spin consistently. 18 steps. |
| Compliant strike on the same wheel | 8 lines over wheel | At 1 MN/m with damping calibrated to the clipped contact law, post velocities agree with the rigid map to 1e-5. 313 steps. Use for finite force history and integrated support impulse. |
| Component mobility and restart | 9 lines for force probe, 5 for approach, 4 restart fields | 20 steps for unit-force solve, 8 for approach, 5 for unforced restart. Useful for this constant geometry with known active set and zero bias. |
| Repeated compliant floor impact | 12 lines total | 9 contact entries including the final persistent episode, 17 solver events and 3811 steps to 3.4 s. Settles at 0.161865 mm compression. The stopping load is carried by the gap. |

The earlier hand-written studies additionally tested a repeated rigid reset with cutoff and bounded tail, a prescribed impulse followed by slip-to-roll, Hunt–Crossley contact, a position-level switch and an acceleration-level switch. Their timings and failure modes apply to those implementations. This experiment qualifies the component routes listed in the table.

## Transfer and checks

The supported body uses a free spin bearing at the rod tip so its inertia does not load the pendulum coordinate. The terminal reaction is the projection of the body's measured frame force on the outward radial direction. The runner requires the release termination message. It copies lab `bead.r[1:2], bead.v[1:2], bead.phi, bead.w` into `x0,y0,vx0,vy0,phi0,w0`. Moving flight also takes `X0,U0` for the guide position and velocity. Each compiled next phase receives a fresh `-override`. All six or eight values are checked on its first native row. For global time add the support terminal time to flight-local time.

For the wheel, the port velocity is −0.6 v + R ω. Its transmission and ideal rolling gear are connected to a mass and inertia. A unit two-flange force applied across the strike port yields the changes per unit impulse in wheel velocity, spin and shot velocity. Native inverse effective mass was 2.512/kg. The reference restitution gives J = 5.063694 N s. Direct gap force integration also recovers the ground impulse −1.012739 N s. The restarted model takes only the two independent positions and two independent velocities. It reconstructs the dependent spin through the same gear. Simultaneous unilateral contacts, changing friction mode during impact and arbitrary choices of reinitialized dependent states are outside these trials.

For a circular support the radial assembly supplies the changing line of action. For broader use the smallest reusable contact part would expose two planar frames, center distance and radius sum, and couple that distance through a power-conserving adapter to a 1-D gap. It must transmit equal opposite forces, leave frame rotation free and specify behavior at coincident centers. A point-to-plane version needs a signed distance along the plane's normal and application-point moments. Neither a general surface-contact detector nor a rigid re-entry solver was tested here.

The floor ledger counts unilateral potential and native dissipated heat. A nonlinear run exercises independent reference force and length with exponent 1.5. At a 25 microsecond floor output interval the linear ledger's worst closure error was 0.000397 J. Three negative controls trigger a refusal: suppressing the measured heat channel in a copy, imposing zero energy tolerance, and omitting the audited gravity equation. A finite contact duration and gravity during contact affect rebound speeds.

Keep transfer experiment-local. In the tested inline version release needed two Python statements for run and readback. A local wrapper reduces these to one. Wheel restart needed one run and two readback checks for positions and velocity. The wrapper still needs four explicit bindings and a dependent-spin check. The physics-specific map, event validation, and global time remain necessary in either form. This saving does not justify a library-wide transition API.
