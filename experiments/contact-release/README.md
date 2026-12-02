# Smooth release from a circular support

A particle starts at rest slightly off the summit of a smooth circular support. Gravity drives it down the outside. One support is fixed and the other translates freely on a horizontal rail. The landing plane passes through the initial circle centre. Lengths are in metres, velocities in m/s, masses in kg, forces in N, time in seconds and angles in radians clockwise from the upward vertical.

Run from the repository root with the pinned Python environment described in the M3 quickstart. Supply a dedicated scratch directory for generated executables, native trajectories and compiler/runtime logs.

~~~powershell
python experiments/contact-release/investigate.py "$env:TEMP/sollab-circular-release"
~~~

| Native formulation | Fixed / moving CVODE steps | Result at initial angle 0.035 rad |
|---|---:|---|
| Supported polar motion, then Cartesian flight | 215 / 245 | Release at 1.45291249 / 1.02887491 s. Landing x = 1.54042031 / 0.81657387 m. |
| Cartesian motion with an acceleration-level normal force | 292 / 253 | Release time within 2 ns and landing within 4 nm of the independent calculation. |
| Unilateral spring-damper, stiffness 10⁴ to 10⁶ N/m | 353–860 / 329–685 | Fixed landing error falls from 0.830 to 0.00925 mm. Moving landing error falls from 0.297 to 0.00312 mm. |
| Position-level circle equation switched to zero force | — | Both executables build. Both encounter a zero divisor at initialization on the supported branch. |

Use phase chaining for an isolated smooth release from an existing constrained apparatus. Transfer the carrier position and velocity together with the particle’s lab position and velocity. Flight starts at local time zero. The script checks both native endpoints against each other, verifies energy and trajectory invariants, and compares against independent momentum, energy, quadrature and projectile calculations.

The acceleration-level example gives a single continuous Cartesian trajectory for this geometry. Its initial radius and radial speed must be consistent. The branch switch is one-way. For compliant contact the clamped force can vanish while the body is still inside the nominal radius. Separate events record force loss and surface clearance. The sweep measures first departure only. Repeated contact would require a separate validation of the loading and unloading law.
