# Findings — Exploration 03

Inspired by a privately held exercise (problem index M04); the source locator is kept outside this public repository. Source assumptions and model scope in README.md.

Executed commit [f90155d](https://github.com/physicsvigilante/sollab/commit/f90155d6e1124a3ddda50fde81d82d25f2df1912), [Actions run 46461388449](https://github.com/physicsvigilante/sollab/actions/runs/46461388449), job 141998270557, [artifact 15399950706](https://github.com/physicsvigilante/sollab/actions/runs/46461388449/artifacts/15399950706). GitHub-reported artifact SHA256: 52e71ba3120de66a409fd12683cdff82b749201121c77dda2f73a182c12d73f5. Artifact retention: seven days.

All three cases passed the case-specific predeclared numerical, event and physical checks.

| Initial contact offset from left edge | Samples | Rolling begins (s), observed | Exit (s), observed | Heat at exit (J) |
| ---: | ---: | ---: | ---: | ---: |
| 0 m | 1356 | 2.500000000000074 | 6.750000000001871 | 25.00000000000085 |
| 20 m | 556 | 2.500000000000074 | 2.750000000001612 | 25.00000000000085 |
| 30 m | 229 | not reached | 1.127016653793618 | 17.45966692416033 |

Initial signed tangential relative acceleration -4 m/s^2. Baseline final cylinder and plank velocities -2.5 and -7.5 m/s; angular velocity +5 rad/s for chosen R=1 m (clockwise positive). The native friction mode becomes stuck in relative surface coordinates at 2.5 s while both bodies continue translating and the cylinder continues rotating. There is no residual applied horizontal force after locking. Baseline final relative slip approximately -2.95e-13 m/s. At early exit, slip is still +5.4919334 m/s. Largest reported absolute differences from analytical trajectories below 1.1e-12 in their respective SI units; momentum residual <=3.6e-15 kg m/s, energy residual <=1.1e-12 J. These are observed discrepancies for this simple piecewise polynomial model, not certified bounds.

## Authorability and scientific lessons

The native MSL gear with moving translational support maps x_c-R*phi to a contact travel coordinate, while the native SupportFriction with moving support compares its derivative to the plank velocity and transmits equal/opposite forces. No authored friction switching law. The geometric coordinate x_c-x_p is separate. The author supplies the edge-crossing termination condition: native friction does not infer a finite contact geometry from the mass components. The friction heat port and thermal capacitance account for the dissipated energy.

The original exercise does not dimension the initial offset or state the cylinder's inertia factor. The source's intended answers follow with a uniform solid cylinder, g=10 m/s^2, and initial ideal point contact at the left edge. Midpoint and early-exit variants show why the assumptions are material; in particular one of the source's sub-questions is not uniquely determined by its text alone. The signed acceleration refers to relative tangential slip, not the full vector acceleration of a material point (which has a normal component once spinning).

The simulation terminates at first edge crossing; no falling, tipping, finite patch or subsequent impact physics are modelled. The idealized planar rolling model presumes sustained normal contact mg before edge departure. No production engine added, no other repositories modified. Windows execution remains untested.
