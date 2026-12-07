# Circle–circle contact (`CircleCirclePort`)

`python experiments/contact-circle/verify.py [out_dir]`. Three apparatus and a closed-loop check, chosen to cover both contact senses, two moving and spinning bodies, rolling, slip, impact, release over an arc end and the port's own wrench. Each is checked against a closed form, a native one-dimensional model or a conservation law.

| Model | What it shows | Result |
|---|---|---|
| `RecessRoll` (inside) | A cylinder released at the rim of a semicircular recess in a block that slides on a smooth floor. | **Ideal rolling (`cgeo = 1e4`):** speeds, spin and floor load at the bottom match the momentum and energy closed form to ≤ 2e-4, with 1e-5 of the energy lost to slip.<br>**μ = 0.5:** 18.5 % of the potential-energy drop is lost to slip by the bottom; see below.<br>**Fast start:** release exactly at the arc end, then clean free flight (acceleration −g, spin and block speed constant, no further heat).<br>The port's drawing (arc and spoked disk) is present in the 3-D export. |
| `AxleSpinUp` (outside) | A spinning cylinder on a fixed axle drags a smaller one pressed against it by a force on a sliding axle. | Spins and slip heat equal a 1-D MSL model (`Inertia`, `IdealRollingWheel`, a −1 `IdealGear`, `Brake` with one rim on its support) exactly; final spins, heat and the time slip stops match the closed form. |
| `DiscImpact` (outside and inside, one binary) | Rough oblique Stronge impacts (`frictionInImpact`) between two free spinning disks, and of a disk inside a free hoop. | Linear momentum to 1e-15 and angular momentum to 1e-12. Energy closure (kinetic energy + slip heat − normal work) holds to 4e-9, and every impact is passive. |
| `BallsInHoop` (closed contact loops) | Three free balls in a free hoop, every pair able to collide: six ports, cycle rank 3. OMC's default backend rejected this as structurally singular until the ports wrote their coordinate differences out (2026-12-07). | Builds; 11 hoop and 2 ball-ball impacts in 8 s; linear momentum to 1e-14, angular momentum to 2e-12, kinetic energy after the elastic impacts to 3e-8 J. |

## Ideal rolling and Coulomb friction

The recess case starts with the cylinder's contact on the vertical wall, where the normal force is zero. Pure rolling at that instant needs a finite friction force, so any finite μ slips at first.

At μ = 0.5 the slip costs 18.5 % of the potential-energy drop, and the bottom speed is about 10 % below the textbook value. The textbook "sufficient friction" means the ideal constraint, modelled by `cgeo = 1e4` with the brake still driven by `law.fn`.

Locking the brake with a constant input instead keeps gripping after separation, so it is wrong as soon as a body can leave the surface.

## Notes

- With exact energy conservation the cylinder reaches the far rim exactly at the arc end with zero speed, a grazing case. The rolling runs stop at 0.8 s, before that instant.
- MSL `IdealRollingWheel.radius` must be non-negative; opposite senses need a −1 gear.
- The MSL `Brake` couples its two flanges rigidly, so a relative-slip brake puts one rim on its `support`.
