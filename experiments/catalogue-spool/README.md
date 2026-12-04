# Stepped spool on a free plank on an incline (catalogue-driven composability trial)

A stepped spool (outer radius `Ro`, winding radius `r`, inertia `J`) rests on a plank that slides freely on a frictionless incline. A line is wound on the inner core, leaves it parallel to the incline and is anchored uphill. Spool–plank friction is native Coulomb friction (`mu_s`, `mu_k`). The question asked: spool angular acceleration, and for which `m/M` the plank ascends, descends or stays put.

Generic description with our own parameter values. Mapping to the source problem is kept in the private assessment folder, not here.

## Composition (no authored equations of motion, no authored friction law)

| Role | Component | Origin |
|---|---|---|
| incline frame, plank and spool joints, bodies | `PlanarMechanics` `FixedRotation`, `Prismatic(useFlange)`, `Revolute(useFlange)`, `Body` | existing, cookbook §3 |
| line wound on inner core, parallel to incline | `IdealGearR2T(useSupportT)` + `Translational.Fixed` | existing, cookbook §11 |
| contact slip coordinate `x_c + Ro*phi - x_p` | `IdealGearR2T(useSupportT)` on the moving centre | existing, as in `03-cylinder-plank` |
| stick/slip with static peak and kinetic level | `SupportFriction(useSupport)` supported by the plank flange + `HeatCapacitor` | existing |
| visuals | `Sollab.Visualizers.BoxView/DiskView/RodView`; joint boxes `animate=false` | existing, cookbook §4 |

Only adaptation: the *combination* (two gears on one shaft, one of them referenced to the moving spool centre, friction referenced to the moving plank). The line is parallel to the incline, so the normal load on the spool is exactly `m g cos(theta)`; a constant-load friction table is therefore exact here (unlike a spool whose line has a normal component).

## Governing relations (derived independently, see `oracle.py`)

Down-slope positive, `d = Ro - r`, `D = J + m r^2 + M d^2`:

- line at rest at the tangent point: `a_c = r*alpha`; contact: `a_p = a_c - Ro*alpha = -d*alpha`
- `alpha = g sin(th) [m r - M d] / D`, `a_p = -d*alpha`
- plank **ascends** if `m r > M d`, **descends** if `m r < M d`, stays put if `m/M = (Ro - r)/r`. Independent of `theta`, `J`, friction. For `Ro = 2r` this is the equal-mass condition `m = M`.
- traction on the plank is always up-slope (`f = M g sin(th)(J + m r Ro)/D > 0`), so friction on the spool is always down-slope
- pure rolling requires `mu_s >= mu_min = (M/m) tan(th) (J + m r Ro)/D`
- slipping (`mu_s < mu_min`, kinetic traction `mu_k m g cos th`): `alpha_s = [r m g sin th - mu_k m g cos th (Ro-r)]/(J + m r^2)`, `a_p = g sin th - mu_k (m/M) g cos th`; plank ascends iff `tan th < mu_k m/M`
- validity: taut line (`T > 0`), `N > 0`, spool on the finite plank (asserts end the run), constant radii (no layering), rigid bodies, point contact

## Two different reversal boundaries
| Regime | Condition | Plank ascends iff |
|---|---|---|
| pure rolling, `mu_s >= mu_min` | friction irrelevant | `m r > M (Ro - r)` (radii and masses only) |
| slipping, `mu_s < mu_min` | kinetic traction `mu_k m g cos th` | `tan th < mu_k m / M` (angle, `mu_k`, mass ratio only) |

Both are verified natively (`verify.py` checks 3 and 8). Recipe, initialization pitfall and `contact.mode` convention: cookbook §11.

## Evidence

`python verify.py` (pinned tool-env, headless OpenModelica 1.28-dev): 11 checks, all pass (`results.json`). Native vs independent SymPy Newton–Euler solve: baseline error 3e-15; 45-case Ro = 2r grid 3e-15; 24 random (r, Ro, m, M, J, theta) points 1e-14; plank-reversal and `mu_min` boundaries located natively; slip regime vs kinetic-friction oracle; static peak holds a roll that kinetic friction alone could not; energy including friction heat closes to 1e-9 J; negative control rejects a 5 % mass error.
`python mech_sb_check.py`: independent exact instant solve with mech_sb at an exact rational point (theta = atan(3/4)): native and mech_sb agree to 1e-15 in plank acceleration, spool acceleration, angular acceleration, tension and required traction; mech_sb refuses the rolling assumption when `mu_s` is below the required value and certifies it just above.
`figures_data.py` + `figures_plot.py` produce `figures/spool_investigation.png`.

## Use

OMEdit 1.28-dev: load `SpoolOnPlank.mo`, `Simulate with Animation` (Track A helper `show-animation.ps1 -Model SpoolOnPlank`), then change `m, M, J, r, Ro, theta, mu_s, mu_k` in the Variables Browser (or MCP `resimulate`). `StopTime` 0.8 s; the run ends with an assertion when the spool leaves the plank or reaches the wall.
