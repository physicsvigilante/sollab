# Spring–pulley system with block lift-off (catalogue-driven composability trial 2)

Block A (mass `m_A`) slides on a smooth table. A taut line over a fixed pulley joins it to a hanging block B (`m_B`). A spring (`k`, natural length `L`) runs from a support a height `L` above A's start point to A: at release it is vertical and unstretched. Released from rest, A moves toward the pulley, the spring tilts and stretches, and its upward pull `k dL cos(theta)` grows until the table normal force on A reaches zero. Question: speed of A at that instant. Generic description, own parameter values; the mapping to the source is private.

## Composition (no authored equations of motion)

| Role | Component | Origin |
|---|---|---|
| A on the table, B hanging, supports | `PlanarMechanics` `Fixed`, `Prismatic`, `Body` | existing, as `SpringRedirectedRope` |
| line over the pulley | `Sollab.Ropes.PlanarRope` (one pulley, `s={-1}`) | existing, as `SpringRedirectedRope` |
| spring from a fixed support to a moving point | `Revolute` + `Prismatic(useFlange)` + `Revolute` + MSL `Translational.Spring` | existing, cookbook §2 / `ObliqueSpringRing` |
| table normal force | `-railA.frame_b.fy` | existing, as `SpringRedirectedRope` |
| lift-off | `when N_table <= 0 then terminate(...)` | existing idiom |
| visuals | `BoxView`, `RodView`, `SpringView`, `WeightView` | existing |

## Governing relations (independent derivation in `oracle.py`)

Spring length `s = sqrt(L^2 + x^2)`, stretch `dL = s - L`, `cos(theta) = L/s`.

- Normal force `N = m_A g - k dL cos(theta)`; string is horizontal at A, so B does not enter N.
- Lift-off (`N = 0`): `cos(theta*) = 1 - m_A g/(k L)`, `dL* = L(1/cos(theta*) - 1)`, `x* = L tan(theta*)`.
- Energy: `(m_A+m_B) v^2/2 = m_B g x - k dL^2/2`, so `v*^2 = (2 m_B g x* - k dL*^2)/(m_A+m_B)`. With equal masses this is `v*^2 = g x* - k dL*^2/(2m)`.
- Base case (own values `m_A = 0.40 kg`, `m_B = 0.35 kg`, `k = 45 N/m`, `L = 0.45 m`, `g = 9.81 m/s^2`): `cos(theta*) = 0.80622`, `dL* = 0.10816 m`, `x* = 0.33021 m`, `v* = 1.5237 m/s`, lift-off at `t* = 0.3874 s`.

## Lift-off boundary (two distinct conditions)

1. **Lift-off can happen only if `k L > m_A g`.** For `k L <= m_A g` the table force never vanishes for any stretch. As `k -> (m_A g/L)+` the lift-off distance `x*` diverges, so on a finite table the practical threshold is higher.
2. **A must reach `x*` before turning back:** `v*^2 > 0`, i.e. `m_B > m_B,reach = k dL*^2/(2 g x*)` (0.0813 kg in the base case). Below it A turns round at `x < x*` and oscillates with `N > 0`. `x*` and `cos(theta*)` do not depend on `m_B`; `v*` rises with `m_B`.
3. `v*` is not monotonic in `k` (maximum near 23 N/m for the base masses).

Validity: smooth table, point-like A, massless inextensible line that stays taut (`T = 1.83..3.18 N` here), massless smooth pulley of small radius, linear spring, rigid support, run ends at lift-off (flight is not modelled), finite table (assert).

## Evidence

`python verify.py`: 10 checks pass (`results.json`): base case against the closed form to 1e-9; SymPy derivation of `cos(theta*)`; native vs SciPy ODE oracle (19 random parameter sets: |dt*| 2e-9 s, |dv*| 3e-8 m/s, |dN| 4e-13 N along the whole trajectory); energy closes to 1e-8 J; both boundaries bracketed natively (`k = 0.97 k_c` vs `3 k_c`; `m_B = 0.95` vs `1.05 m_B,reach`); negative control.
`python mech_sb_check.py`: mech_sb's exact instant solve at five positions along the trajectory (normal force, tension, acceleration) agrees with the native run to 1e-7 (7e-6 where the native output is linearly interpolated), and refuses at `x*` (N = 0) and beyond (N < 0).
`figures_data.py` + `figures_plot.py` give `figures/liftoff_investigation.png` (lift-off point vs k, regime map in (k, m_B), baseline time history).

## Use
`show-animation.ps1 -Model SpringPulleyLiftoff` opens the OMEdit animation (the run ends by itself with the lift-off message); change `m_A, m_B, k, L, g, R_p, x_pulley` in the Variables Browser or with MCP `resimulate`.
