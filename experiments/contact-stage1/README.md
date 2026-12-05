# Stage 1 Frictionless Contact Benchmarks (`experiments/contact-stage1`)

Minimal example models and verification suite for `Sollab.Mechanics.UnilateralStop1D`, `Sollab.Mechanics.PointCirclePort`, `Sollab.Mechanics.PointLinePort` (with optional `tangent` flange), and `Sollab.Ropes.PlanarRope(useLengthPort = true)`.

## Models in `ContactStage1.mo`

| # | Model | Components | What it verifies |
|---|---|---|---|
| 1 | `SlideOff` | `PointCirclePort` (`inside = false`) + `UnilateralStop1D` | Smooth exterior release on 3 warm parameter sets (`cos(phi_rel) = (2/3)cos(phi0) + v0^2/(3gR)`), gap drift, energy conservation |
| 2 | `LoopTrack` | `PointCirclePort` (`inside = true`) + `UnilateralStop1D` | Interior loop-the-loop release (`cos(theta_rel) = (2gR - v0^2)/(3gR)`) and `E - law.work` closure across plastic re-impact |
| 3 | `Bounce` | `PointLinePort` + `UnilateralStop1D` | Finite bounce-to-rest at `e = 0.6` (`18` impacts, `law.work == dE`) and `tau = 1e-4` vs `1e-5` linear $O(\tau)$ convergence at `e = 0.9` |
| 4 | `PendulumPeg` | `PointCirclePort` + `UnilateralStop1D` through `Revolute` | Constrained hinge restitution `-w+/w- = e` for `e = 0.5, 0.8, 0.0` on one binary |
| 5 | `ZeroGCapture` | `PointLinePort` + `UnilateralStop1D` (`g = 0, e = 0`) | Latched `gRef` prevents critically-damped Baumgarte self-ejection past `t_cap + 1/w0` |
| 6 | `SolCoupledPlastic` | Two `PointLinePort` + `UnilateralStop1D` (`g = 0, e = 0`) | Sol's $W = [[1, 0.8], [0.8, 1]]$ coupled-plastic bar: `u- = (-1, -0.1) -> J = (1, 0), u+ = (0, 0.7)` and `u- = (-1, -0.9) -> J = (7/9, 5/18), u+ = (0, 0)` |
| 7 | `NegativeStart` | `PointLinePort` + `UnilateralStop1D(contactStart = true)` | Fail-closed refusal when initialized in contact under tension (`N < -NTol`) |
| 8 | `QuinticRelease` | `PlanarRope(useLengthPort = true)` + `UnilateralStop1D` | $k = 3$ quintic taut-to-slack release (`mech_sb#1#62`): triple root at $t^* = \pi/4$, $\Phi(\tau) = \tau^5/40 - \tau^7/168 + \cdots$, zero `PlanarRope.totalPower` |
| 9 | `CartBobCatch` | `PlanarRope(useLengthPort = true)` + `PointLinePort` + two `UnilateralStop1D` | Two-layer admissibility catch (`mech_sb#1#63`): above floor `(3/5, +4/5)` lifts cart (`J_floor = 0, J_rope = 1.2, vy+ = +0.32`), below floor `(3/5, -4/5)` stays seated (`J_floor = 40/31, J_rope = 50/31, vy+ = 0`) |
| 10 | `D1Atwood` | Routed `PlanarRope(nPulleys = 1, useLengthPort = true)` + `PointLinePort` + two `UnilateralStop1D` | Coupled rope capture releasing floor natively; `m2` apex converges $O(\tau)$ to `1/3 m` (`tau = 1e-4` vs `1e-5`) |

## Reproduce

```text
python experiments/contact-stage1/verify.py [out_dir]
```
