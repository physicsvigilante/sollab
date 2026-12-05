# Stage 2 Contact Benchmarks (Sustained Coulomb Friction & Rolling)

Demonstrates **zero-new-friction-component** composition of Sollab contact ports (`PointLinePort`, `CircleLinePort`) with `UnilateralStop1D` and native MSL `Modelica.Mechanics.Translational.Components.Brake`.

## Composition Pattern

Wire any Sollab contact port's `normal` flange to `UnilateralStop1D` and its `tangent` flange to MSL `Brake` (same `GuideFriction` parameterization so `mu_s` and `mu_k` remain warm-overridable):

```modelica
Sollab.Mechanics.CircleLinePort port(R = R);
Sollab.Mechanics.UnilateralStop1D law(contactStart = true, e = 0.0);
Modelica.Mechanics.Translational.Components.Brake brake(
  mu_pos = [0.0, 1.0; 1.0, 1.0],
  cgeo = mu_k,
  peak = mu_s / mu_k,
  fn_max = 1.0,
  v_small = 1e-4);
equation
  connect(port.normal, law.flange);
  connect(port.tangent, brake.flange_a);
  connect(law.fn, brake.f_normalized);
```

- `law.fn` outputs `N` during sustained contact (`pre(mode) == 1`) and `0` in flight (`mode == 0`) and during impact pulses (`mode == 2`), keeping Stage 2 impact pulses cleanly frictionless while activating Coulomb friction immediately on sustained contact.
- Force sign: `Ft = port.tangent.f = -brake.f` is the tangential friction force acting on the contacting body along the port's `+t` direction.
- Scope limits: requires `mu_k > 0` (leave `port.tangent` unconnected for frictionless contact); on $\mu_s > \mu_k$ slip-zero coexistence (`1b-amb`), MSL `PartialFriction` selects the admissible reverse-slip branch; Painlevé $D \le 0$ requires an external $D > 0$ check (jamming fails loudly at init via the nonlinear solver, while positive-$N$ coexistence passes local $N \ge 0$ checks).

## Run

```bash
python experiments/contact-stage2/verify.py
```
