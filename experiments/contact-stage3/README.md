# Stage 3 Contact Benchmarks (Frictional Impacts)

Verifies **native MSL `Brake` + Stronge energetic restitution (`UnilateralStop1D` with `frictionInImpact = true`)** — zero new tangential components and zero new continuous states.

## Composition Pattern

Use the exact same Stage 2 wiring (`PointLinePort`, `CircleLinePort`, or `PointCirclePort` + `UnilateralStop1D` + MSL `Brake`), turning on `frictionInImpact = true` with a single impulse friction coefficient (`peak = 1.0`):

```modelica
Sollab.Mechanics.PointLinePort port;
Sollab.Mechanics.UnilateralStop1D law(e = e, tau = 1e-5, frictionInImpact = true);
Modelica.Mechanics.Translational.Components.Brake brake(
  mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1.0, fn_max = 1.0, v_small = 1e-4);
equation
  connect(port.normal, law.flange);
  connect(port.tangent, brake.flange_a);
  connect(law.fn, brake.f_normalized);
```

- `UnilateralStop1D` uses Stronge's energetic termination as its single normal law (compression work `Wc` latched at `gapRate = 0`; rebound exits when rebound work `work - W0 - Wc >= -e^2 * Wc`), reducing identically to Newton's ratio when frictionless (`frictionInImpact = false` default or `mu = 0`).
- During a rough impact (`frictionInImpact = true`), MSL `Brake` tracks stick, persistent slip, arrest-to-stick, and slip reversal along the Darboux–Keller impulse path to $O(	au)$. Slip reversal during the impulse is evidenced by `SolReversalLinkage` (the `RoughDisk` "reverse slip" case arrests from opposite-signed slip). The linkage impulses showed no measurable change between the tested `v_small` settings. `RailDisk` is a passive constrained persistent-slip benchmark (Newton and Stronge coincide on that path); the Kane rod isolates the restitution law.
- Scope limits: single regular non-Painlevé planar rough impacts ($D > 0$). A rough pulse that loses compression (`N < -NTol`, e.g. overlapping coupled strike) halts with a named assertion (`"rough impact lost compression"`). For overlapping or statically indeterminate impacts, use MSL `ElastoGap` or offline impulse tools.

## Run

```bash
python experiments/contact-stage3/verify.py
```
