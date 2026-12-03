# `Sollab.Mechanics.GuideFriction` Qualification Suite

Dual-runtime (`OpenModelica 1.27.1` and `1.28-dev`) qualification for [`Sollab.Mechanics.GuideFriction`](../../Sollab/Mechanics/GuideFriction.mo).

## Coverage

All test models in [`GuideFrictionSuite.mo`](GuideFrictionSuite.mo) are pure native compositions with zero hand-written equations of motion. [`verify.py`](verify.py) checks:

1. **Fixed incline stick and slip (`InclineGF` vs. `InclineRaw`, `InclineRightSideGF`):**
   - Both sides of $\tan\theta = \mu_s$, runtime `-override` bisection of $\theta^* = \arctan(\mu_s)$ via `native_run.locate`, reversed-rail right-side support invariance (`r = {-1, 0}`, `supportSide = -1`), closed-form oracle with relative tolerances, and `energy_ledger` closure with `useHeatPort = true` + `HeatCapacitor`.
2. **Moving free wedge (`MovingWedgeGF` vs. `MovingWedgeRaw`):**
   - Block sliding on a rough slope mounted on a freely translating wedge; closed-form coupled accelerations $(A_w, a_{\mathrm{rel}})$, normal reaction $N$, horizontal momentum conservation, equivalence, and `energy_ledger` closure.
3. **Rotating planar guide (`RotatingGuideGF` vs. `RotatingGuideRaw`):**
   - Bead sliding outward on a constant-$\omega$ rotating arm in zero gravity (sweeping `frame_a.phi` past $90^\circ$); live world-normal verification `n0 = (-sin phi, cos phi)` and exact closed-form exponential solution for $r(t)$, $v_r(t)$, $N(t) = 2m\omega v_r(t)$, and $f_{\mathrm{friction}}(t)$.
4. **Block on plank with two rough interfaces (`BlockOnPlankGF` vs. `BlockOnPlankRaw`):**
   - Stacked `GuideFriction` on `GuideFriction` in both the stuck-plank regime and the dual-slip $\to$ lock $\to$ common-deceleration $\to$ rest regime, closed-form piecewise oracle, equivalence, and two-interface `energy_ledger` closure.
5. **Right-side support sign (`CeilingPressGF` vs. `CeilingPressRaw`):**
   - Block pressed upward against a horizontal ceiling (`r = {1, 0}`, `supportSide = -1`, $N = F_{\mathrm{up}} - mg > 0$ along $-y$), closed-form oracle, and equivalence.
6. **Rough-to-smooth switch (`RoughToSmoothStepGF`/`Raw`, `RoughToSmoothPosGF`/`Raw`):**
   - `useRoughSwitch = true` driven both by `Modelica.Blocks.Sources.BooleanStep` (zero audited equations in `energy_ledger`) and by a position-triggered incline switch (`guide.s < L_rough`), verifying transition to `mode == 2` (`Free`), `f_friction == 0`, `lossPower == 0`, and unchanged normal guard `N > 0`.
7. **Unilateral lift-off refusal (`LiftOffInitGF`, `LiftOffAssertGF`, `LiftOffTermGF`, `LiftOffIndicatorGF`/`Raw`):**
   - Fail-closed initialization and runtime `assert` refusals naming the failing instance (`getInstanceName()`), clean `stopOnRefusal = true` `terminate()` at $t = mg / \dot{F}$, and `refuseLiftOff = false` indicator-only parity with raw `Brake`.

## Run

```powershell
# Default runtime (1.28-dev)
python experiments/guide-friction/verify.py

# Dual-runtime qualification (1.27.1)
$env:SOLLAB_OMHOME = "<path-to-openmodelica-1.27.1>"
python experiments/guide-friction/verify.py
```
