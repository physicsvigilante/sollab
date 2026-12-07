# Grazing-Return Capture Qualification (`UnilateralStop1D`)

Verifies the scale-free, local frozen-acceleration flight-time capture rule in [`Sollab/Mechanics/UnilateralStop1D.mo`](../../Sollab/Mechanics/UnilateralStop1D.mo):

```modelica
if arrive then
  eEff = if 2*eCand*(-gapRate) < -gapAcc*tau then 0 else eCand;
```

## Scope & Physical Meaning

- **Frozen-acceleration local estimate:** The quotient `2*eCand*(-gapRate)/(-gapAcc_free)` estimates the ideal frictionless free-flight rebound duration using the nominal rebound speed `eCand*(-gapRate)` and the instantaneous free-motion gap acceleration `gapAcc_free < 0` at the arrival event (where `pre(mode) == 0`, so this contact exerts `N = 0` and `fn = 0`). If the inward load drops sharply during or immediately after the impact (or in rough/variable-mobility impacts), an arrival can be captured plastically even when a changing load would have permitted a longer free flight.
- **Residual rim chatter at library default `tau = 1e-5`:** In `Catalogue09FreeBowl`, `CircleCirclePort.spanTol = 1e-9 rad` produces a $\tau$-independent arrival speed (~`1.05e-3 m/s`), giving an estimated flight time of `2.67*tau` at `tau = 1e-5` (still chattering until `spanTol` is addressed separately). Tightening `CircleCirclePort.spanTol` is intentionally tracked as a separate geometry follow-up so arc-end admission is qualified independently.

## What `verify.py` Checks

All runs verify exit code, solver identity (`LOG_SOLVER`), effective parameter overrides, full time-grid endpoints/monotonicity/coverage (`_check_grid`), bracketed interpolation, and finite observables, and clean up temporary build files automatically when invoked with no arguments.

1. **Catalogue 09 free bowl bottom-start (`v0 = 7.5`, `tau = 1e-4`, CVODE and DASSL):**
   Eliminates the 813-impact CVODE / 17-impact DASSL micro-bounce burst on tangential rim re-entry; captures plastically in 1 impact within `1.1*tau`, `blockedEntries == 0`, CVODE vs DASSL relative agreement `<= 1e-4` (`2.6e-6` relative / `2.61e-5 J` absolute on `heat@2s`, `5.6e-5` on `cyl.w@1.65s`, `5.0e-5` on `slip@1.65s`), and energy + friction heat drift `<= 5e-6 J`.
2. **Gravity bouncing-ball sequences (`e = 0.5, 0.9`; `tau = 1e-5, 1e-4, 1e-3`; `vRest = 1e-3, 1e-5`; `h0 = 1, 1e-4`):**
   Preserves every resolved bounce with $t_{\text{fl}}/\tau > 1$ and captures strictly at $t_{\text{fl}}/\tau < 1$ (or `-gapRate < vRest`). Explicitly asserts `nSub == 0` when captured below $t_{\text{fl}}/\tau = 1$ (`e05_t1e3`, `e09_t1e3`, `e09_t1e4_vr1e5`) and explicitly asserts the analytically expected `nSub == 1` on `e05_t1e4` where $t_{\text{fl}}/\tau = 1.07$ falls in the $1 < t_{\text{fl}}/\tau \le 2(1-e)/e = 2$ submerged exit-offset band.
3. **Zero-gravity slow rebounds (`g = 0`, `vy0 = -2e-3 m/s`, `e = 0.5, 0.9`):**
   Never triggers when `gapAcc_free == 0`.
4. **Concave arc & convex cylinder shallow impacts (`g = 0, 9.81`; `e = 1.0, 0.9, 0.5`):**
   Verifies event-paired pre-impact `(v_in, a_in)` and $t_{\text{fl}}/\tau$ on both sides of the boundary: rebounds cleanly at $t_{\text{fl}}/\tau = 1.10\text{–}1.22$ (`alpha = 0.04°` for `e = 1.0, 0.9`; `alpha = 0.08°` for `e = 0.5`), captures plastically in 1 impact at $t_{\text{fl}}/\tau \le 0.61$ (`alpha = 0.02°` for `e = 1.0, 0.9`; `alpha = 0.04°` for `e = 0.5`), and never falsely captures convex impacts (`gapAcc_free > 0`, `nImpacts == 1`).

## Run

```powershell
python experiments/contact-grazing/verify.py
```

Design analysis and independent review: `assessments/rim-reentry-2026-12-07/{NEON-GRAZING.md, SOL-GRAZING-REVIEW.md}`.
