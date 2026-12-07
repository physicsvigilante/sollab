# Grazing-Return Capture Qualification (`UnilateralStop1D`)

Verifies the scale-free one-impact-time flight-duration capture rule in [`Sollab/Mechanics/UnilateralStop1D.mo`](../../Sollab/Mechanics/UnilateralStop1D.mo):

```modelica
if arrive then
  eEff = if 2*eCand*(-gapRate) < -gapAcc*tau then 0 else eCand;
```

## What It Checks

1. **Catalogue 09 free bowl bottom-start (`v0 = 7.5`, `tau = 1e-4`, CVODE and DASSL):**
   Eliminates the 813-impact CVODE / 17-impact DASSL micro-bounce chatter burst on tangential rim re-entry; captures plastically in 1 impact within `1.1*tau`, with `blockedEntries == 0`, 6-digit CVODE/DASSL agreement (`heat@2s`, `cyl.w@1.65s`, `slip@1.65s`), and energy + friction heat conserved within `5e-6 J`.
2. **Gravity bouncing-ball sequences (`e = 0.5, 0.9`; `tau = 1e-5, 1e-4, 1e-3`; `vRest = 1e-3, 1e-5`; `h0 = 1, 1e-4`):**
   Preserves every resolved bounce with ideal flight time $t_{\text{flight}} > \tau$, captures strictly when $t_{\text{flight}} < \tau$ (or `-gapRate < vRest`), and eliminates submerged sub-surface bounces.
3. **Zero-gravity slow rebounds (`g = 0`, `vy0 = -2e-3 m/s`, `e = 0.5, 0.9`):**
   Never triggers when `gapAcc_free == 0`.
4. **Concave arc & convex cylinder shallow impacts (`g = 0, 9.81`; `e = 1.0, 0.9, 0.5`):**
   Rebounds cleanly at $t_{\text{flight}} = 1.10\text{–}1.22\tau$ (`alpha = 0.04 deg`), captures plastically at $t_{\text{flight}} \le 0.61\tau$ (`alpha <= 0.02 deg`), and never falsely captures convex impacts (`gapAcc_free > 0`).

## Run

```powershell
python experiments/contact-grazing/verify.py
```

Design analysis and candidate comparison: `assessments/rim-reentry-2026-12-07/NEON-GRAZING.md`.
