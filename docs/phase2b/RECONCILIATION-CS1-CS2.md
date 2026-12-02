# Phase 2B — Reconciliation of the independent derivations (Astra ↔ Opus)

> Repository copy. The original is in the local assessments folder (outside the repository). Paths such as `astra-derivations/...` and `opus-sealed/...` refer to that folder; their key documents are copied alongside this file: `ASTRA-INDEPENDENT-DERIVATION.md` and `OPUS-SEALED-CS1B-DERIVATION.md`.

Spec: `1f8a422` (`docs/phase2b/CS-PROBLEM-SPECS.md`).
Sources compared:
- Astra: `astra-derivations/A-REPORT.md`, `oracles.py`, `checkpoints.md` (Codex Pro, gpt-6.2-astra High).
- Opus: `opus-sealed/OPUS-CS1B-DERIVATION.md`, `cs1b_sanity.py`. This was written and sealed
  **before** Astra reported and was not shared with Astra.
- Neon's implementation results were not consulted for any of this.

## 1. Agreement (two independent derivations)

| Item | Astra | Opus (sealed) | Status |
|---|---|---|---|
| CS1b hanging-mass kinematics | `ẏ_M = −c ẋ`, `ÿ_M = −c ẍ + b² ẋ²/ℓ` | same (`β̇ = ẋ sin β/ℓ`) | **Agreed**; Astra also verified it by finite differences of the full path length (straight span + arc) |
| Sliding equation coefficient | `D = m + M c (c + j μk b)` | `K_σ = m + M cos β (cos β + σ μk sin β)` | **Agreed** (identical) |
| Normal complementarity slope | `w = −F/(m+M) + D N /[m(m+M)]` | `∂ÿ_b/∂N = K_σ /[m(m+M)]` | **Agreed**; Astra adds the intercept `F = g(m + Mc²) − M b (g + q)` and the full branch table |
| Branch classification | D<0, F<0: two solutions (bilateral solve hides lift-off); D<0, F>0: inconsistent | D<0, b>0: indeterminate; D<0, b<0: inconsistent (b = −F/(m+M)) | **Agreed** |
| Stuck mode | well-posed | `∂ÿ_b/∂N = 1/(m + M sin²β) > 0` | **Agreed** |
| Toward-pulley sliding (`j = +1`, `c > 0`) | `D > 0` | `K_+ > 0` | **Agreed** |
| Earlier proposed condition `m + M cos β − μ M sin β > 0` | (not shown to Astra) | wrong: missing factor `cos β` on the M terms | **Superseded** by `D` |
| B1 lift-off refusal | 0.553321586184 s, x = −0.522820427 | 0.55332 s, x = −0.52282 | **Agreed** |
| B2 stop / reversal | 0.215796527049 s, x = −0.760838170 | 0.21580 s, x = −0.76084 | **Agreed** |
| B2 lift-off refusal | 0.596051753540 s | 0.21580 + 0.38026 = 0.59606 s | **Agreed** |
| CS1a | 5 slip arcs of π/√10 = 0.993458826580 s; sticks at 4.967294132898 s, s = 1.215714539444 m | 5 half-cycles, stick after 5π/ω (hand estimate) | **Agreed** |
| CS2 slip→roll | t_roll = 1/4.905 = 0.203873598369 s; rolling needs f = −1.962 N, within ±5.886 N; no re-slip | same by hand (t_roll = 1/4.905, f = −1.962 N) | **Agreed** |
| CS2 edge refusal (C2) | 0.991473049536 s | ≈ 1.0 s (rough hand estimate) | Consistent |

## 2. CS1c — where my sealed note was incomplete, and how it is resolved

My sealed scan found **instantaneous** states with `D < 0`, `N > 0`, `T > 0` (for example
μk = 1.4, m = 0.1). It did not establish whether such a state is reachable. Astra proves that,
in the CS1b geometry with μk ≤ 2, **no trajectory that starts in a unique, supported, taut
state can later enter the non-unique sliding regime**. I checked each step:

1. **Rest and onset.** When stick fails, motion can begin only in the pull direction `j = sign c`.
   There `D = m + M|c|(|c| + μk b) > 0`. A velocity reversal needs a stop, and every stop is
   decided again by the unique stick/onset rule.
2. **Bounding N.** Since `T > 0` and `b > 0`, `N = mg − bT < mg`. With `mF = DN`, D can reach 0
   only if F also reaches 0.
3. **Block under the pulley (`c ≤ 0`).** For `x < 0`, `|c| ≤ r/d = 1/11`. At `D = 0` this gives
   `F = M b [g(μk|c| − 1) − q] < 0`, so the limit F → 0 is impossible there.
4. **Block sliding away (`c > 0`, `v < 0`).** Here `m a = cT + μk N > 0`, so the block decelerates.
   Moving left gives `β' = b/ℓ > 0` in x and `dℓ/dx = x/ℓ < 0`, so b falls, c rises, ℓ rises and
   q falls. Each of these makes `F = g(m + Mc²) − M b(g + q)` increase in time. F starts
   positive, so it cannot reach 0.

Spot-checked numerically:
- Astra's non-unique initial datum (m = 0.2, M = 1, μ = 2, x = −0.6091218, v = −0.1) gives
  D = −0.30980, F = −0.24129, N = 0.15577, T = 2.52923. This reproduces Astra's values.
- The singular boundary case gives D = F = 0 exactly.

**Reconciled conclusion.** Non-unique positive-load states exist, but a valid trajectory never
reaches them. In this geometry they can occur only as **initial data**.

**Reconciled CS1c definition** (for the spec amendment):
- **CS1c-init:** start from Astra's datum (m = 0.2, M = 1.0, μs = μk = 2.0, x(0) =
  −0.6091218365521842 m, ẋ(0) = −0.1 m/s; hanging mass 1.00 m below pulley-centre height,
  velocity from the constraint). The model must **refuse at initialization** because
  `D ≤ 0` in the active sliding direction. It must not run with the hidden positive-N branch,
  even though N > 0 and T > 0 there.
- **Structural guard:** the CS1b models monitor `D > 0` in the active sliding direction at all
  times, as a diagnostic assertion. Under the proof it must never fire on B1 or B2. It is the
  only defence against the hidden branch, because MSL `Brake` and `PartialFriction` select a
  tangential mode but do not solve normal complementarity (Astra, source-inspected).
- **Optional boundary probe:** the singular case `D = F = 0` (m = 0.6, M = 1, μ = 2, c = 0.6,
  v = −√(0.2 g ℓ / b²)) must also be refused at initialization (`D ≤ 0`).

## 3. Interpretations adopted (spec clarifications)
- **Stick preference:** stick whenever statically feasible, including equality at the static
  limit (`|f| ≤ μs N`). This matches MSL PartialFriction, which leaves the stuck state only on
  strict exceedance.
- **Energy datum:** compare energies and energy + heat as **changes from t = 0**
  (datum-independent). Astra's tables use world `y = 0` and the plank centre of mass at half
  thickness.
- **Forces at events:** at an exact event time, compare one-sided limits; do not compare forces
  sampled exactly at the event.

## 4. Remaining items
- Native mode selection, warning counts and refusal timing in OpenModelica are untested by the
  derivations. That is Neon's comparison.
- Comparison against `astra-derivations/checkpoints.md` happens after Neon reports.
