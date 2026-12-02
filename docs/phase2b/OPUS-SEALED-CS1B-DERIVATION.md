# Opus — sealed independent derivation, CS1b (spec 1f8a422)

Written 2026-12-02 before Astra's report was available. Not shared with Astra or Neon until
reconciliation.

## Geometry
P = (x, h), C = (0, H), radius r. dx = −x > 0, dy = H − h, d = √(dx² + dy²).
Span length ℓ = √(d² − r²). Span angle β = atan2(dy, dx) + asin(r/d) (rope passes over the top,
clockwise wrap). Tangent point lies along n = (−sin β, cos β) from C. The wrap runs from polar
angle β + π/2 to 0, so the arc is r(β + π/2). Vertical drop H − y_M.
Constraint: ℓ + rβ + (H − y_M) = L0 (constant).

## Kinematics
The rate of change of the free path length equals minus the component of P's velocity along the
span unit vector u = (cos β, sin β), because the tangent point slides tangentially:
  d/dt(ℓ + rβ) = −u·Ṗ = −ẋ cos β, so ẏ_M = −ẋ cos β.
The span rotates about the tangent point at rate β̇ = −(Ṗ·n)/ℓ = ẋ sin β / ℓ.
Check: sin β = (dy·ℓ + dx·r)/d², which agrees with direct differentiation of atan2 + asin.
  ÿ_M = −ẍ cos β + ẋ² sin² β / ℓ.
The velocity-dependent term is centripetal-like. It always lowers ÿ_M's "upward" deficit and so
raises T.

## Dynamics (bilateral table, slider)
M ÿ_M = T − M g  ⇒  T = M (g − ẍ cos β + c),  c = ẋ² sin² β / ℓ
m ẍ = T cos β + f,   N = m g − T sin β
Sliding, σ = sign(ẋ): f = −σ μk N.
  ẍ · K_σ = M (g + c)(cos β + σ μk sin β) − σ μk m g,
  K_σ = m + M cos β (cos β + σ μk sin β).

## Unilateral normal contact (Painlevé analysis)
Free the block vertically (y_b), take N as an input, and linearise in N:
  m ẍ = T cos β − σ μ N,   m ÿ_b = N + T sin β − m g,
  T = M (g + c' − ẍ cos β − ÿ_b sin β).
  ∂T/∂N = −M (sin β − σ μ cos β)/(m + M)
  ∂ÿ_b/∂N = a = K_σ / (m (m + M)).
So ÿ_b = b + a N with N ≥ 0, ÿ_b ≥ 0, N·ÿ_b = 0.
- K_σ > 0: unique solution (well-posed).
- K_σ < 0 and b > 0: indeterminate. Both lift-off (N = 0) and contact (N = −b/a > 0) are valid.
  A bilateral model returns N > 0 and silently picks the contact branch.
- K_σ < 0 and b < 0: inconsistent. No smooth solution, so a tangential impact is needed.
  A bilateral model returns N < 0, which the N > 0 guard catches.
Stuck mode (ẋ = 0 enforced): ∂ÿ_b/∂N = 1/(m + M sin² β) > 0, so it is always well-posed in N.
- Since β ∈ (0, π/2): K_{+1} > 0 always (block moving toward the pulley).
- Only σ = −1 (block moving away from the pulley) can be ill-posed. That requires
  μk sin β cos β M > m + M cos² β, i.e. μk tan β > 1 + m/(M cos² β).

Indicator to monitor during σ = −1 sliding: K_− = m + M cos β (cos β − μk sin β) > 0.
Refuse when K_− ≤ 0 (with N > 0, because the bilateral model then masks an indeterminate state).

Comparison with the earlier proposal "m + M cos β − μ M sin β > 0": that expression lacks a factor
cos β on the M terms (M cos² β − μ M sin β cos β). It would hold only if the hanging mass's
acceleration equalled ẍ (not ẍ cos β). The earlier proposal is therefore incorrect for this
geometry. Hypothesis to check against Astra.

## Numerical sanity (scratchpad cs1b_sanity.py; bilateral model + guards; rtol 1e-11)
- B1: slips toward the pulley from t = 0. N → 0 refusal at t ≈ 0.55332 s, x ≈ −0.52282,
  ẋ ≈ 2.68482, β ≈ 50.23°, T ≈ 10.211.
- B2: decelerating slide away. Stop at t ≈ 0.21580 s, x ≈ −0.76084, β ≈ 38.92°.
  Static check at rest: demand T cos β ≈ 7.63 > μs N ≈ 0.84 (with T = Mg), so it reverses at once.
  Then N → 0 refusal at t ≈ 0.38026 s (total), x ≈ −0.43157, ẋ ≈ 1.8476.
  (Caveat: at the stop, the stuck-mode T is not exactly Mg, because the centripetal term vanishes
  and ẍ = 0; T = Mg exactly at rest. Fine.)
- CS1c reachability (instantaneous): a scan found K_− < 0 with N > 0 and T > 0 at μk = 1.4,
  m = 0.1, M = 1.0, x ≈ −0.733, ẋ ≈ −1.227 (β ≈ 40°). Reachability along a trajectory from a
  consistent start has not been shown yet.
