# Rope length port, plastic projection and regime transitions (2026-12-05)

Status: **experimental capability.** It is scientifically verified within the limits below; it did **not** improve authoring in a held-out pilot (see *Scientific capability and ease of authoring*). The development problems are textbook-style compositions chosen from a private catalogue; this file describes them generically.

## Scientific capability and ease of authoring

These are separate claims with separate evidence.

- **Scientific capability (verified).** The port, the plastic projection and the guards reproduce exact phase chains, closed forms and an independent impulse oracle on the development problems, on OMC 1.28-dev and 1.27.1. Neon's independent review and re-check closed all findings. The limits below still apply.
- **Ease of authoring (not demonstrated).** In a preregistered paired pilot, fresh LLM authors solved eight held-out problems with and without the addition: 13 of 16 sessions ran, and the remaining three were closed without work. The addition failed the gate.
  - First-attempt correctness was low in both arms (2 of 4 on complete transition pairs each).
  - Effort fell by only 3% in time and 11% in authored items, against a 25% target.
  - Only one solution used the port. The others used existing methods: impulse and restart, native brakes, explicit equations.
  - Within three revisions both arms reached correct physics on every finished transition.
  - First-attempt failures came mostly from ordinary Modelica and toolchain mistakes (a reserved identifier alone blocked five first builds), not from missing physics.
  - The result says the capability is available and correct, not that authors find or need it.

## What was added

| Piece | Where | Role |
|---|---|---|
| Optional length port | `Sollab.Ropes.PlanarRope(useLengthPort = true)` | Replaces `L_total = L0` by `slackPort.s − datum.s = L0 − L_total`, `datum.f + slackPort.f = 0`, `T = slackPort.f`. Unmodified MSL laws on the flanges decide tension and slack. Without the port the rope is unchanged (M1 29/29 on both runtimes) |
| Port power | `PlanarRope.totalPower` | Includes the flange power, so it stays ~0 with any attached law |
| Initial slack | `useInitialSlack`, `slack_start` | Infers `L0` only when the attached law leaves `slackPort` free |
| Plastic projection | `tools/unilateral_impact.py` | `mobility(op, efforts, rates)` from `operating_point`; `plastic_projection(W, u)` for ≤ 3 unilateral rows (see below) |
| Probe tension | `operating_point(..., tension_free=("rope",))` | A probe rope may carry zero tension; compression is still refused |

**Contract and wiring.** The port is the first instance of *a unilateral constraint's gap exposed as a conjugate 1-D flange*; `Sollab.Mechanics.PointLinePort.gap` is the second. The wiring is part of the contract:

| Intent | Connect |
|---|---|
| Slack phase of an exact chain | ground `datum`, leave `slackPort` free (T = 0) |
| Compliant slack and re-engagement | ground `datum`; `ElastoGap(s_rel0 = 0)` from ground to `slackPort` |
| Rim-fixed drum | `IdealGearR2T(ratio = ±1/r)` from the drum to `datum`; fix `slackPort` or put the law between a **stationary** reference and `slackPort`. The true gap is `slackPort.s`, not `rope.slack` |
| Event probe | input `Force` on `slackPort`; gap-rate output `−rope.L_rate` (fixed datum) or the true `slackPort` rate (moving datum) |

With `useLengthPort = false` both flanges must stay unconnected; a translation-time check refuses any connection, because a law left at zero stretch would otherwise be silently ignored (Neon).

**Assumption.** While slack, the string is assumed to stay captive on its prescribed route; its loose shape is not modelled. Wrap, unwrap and penetration guards stay fail-closed.

## Frictionless plastic projection

At an event, retain the genuine bilaterals and replace each zero-gap unilateral row by an input effort and a gap-rate output oriented toward opening. With W = C·B from one linearization, `plastic_projection` solves 0 ≤ J ⟂ u⁻ + W J ≥ 0 by enumerating supports with nonsingular W_SS:

- checks W symmetric positive semidefinite (port conjugacy) and D ≈ 0;
- **merges supports that give the same jump** and reports rows with J = 0 and zero outgoing rate as **undecided** (the successor's free normal acceleration settles them);
- checks non-penetration on **all** rows;
- withholds impulses when the loaded rows are dependent (outgoing rates stay unique);
- refuses restitution; the port energy change is the kinetic change only for stationary references.

Each declared active set is cross-checked against mech_sb `src/physics_sandbox/impact.py::solve_constraint_activation_impulse` (unchanged since `8ba3886`), with independently written rows.

## Development problems and controls (OMC 1.28-dev and 1.27.1; identical verdicts)

| Problem | Exact chain (phases and projections) | Compliant single run |
|---|---|---|
| **D1** Routed Atwood pair (1 kg, 2 kg), 1 m slack loop; the heavy ball rests on the floor | Native W = [[3/2, 1/2], [1/2, 1/2]] exactly; the rope is active and the floor released; J and post velocities match mech_sb to 0; apex 1/3 m (1e-9) and landing time (5e-10); event balance ~1e-15 | m2 path error on [t_c + 0.03, t_c + 0.85] s: 4.4e-4 → 2.9e-5 → 9.3e-7 m for c = 1e6 → 1e8; energy closes to ~1e-7 J; rope power with the port closes to ~1e-12 W |
| **D2** Pendulum (H = 1, L = 2) onto a perfectly inelastic smooth floor | Floor impact: the floor is active and the **string must slacken** (keeping it needs J = −2.56 N s); slack slide 1.564124 s; re-tension: the string is active and **lifts the bob off the floor** (0.959 m/s); both match mech_sb to 4e-16; next rest H/16 (6e-10) | Next rest height error 1.1e-4 → 7.5e-6 → 6.2e-7 m |
| **D3** Two 1 kg particles on a table joined by a 1 m string, one launched at v² = 10gl | Capture with the table released; **taut zero-tension coast** (`allowZeroTension`); B lands: the table is kept and the string slackens; A's landing speed (1e-9). A lands with B at rest: W = I, the table under B is **undecided** and settled by its free acceleration −g | **Residual-restitution control:** at β = 50 the rebound (e ≈ 0.014) reopens the string by ~0.11 m during what should be a taut coast, and A's landing speed is 0.7% low at every stiffness; at β = 500 the error falls to 5e-4. Reported, not certified |
| **Drum** String fixed to the rim of a free disc (I = m r²), slack drop of 8r | Capture mobility 1/m + r²/I exactly for both winding senses; spin sign follows the winding; textbook ω = 2√(g/r); per-attachment powers cancel (1e-14); disc moment has the unwinding sign. **Miswired** (effort across `datum` and `slackPort`): mobility 1/m, detected | — |
| **Grazing** Vertical circle at v² = (5 ∓ δ) gL; slack above 1e-6 m clearance, taut above 1e-3 mg tension, otherwise unresolved | — | δ = 1e-6: unresolved (rigid opening 1.5e-12 m); δ = 0.05 below: slack, clearance within 0.1% and duration within 3% of the rigid flight; δ = 0.05 above: taut. **Amended after the first dual-runtime run:** the preregistered "taut if slack ≤ 0" flipped between runtimes on solver noise (1.27.1: −1.2e-11 m; 1.28-dev: +4.1e-9 m), so a taut verdict now also needs a resolution band. The tension band also covers the elastic string's radial ringing near the top (±2.8 mN at c = 1e7 and tolerance 1e-10, mostly integration error: ±0.5 mN at 1e-12; about ±1.5 mN is physical at c = 1e6). Both bands are qualified at c = 1e7, tolerance 1e-10 |
| **D4** Block held by two equal strings inside a pushed frame | Static active set by force: the lower string's signed multiplier matches ½(ma/sin θ − mg/cos θ) to 1e-15 at two pushes, and its sign change gives F_min = (M + m) g tan θ to 1.2e-7. The two string lengths fix the block at two mirror-image roots; a start position on the block selects the one behind the push, and the verifier refuses the mirrored root if initialization picks it | Both string ports with `ElastoGap` in one run: below F_min the lower string opens and the block swings, returning to graze it (closest 3.7e-6 m); located threshold 4.2e-4 N from F_min at c = 1e6 |

Unit tests: `tests/test_unilateral_impact.py`. They cover the Atwood projection, the duplicate-support tie (W = I), dependent rows, refusal of restitution together with the opening-row counterexample that the withdrawn test admitted, and the driven-wall energy refusal.

## Findings

- **Coupled activation and release is the common case**, not an edge case. Three of the four development problems need a floor or table to release at a rope capture, or a rope to slacken at a floor impact. The earlier capture routes assumed a fixed bilateral active set and would have needed adhesive floor impulses.
- **A compliant port has residual restitution.** MSL `ElastoGap` clamps its damping force, so refining c at a fixed damping ratio β converges to an impact with restitution e(β) ≈ 1/(√2 β), not to the plastic capture (Neon's review corrected the earlier "loaded captures converge, unloaded ones do not"). The observable decides how much that matters: D1's rope stays loaded and β = 50 reproduces the plastic path (at β = 2 the path keeps a ~1 cm error as c grows); D3's string is left at zero tension, reopens during the coast, and its landing-speed error scales with 1/β (−6.8e-3 at β = 50, −5.3e-4 at β = 500; the same at c = 1e7 and 1e8). Refine β as well as c; textbook plastic answers use the exact chain.
- **The port contract needs its wiring.** Gearing `datum` while applying the law across both flanges silently cancels drum payout. The independent mobility check catches it, but total power alone does not.
- **Port power must be in `totalPower`** for the energy ledger to stay usable (Neon).
- **Two ropes on one moving frame hit an OMC 1.28-dev fault.** Neon traced it to the default linear-loop elimination acting on `PlanarRope`'s named node differences (`--removeSimpleEquations=new` avoids it; 1.27.1 is unaffected). The differences are now written inline. 1.27.1 results are bitwise unchanged and M1 stays 29/29 on both runtimes.
- **Exact multi-rope configurations need root selection.** Two length constraints fix a point at either of two mirror-image positions; initialization chose the wrong one on both runtimes until the block was given a start position.

## Limits

Restitution, friction, tangential impulses and driven brakes; more than three simultaneous rows; slipping or inertial through-sheaves; curved contacts (`PointCirclePort` deferred); the loose shape of a slack string; resolution-limited grazing.

## Reproduce

```text
python experiments/rope-length-port/verify_d1.py [out]      # also verify_d2, verify_d3, verify_drum, verify_grazing, verify_d4
python -m pytest tests/test_unilateral_impact.py
```

Set `SOLLAB_OMHOME` to select the OpenModelica runtime; `SOLLAB_MECHSB` to point at a mech_sb checkout (default `C:\Users\samee\Documents\physics_sandbox`).
