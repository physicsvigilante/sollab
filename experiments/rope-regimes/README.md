# Rope motion regimes: taut, slack, re-engagement, repeated transitions (architectural research)

Status: research note, separate from the 2026-12-04 corrective work. Nothing in `Sollab/` or `tools/` is changed. The existing taut-rope assertions stay as they are.

## The observation and what is confirmed

**User-reported, not reproduced here.** In interactive OMEdit work, changing a piston mass in a coupled gas–spring–pulley system made the simulation fail, and the rope tension was near zero. The model was not inspected, and the exact termination condition is not confirmed.

**Confirmed on a Sollab-owned probe** (`SlackProbe.mo`, `probe.py`, OMC 1.28-dev). A body on a rail is held by a direct `PlanarRope` against an outward pull F0 − ramp·t. While the rope is taut the body cannot move, so the parameters-only oracle is T = F0 − ramp·t, which reaches zero at t* = 2 s.

| `PlanarRope` setting | Native outcome |
|---|---|
| Default (`stopAtDomainBoundary = false`) | The run **fails**, with non-zero exit and `PlanarRope: rope tension became non-positive (slack, T=0 N)`. OMEdit shows this as a simulation failure |
| `stopAtDomainBoundary = true` | Clean `terminate()` at 2.000000000 s. T at stop is −1.2e−12 N, and the largest deviation from the oracle is 1.2e−12 N |

So a default `PlanarRope` that slackens produces exactly the reported symptom. To check the interactive model, set `rope.stopAtDomainBoundary = true` and read the log:
- a `rope tension reached zero` stop confirms slackening;
- a different `PlanarRope:` message (wrap exit, short span, pulley penetration) or an assertion from another component points elsewhere.

## What already exists (reuse first)

| Capability | Where | What it gives |
|---|---|---|
| Fail-closed slack guard | `Sollab.Ropes.PlanarRope` (`checkTaut`, `stopAtDomainBoundary`, `allowZeroTension`) | Refuses slack or compression; stops cleanly at zero tension; an opt-in zero-tension successor after capture |
| Unilateral compliant tether (MSL) | `Modelica.Mechanics.Translational.Components.ElastoGap` on a `PlanarMechanics.Joints.Prismatic(useFlange = true)` radial joint; cookbook §12 (the energy ledger already books `ElastoGap` stored energy and `lossPower`) | Slack and re-tension in **one** continuous run. Qualified on a vertical pendulum at k = 10⁶ N/m: it opens, recaptures at r_max = 1.00406 m on 3gL, and stays taut on 5gL. It uses `noEvent`, so there are no event rows |
| MSL hard stops with impulsive restoration | `Translational.Components.MassWithStopAndFriction` (`reinit(v, 0)` at the stops) | The fixed-structure plus `reinit` pattern that MSL itself uses for unilateral position limits |
| MSL fixed-structure mode switching | `SupportFriction`, `Brake`, `Clutch`, `ElastoBacklash` | A Boolean mode with parameterized-curve equations in one DAE |
| Explicit two-phase chain | Cookbook §14; `experiments/mech2-practice-3` (`slack`) | Taut model, then stop at compressive tension, flight, arming of the full-extension event, tensile impulse, and a restart in capture mode |
| Native capture law | `experiments/transitions-b/verify_b0.py`; cookbook §12 | Tensile impulse from the frozen mobility, outgoing speed, kinetic loss, and a restart with `allowZeroTension = true` |
| Event balances | `tools/event_balance.check_event_balance` | Momentum and energy across a jump; rejects injected or omitted impulses |

Neither PlanarMechanics nor MSL contains a planar rope that is unilateral and routed over pulleys. PlanarMechanics has only bilateral `Spring`/`Damper`/`SpringDamper` and force sources. The only planar element with a 1-D flange, onto which a unilateral MSL law can be attached, is `Prismatic`.

## Why repeated transitions are hard in one native run

An ideal inextensible rope is a position-level constraint, which is index 3. Making it inactive while slack and active again changes the number of constraints and therefore the index. Modelica and OMC need a fixed structure for each simulation, so one model cannot switch a holonomic constraint on and off. Re-engagement of an ideal rope also needs a velocity jump: an impulse distributed through the mechanism's mobility along the rope.

Three established ways around this:

| Option | How | For | Against |
|---|---|---|---|
| **A. Compliant unilateral rope** | Tension is a constitutive law of stretch, T = max(0, EA·(L_path − L0)/L0), with damping limited as in `ElastoGap`. All bodies keep their coordinates | Any number of transitions in **one** continuous run. A finite tension at every sample, so port-cut queries and force provenance apply unchanged. Uses the MSL idiom already qualified in the cookbook | The ideal limit needs a convergence study in EA. A stiff problem. The re-engagement "impulse" becomes a short force pulse that the output grid can miss. The stretch energy and the damping loss must enter the energy ledger |
| **B. Phase chain with restarts (exact ideal rope)** | Taut model with `stopAtDomainBoundary = true`, then a free-flight model guarded on L_path ≥ L0 with an outward rate, then the capture impulse from the frozen mobility, then the taut restart with `allowZeroTension = true` | Exact for an ideal inextensible rope under a stated capture law. Every piece already exists and is qualified for single transitions | Repeated transitions need a small chain runner and per-phase state maps. Each phase is a separate result, so playback must be stitched |
| **C. One model, fixed structure, mode plus `reinit`** | All coordinates stay states. In taut mode a stabilized constraint equation determines T; in slack mode T = 0. Re-engagement applies `reinit` with an impulse | One run, exact in the limit; the MSL `MassWithStopAndFriction` pattern | The impulse needs the mobility inside the model. If-equations whose incidence changes between modes can make OMC's tearing singular. Constraint drift and stabilization must be qualified. This is the most custom of the three |

**Recommendation.** Take each of these steps only with approval.
1. Diagnose first: rerun the reported case with `stopAtDomainBoundary = true` and read the stop message. This changes nothing in Sollab.
2. For exploratory investigations with repeated transitions, prototype Option A as a **separate** compliant rope mode on `PlanarRope`'s existing route geometry. A constitutive tension would replace the multiplier; the wrap, clearance and short-span guards stay fail-closed. Qualify it against Option B: use the existing single-transition captures (transitions-b, practice batch 3 `slack`) as the ideal-limit oracle, with an EA convergence sweep, and report its residual dependence on EA and damping.
3. Keep Option B as the reference for exact ideal-rope answers. Build a chain runner only if repeated ideal transitions recur in real investigations.
4. Do not pursue Option C unless A and B both prove inadequate.

## How this touches the other capabilities

- **Event-side queries.**
  - A, written with `noEvent` as in `ElastoGap`, gives no duplicate rows, but tension pulses can fall between output samples. Queries must report the sampling resolution, and peak values need event-based output or a denser grid.
  - A with real events, as well as B and C, produces duplicate-time rows at engagement. Values on the two sides then require the corrected side selection of `snapshot_index` (`lab/native-query-core` `04916b4`).
  - An impulse is not a row value. It must come from `check_event_balance`, never from a force sample.
- **Force provenance.**
  - With A, the rope is an ordinary port load, so port-cut attribution applies.
  - With B or C, slack phases have zero rope load and taut phases are as now. At a capture there is no finite force; attribution must refuse inside the event block and report the impulse separately.
  - The rope is massless in all three options. The query core's new inertia-inventory rule leaves it classified as inertia-free.
- **Energy accounting.**
  - A adds stored stretch energy and damper dissipation to the ledger. The `PlanarRope` power check must then include the stretch rate.
  - With B or C, an inelastic capture loses kinetic energy at the jump. The continuous ledger refuses jumping coordinates, and `check_event_balance` books the loss. Both already exist.
- **Native visualization.**
  - A gives one continuous MAT; a `T > 0` mode channel can colour or hide slack spans. The existing `PlanarRope` visual still draws the taut route, so a slack span needs a display-only cue, labelled as such.
  - B is a multi-phase playback, which the assembler pattern in `lab/native-overlay` already stitches. The pairing of each phase can now be verified against export records.
  - In all cases the overlay refuses ambiguous trails across duplicate rows.

## Reproduce

```text
python experiments/rope-regimes/probe.py
```

Pinned toolchain: OMC 1.28-dev, MSL 4.1.0, PlanarMechanics 1.7.0. The script builds into a fresh temporary directory.
