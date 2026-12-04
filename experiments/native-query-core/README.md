# Native query core (exploratory, two bounded correction passes)

This folder is an exploratory record, not a production tool. Nothing under `tools/` was changed. The owner approved preserving this research and one bounded correction pass, scoped to the six defects found by the independent review. Merging into `main` is not authorised.

## Contents

| Path | What it is |
|---|---|
| `native_query_core.py` | **Active** corrected core: read-only queries over native OMC exports |
| `export_fixtures.py` | Regenerates every native export used here into a scratch directory. Nothing generated is committed |
| `qualify.py` | Qualification harness. Historical drivers run **unchanged** against the corrected core |
| `fixtures/HeldOutIncline.mo` | The held-out incline model, verbatim from `fefa1a2` (git blob `152a4aa2…`) |
| `historical/neon-frozen/` | Neon's original scratch study, **byte-identical**: frozen core (SHA-256 `3a188f46…7fac4`), `FREEZE.txt`, baseline and CS2-transfer scripts with their JSON results, `FINDINGS.md`. Kept as evidence only, not an active implementation |
| `historical/review/` | Opus's independent review (`REVIEW.md`), counterexamples (`cx/ReviewCX.mo`, `cx/run_cx.py`, `cx/cx_results.json`) and the three follow-up questions (`repeated_queries.py`), byte-identical |
| `evidence/` | Qualification output from the committed code |
| `SHA256SUMS` | Hashes of every committed file in this folder (LF) |

Bulky generated outputs (trajectories, binaries, instance JSON) and machine-specific paths are deliberately not committed. `export_fixtures.py` recreates them.

## What the correction changes (and nothing else)

| Review defect | Correction |
|---|---|
| **C3** A partial sum was returned as a "resultant" for nested or unaccounted mass | `subsystem_cut` now returns a `completeness` record. The status is `complete_same_solve_closed` only when two conditions hold. (a) No selected non-Body member contains a `PlanarMechanics.Parts.Body`, or an unresolved condition, anywhere in its native class tree (taken from `getModelInstance`, not from a class registry). (b) The accounted loads close against the selected Body inertia. Otherwise the status is `incomplete`, with reasons, and `planar_resultant_force` / `planar_resultant_moment` are **`None`**. The partial sum stays available only under the explicit name `accounted_planar_force` / `accounted_planar_moment` |
| **C1** A legal `connect()` to a disabled conditional component or connector made the whole model refuse | Such connections are dropped and listed in `dropped_connections`. A genuinely unknown component is still refused |
| **C2** `for`-loop connections were refused | Resolved with the existing `sollab_analysis` helpers `_loop_ranges_for_ports`, `_eval_omc_subscript` and `_subscript_symbols`. The instance must come from `sollab_analysis.export_energy_instance`, which carries `connectEquations`. Without it, the core refuses with that instruction. Ambiguous loop ranges are refused |
| **R** Load-record fields differed between record types | Every planar load record has the same fields: `kind, port, owner, owner_class, node_ownership, point, force, couple, moment_about_ref, source_note`. Gravity records have `port = None` and `node_ownership = "body_field"`, and keep `body`/`world` for compatibility |
| **D** Duplicate connection processing | No new parser. Subscript and loop evaluation now reuse the ledger's helpers; the old `_int_subscript` is gone. See the consolidation boundary below |
| **P** Imports came from a moving `sollab-main` checkout | Helpers are imported from **this repository's** `tools/` and pinned by SHA-256 (LF-normalised, matching `main` `7d18b5a`). The core refuses on drift, and refuses if a helper resolves outside `tools/` |

Unchanged:
- sign, frame and domain conventions;
- `non_planar_cuts`, which are never added to planar balances, preventing double counting;
- thermal and other domains, which are preserved, not balanced;
- event-row and snapshot behaviour;
- the ambiguity flags at shared nodes (`multi_port_node_no_pairwise_allocation`);
- the documented scope.

## Qualification (`evidence/`)

Run with OMC v1.28.0-dev.2213, MSL 4.1.0 and PlanarMechanics 1.7.0, using the exact historical simulation settings:

```text
python experiments/native-query-core/export_fixtures.py <exports>
python experiments/native-query-core/qualify.py <exports> <work>
```

| Check | Result |
|---|---|
| HeldOutIncline baseline (historical `baseline_heldout.py`, unchanged) | **32/32** numeric fields identical to the frozen core. Its internal asserts against the frozen values also pass |
| CS2 transfer (historical `transfer_cs2.py`, unchanged) | **276/276** numeric fields identical. Every CS2 subsystem used there is complete, so no intended change appeared |
| Three follow-up questions (`historical/review/repeated_queries.py`, unchanged) | All identical to the review |
| C1 disabled conditional | The `push.frame_b–cart.frame_a` connection is dropped and recorded; `cart` is complete; an unknown component is still refused |
| C2 for-loops | 5 nodes resolved; `mass[2]` and the whole chain are complete (closure ≤ 7.1e−15 N). Without `connectEquations`, it refuses with instructions |
| C3 nested mass | `incomplete`, with the nested `arm.body` and a closure failure (35.29 N) given as reasons; `planar_resultant_force = None`. The accounted sum is still short by 19.62 N, which is the arm's weight, and it is labelled as accounted. The gravity of `tip`, disabled by a modifier, is honoured (complete, no gravity record) |
| C4 flange inside the selection | Complete, closure 0.0. The 1-D flange cuts are kept separate (no double count) |
| Record fields and refusals | Uniform fields. Unknown-selection, non-unit-axis and missing-channel refusals unchanged. Helper drift is refused |
| Repository tests | 33 passed (shared helpers untouched) |

**Same-solve versus independent checks.**
- `completeness` and `same_solve_body_inertia` are **same-solve consistency** evidence. They show that the accounting closes against the selected bodies' inertia in the same simulation; they are not independent physics.
- The only independent check here is the historical **CS2 closed-form oracle**, which takes parameters only and covers two phases. It validates the simulation, not the core's attributions.
- The completeness rule is conservative. Since the second pass (below) it also refuses Body subclasses and members that declare mass or inertia. Inertia written only into custom equations is still caught only through the closure check.

## Second correction pass (independent review of 2026-12-04)

An independent review of `92d530a` found three defects in this core. All three are confirmed and corrected here, with native witnesses in place of the review's synthetic ones.

| Finding (review evidence level) | Correction | Native qualification (`fixtures/QueryContract.mo`, `qualify.py: inventory_and_event_sides`) |
|---|---|---|
| A class that **extends** `PlanarMechanics.Parts.Body` was not recognised, at top level or nested. A falling subclass alone was certified `complete_same_solve_closed` with a zero resultant (synthetic instance and analytical trace in the review) | Inertia ownership is read from the native class ancestry and declarations. A Body subclass, a member containing any Body or Body subclass, or a member that declares a mass or inertia (an SI `Mass`/`Inertia` type, or a Real in kg or kg.m2) is listed in `unaccounted_inertia` and makes the cut `incomplete` (`member_inertia_not_accounted`). Only the exact Body class is accounted | `FreeFall`: an exact Body is complete, with resultant (0, −9.81) N equal to the parameters-only oracle; the subclass `faller` and the wrapped subclass `holder.body` are `incomplete`, with no resultant. Native m·a matches the free-fall oracle exactly for all three |
| An empty inertia inventory closed trivially, so a zero was presented as a physical total | A selection with no accounted Body is `incomplete` (`no_accounted_body_inertia`). The accounted sums stay available under their explicit names | Same fixture |
| `snapshot_index(..., side="right")` near, but not exactly at, an event returned the **left** row while reporting `side_used: "right"` (exact function excerpt in the review) | After nearest-time selection the whole duplicate-timestamp block is identified and the requested side applied | Every friction transition of the native CS2 result, at offsets 0, ±2e-12 and 1e-9 s: left and right return the rows on their own side of the mode change |
| A non-finite reference point passed completeness (Sol's earlier review) | A non-finite `reference_point` is refused, and a non-finite closure difference fails closure | `FreeFall` |

**Before and after, on the same native exports.** Recorded once with the `92d530a` core, from a temporary copy that was not committed:
- `faller` and `holder` were `complete_same_solve_closed` with a zero resultant;
- `plain` with a NaN reference point was `complete_same_solve_closed`;
- a right-side request 2e-12 s after CS2's start-time event block returned its first row.

The corrected core refuses all four, as listed above.

**Unchanged historical evidence.** HeldOutIncline is 32/32 identical, CS2 transfer is 276/276 identical, and the three follow-up questions are identical. C1, C2 and C4 are unchanged. C3 is still `incomplete`, now with the additional reason `member_inertia_not_accounted` for `arm`.

The overlay branch pins this core by hash and must be re-pinned to use it.

## Consolidation boundary (D), deliberately deferred

Three connection-graph walkers remain in the repository:
1. `sollab_analysis._connected_ports`: production, a flat set of connected ports used by `energy_ledger`. Untouched.
2. `experiments/force-provenance/experiment_native.py`: merged historical exploratory evidence. Untouched and not used here.
3. This core: the only active one for queries.

This pass removed the core's own subscript parser and reuses the ledger's loop and subscript helpers. What it still owns is a union-find over resolved endpoint pairs (about 15 lines) and a 6-line traversal of disabled elements, which mirrors `_assembly_elements`.

The smallest safe common boundary would be one `resolve_connection_pairs(instance)` in `sollab_analysis`, consumed by both the ledger and this core. That changes a production module, so it is **deferred** to a separate, approved step.

## Limitations

- Scope:
  - planar PlanarMechanics frames, with 1-D flanges preserved separately;
  - top-level components with two-part endpoints;
  - nested (more than two-part) endpoints are refused;
  - no 3-D, rope-span or inertial-sheave semantics.
- The completeness rule detects Body subclasses, nested Bodies, mass or inertia declarations and closure failures. It does not certify mass-free status by class: a member whose inertia appears only in custom equations, with no mass-typed declaration, is caught only if closure fails.
- Results are sampled rows only. There is no proof between samples.
- Qualified on OMC 1.28-dev only. The historical evidence is 1.28-dev, so a 1.27.1 run would need its own baseline.
