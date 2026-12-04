# Independent architecture review: native-query-core (scratch)

- **Reviewer:** Opus coordinator, 2026-12-04. The review is read-only on the original evidence. Everything here lives in this new folder, which is outside git.
- **Under review:** `experiments/native-query-core/`. The core `native_query_core.py` has SHA-256 `3a188f46…7fac4`, matching `FREEZE.txt` (491 lines).
- **Tools:** the core imports `sollab-main/tools`, a moving checkout, which was at `fefa1a2` during this review. OMC v1.28.0-dev.2213, MSL 4.1.0, PlanarMechanics 1.7.0 (`8cfd9191`).

## 1. Freeze and provenance (verified)
- **Hash:** the core's SHA-256 equals `FREEZE.txt` (the case difference is only hex formatting).
- **Order of events:** the core mtime (13:15:26) is earlier than `FREEZE.txt` (13:15:48), which is earlier than the CS2 export (13:19:15) and `transfer_cs2.py` (13:23:15). This is consistent with "frozen before the transfer".
- **CS2 provenance** (`transfer_native/provenance.txt`): `fefa1a2`, model blob `30591504…`. One OMC run.
- **Re-runs:** both scripts were re-run from copies in this folder, so the originals were not touched, using the existing exports.
  - `baseline_heldout.json`: 32/32 numeric fields identical.
  - `transfer_cs2_results.json`: 276/276 identical.
- **Caveat:** the core and drivers resolve `sollab-main/tools` through a relative path into a checkout whose branch changes over time. That is not pinned; the same issue was found before in force-provenance.

## 2. Physics checks
- **CS2 closed-form oracle (`independent_cs2_oracle`).** It is genuinely independent: it takes parameters from the MAT parameter channels, solves the two-phase dynamics in closed form, and reads native data only for comparison. I re-derived it by hand (g = 9.81, μk = 0.25, μs = 0.30):
  - **slip:** 9.81 − 8.175 = 1.635 for the hanging mass; 2·1.635 = 8.175 − 4.905 for the cylinder; 3·1.635 = 4.905 for the plank; 0.01·(−49.05) = −0.1·4.905;
  - **roll:** 3·0.654 = 1.962; 2·2.616 = 7.194 − 1.962; 0.01·(−19.62) = −0.1·1.962; the no-slip constraint 2.616 − 0.654 − 1.962 = 0; the reserve 0.3·19.62 − 1.962 = 3.924.

  All are consistent.
- **What the oracle actually validates is the simulation, not the core's outputs.** The core's cut, moment and resultant outputs are validated only by same-solve consistency (`same_solve_body_inertia`, node conservation, wrench-shift identities), except where an attributed quantity coincides with an independent one, such as the contact moment −R·T.
- **Sign conventions** (flow positive into the owning component; the load on the subsystem is minus the exterior port's flow) are correct.
- **Moving and non-COM references.** `transport_wrench` is the instantaneous transported moment, as documented. The same-solve check uses Σ I·z + (r − ref) × m·a, which is valid for any instantaneous reference point.
- **Events.** `event_rows` and `snapshot_index` expose duplicate-timestamp rows. The default "nearest" picks the left row and returns `at_event`.
- **Double-counting 1-D flanges.** CS2 Q1 and counterexample C4 below confirm that PlanarMechanics joints react their 1-D flange loads through their planar frames. Keeping 1-D cuts in `non_planar_cuts` and never adding them to the planar balance is correct. Preserving non-planar or thermal cuts is **not** the same as computing a complete physical balance; the core preserves them but does not complete the balance.

## 3. Counterexamples (`cx/ReviewCX.mo`, `cx/run_cx.py`, `cx/cx_results.json`)
| # | Construct | Frozen-core behaviour | Assessment |
|---|---|---|---|
| C1 | A `connect()` to a **disabled conditional** component (legal Modelica; the connection is dropped) | Refuses the whole topology: "Connection references inactive or unknown component 'push'" | **Over-refusal; usability blocker.** Sollab models use this pattern, for example `experiments/force-provenance/integrated/IntegratedCases.mo` (push, hinge spring) |
| C2 | `for`-loop connections over component arrays | Refuses: "Unresolved non-integer connection subscript … 'i'" | Fails closed. A coverage gap: `sollab_analysis._loop_ranges_for_ports` already resolves loops but is not reused |
| C3 | Mass inside a **nested user component** (`MassyArm`), plus `enableGravity=false` set by an instance modifier | The modifier is read correctly. But the nested 2 kg has no gravity record; `planar_resultant_force` is **19.62 N short** of the true Σm·a; there is **no completeness status**. The only signals are the `non_body_members` list and a 35.3 N same-solve mismatch | **Consequential defect.** A partial sum is returned under the name "resultant". This violates "never present a partial sum as a total" unless the caller notices the mismatch |
| C4 | A joint drive flange inside the selection, loaded by an outside 1-D spring | Planar cuts close (same-solve difference 0). The 1-D cuts are listed separately | Correct (no double count) |
| Q-b (usability) | Filtering `unsummed_planar_records` by `"port"` | `KeyError`: gravity records have `"body"`, not `"port"` | Minor API inconsistency (heterogeneous record shape) |

## 4. Duplication
- **Reused correctly:**
  - `sollab_analysis._assembly_elements`, `_assembly_connections`, `_resolve_condition`, `_bool_param`, `_expand_array_names`;
  - `native_run.read_trajectory`;
  - `event_balance.composite_body`, called by the driver.

  `mech_sb` is borrowed as a record concept only; I did not re-examine it here.
- **Duplicated.** There are now **three** connection-graph walkers:
  1. the `energy_ledger` `_connected_ports`, which gives a flat port set plus the loop resolver;
  2. the union-find in the merged `experiments/force-provenance/experiment_native.py`, with port subscripts;
  3. this core's union-find typed by connector class.

  The core also overlaps the merged force-provenance attribution in purpose: unsummed per-port cuts, ambiguity flags, and keeping non-planar cuts separate. The two differ in coverage. Force-provenance has rope and `WorldForce` roles, a rigid-cluster test and fingerprints. This core is connector-typed and keeps 1-D and other domains separate. Any integration should keep **one** extractor, not three.

## 5. Real marginal effort (`transfer_cs2.py` query driver, about 121 lines)
| Category | Lines |
|---|---|
| Core composition (topology, trajectory, events, snapshots, 6 `subsystem_cut`, 6 `reduce_planar_loads`, 1 `project_vector`) | about 15 |
| Configuration-specific reasoning (component-name sets, building the moving contact point from R, Revolute-flange reasoning) | about 20 |
| Embedded verification against the model's own observables (`u`, `L_rope_drift`, `frictionMode`, `refused*`) | about 45 |
| Reporting | about 45 |

**Repeated questions** (`repeated_queries.py`, 13 code lines in total, including setup). Three new natural questions on the same CS2 simulation took **2–3 lines each**, and the answers check physically:
- **Q-a:** plank loads at 0.30 s are friction +1.962 N, the cylinder's weight −19.62 N through the axle, and the floor normal 49.05 N.
- **Q-b:** the floor normal is unchanged across the slip-to-roll event (49.05 N).
- **Q-c:** the cylinder's net force is 5.232 N = m_c·a_c. Its moment about the moving plank COM is −0.8502 N·m = I·α + 0.125 m × 5.232.

So successive questions over one simulation **do** reduce to short compositions. The 74% reduction in FINDINGS compares different configurations and is not a general result.

**Still manual:**
- choosing membership sets by instance name;
- reference geometry, such as the contact point from R;
- host-joint and flange semantics;
- knowing which model-defined observables exist;
- judging completeness (see C3);
- choosing the event side.

## 6. Verdict
**Preserve as exploratory source. Do not integrate yet.**
- **The good:** the core is small and readable, reproducible exactly and correctly signed. Its non-planar separation prevents a real double-counting error, and it supports cheap repeated questions on a simulation that already exists.
- **Demonstrated blockers before any integration:**
  1. **C3**: there is no completeness status, so partial resultants appear complete;
  2. **C1**: legal disabled-conditional connections are over-refused;
  3. **C2**: loop connections are not resolved, although the ledger already has a resolver;
  4. the heterogeneous record shape;
  5. three duplicate connection extractors;
  6. the unpinned `sollab-main/tools` import.
- **Optional extensions, not blockers:** 3-D, ropes and others.
