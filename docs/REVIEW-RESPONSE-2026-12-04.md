# Response to the independent review of 4 December 2026

| Label | What the review examined |
|---|---|
| M | `main` `7d18b5a` |
| Q | `lab/native-query-core` `92d530a` |
| V | `lab/native-overlay` `b0731bb` |

Each finding was re-evaluated against the current code. It was then corrected on its own lab branch, and nothing was merged. The evidence archive is kept privately, outside this repository.

## Findings, evidence level and outcome

| # | Finding | Review evidence level | Re-evaluation | Correction (branch, commit) | Regression and qualification |
|---|---|---|---|---|---|
| 1 | Symbolic M/F/K: a probe reused by a second source gives a silently scaled M and K (`Echo`: M = m/2, K = k/2) | **Confirmed native counterexample** on OMC 1.27.1 Linux. Neon had found the same independently on 1.28-dev | Confirmed on both Windows runtimes. The compiled export cannot separate the reuse from a legitimate connected joint flow: OMC merges both into aliases of the source parameter | `lab/effort-isolation` `881277b`: isolation is now checked on the same build's flattened model; any use of the probe outside its source is refused | `experiments/native-symbolic/EffortIsolation.mo`: 1 admitted and 7 refused controls, each with its native release acceleration, on 1.27.1 and 1.28-dev. Ladder figures unchanged. 13 unit controls. The review's own Linux `Echo` export with its flat model is also refused |
| 2a | Query core: a `PlanarMechanics.Parts.Body` subclass escapes inertia discovery | **Synthetic witness** (exact function excerpts) plus an analytical trace | Confirmed **natively**. With the `92d530a` core, a falling subclass and a wrapped subclass were both `complete_same_solve_closed` with a zero resultant | `lab/native-query-core` `04916b4`: ancestry and mass or inertia declarations are now inspected; such members make the cut `incomplete` | `fixtures/QueryContract.mo` `FreeFall`. Native m·a equals the free-fall oracle; the exact Body is complete, and the subclass and the wrapped subclass are refused |
| 2b | Completeness certified against an incomplete inventory | Analytical | Confirmed as above. An empty inventory closed trivially | Same commit: `no_accounted_body_inertia` makes the cut `incomplete` | Same fixture |
| 2c | `snapshot_index(side="right")` near an event returned the left row | **Synthetic witness** on the exact function | Confirmed **natively**: at CS2's start-time event block, a right request 2e-12 s later returned the first row | Same commit: the requested side is applied inside the duplicate-timestamp block | Every CS2 friction transition at offsets 0, ±2e-12 and 1e-9 s |
| 2d | A NaN reference point passes completeness (from Sol's earlier review) | Earlier review | Confirmed natively with the `92d530a` core | Same commit: non-finite references are refused | `FreeFall` |
| 3 | Overlay: channel compatibility treated as pairing proof | **Confirmed reproduction**: an altered scene passed every check | Confirmed: a CS2 scene with a static offset moved 2.4 m was accepted | `lab/native-overlay` `3bcec78`: pairs are recorded at export and verified before augmentation; sidecars report `channel_compatibility` and `input_pairing` separately; `verify_provenance` requires every recorded file | Controls: the altered scene is refused against the record and labelled `caller_supplied_unverified` without one. Every regenerated input and output is byte-identical to the previous evidence |
| 4 | Earlier overlay evidence rechecked on Linux | Positive qualification from the reviewer's rerun | Consistent with the local evidence | None needed | Native channels, metadata and round trips unchanged |
| 5 | Rope slackening in an interactive gas–spring–pulley model | **User-reported observation** | Not reproduced on that model. A Sollab-owned probe shows that a default `PlanarRope` fails the run at zero tension, while `stopAtDomainBoundary = true` stops exactly at the oracle time | None. This is an architectural research question | `lab/rope-regimes` `1f25dd2`: `experiments/rope-regimes/README.md` and `probe.py` |

## Remaining uncertainty

- **Symbolic.** Pairing the flattened model with its build is the caller's responsibility; only the class name is checked. The isolation check refuses anything it does not recognise, such as probe uses inside `if`, `for` or `when` statements, so it can over-refuse. Positive admission is qualified on the existing ladder and `Single`.
- **Query core.** A member whose inertia appears only in custom equations, with no mass-typed declaration, is still caught only by closure. Qualification is on 1.28-dev only.
- **Overlay.** A verified pair means the hashes match those recorded at export. It does not certify what OMC did inside the run. No OMEdit GUI was opened in this pass.
- **Rope regimes.** The reported failure is consistent with the slack assertion, but has not been confirmed on the interactive model.
