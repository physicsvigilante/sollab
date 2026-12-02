# Sollab Milestone 2 — Phase 2B integration report (composition-seam stress tests)

> Repository copy. The original is in the local assessments folder (outside the repository). Paths such as `astra-derivations/...` and `opus-sealed/...` refer to that folder; their key documents are copied alongside this file: `ASTRA-INDEPENDENT-DERIVATION.md` and `OPUS-SEALED-CS1B-DERIVATION.md`.

Coordinator and independent reviewer: Opus 5.5 High. Date: 2026-12-02.
Branch `lab/m2-phase2b` (based on `main` `c3bbc12`), head `6a2d7df`.

Evidence labels used below:
- **[V]** independently verified by Opus (rerun or re-derivation);
- **[R]** reported by the agent and reviewed;
- **[D]** derived analytically.

## 1. Outcome
All three composition seams compose from existing components (MSL 4.1.0, PlanarMechanics 1.7.0,
Sollab 0.1.0), with **no new library components and no hand-written equations of motion** [V]
(line review of all three models).

| Seam | Model | What it proves |
|---|---|---|
| CS1a | `RopeFrictionInclineOscillator` | 2-D `PlanarRope` ↔ 1-D stick/slip (constant N); 5 slip arcs and a final stick |
| CS1b | `ObliqueRopeLoadDependentFriction` | rope-angle-dependent normal force fed into MSL `Brake` (dynamic-N loop); lift-off refusal; reversal |
| CS1c | same model, two scenarios | refusal of ill-posed (non-unique) contact at initialization, via the reconciled indicator `D` |
| CS2 | `RopePulledCylinderOnPlank` | Phase 2A rolling chain carried into a PlanarMechanics frame tree with `PlanarRope`; slip→roll; edge refusal |

## 2. Scientific basis
- **Shared, frozen problem specification.** `docs/phase2b/CS-PROBLEM-SPECS.md` (`1f8a422`) plus
  Amendment 1 (`66ceb90`).
- **Two independent derivations agree fully** [D]: Astra's, and Opus's, which was sealed
  beforehand.
  - CS1b kinematics: `ÿ_M = −cos β·ẍ + sin²β·ẋ²/ℓ`.
  - Uniqueness condition for the sliding contact: `D = m + M cos β (cos β + j μk sin β) > 0`.
  - The previously proposed condition `m + M cos β − μ M sin β > 0` was **wrong** (missing
    factor `cos β`).
  - CS1c: non-unique positive-load states exist, but a trajectory that starts unique cannot
    reach them (Astra's proof, checked step by step), so CS1c is an initialization refusal.
  - See `RECONCILIATION-CS1-CS2.md`.

## 3. Verification (independent rerun by Opus, 1.28-dev, committed text `6a2d7df`)
- `checkModel` balanced with 0 warnings for all 3 models [V].
- All **51** oracle checkpoints pass; the worst error is **37.2 %** of the allowed tolerance [V].
- Event/refusal times versus the reconciled oracles [V]:

| Scenario | Event | Δt |
|---|---|---|
| CS1a | 5 transitions | ≤ 6.0e-10 s |
| B1 | lift-off | 6.0e-10 s |
| B2 | reversal | 5.8e-11 s |
| B2 | lift-off | 6.5e-10 s |
| C1/C2 | slip→roll | 1.3e-14 s |
| C2 | edge | 2.1e-12 s |

- CS1c-init, CS1c-init (positive-N start) and CS1c-singular all refuse at t = 0 [V]. The
  D-guard never fires on B1/B2: D_min = 1.4059 kg (B1) and 1.0821 kg (B2) [V].
- `animate` invariance, warm-override parity and fail-closed controls pass [V].
- My own separately written comparator agrees with the harness on grid checkpoints [V].
- Dual runtime (1.27.1 + 1.28-dev): all pass; cross-runtime event differences ≤ 4e-10 s [R].
- Regression on 1.28-dev: M1 29/29, Phase 2A 7/7. `qualify_m1.py` and `qualify_m2.py` are
  unmodified [R].
- Archived official 1.28 browser build: B1 lift-off at 0.5533215856 s (6e-10 s from the oracle)
  and C1 rolling at 0.2038735984 s [R]. Two smoke cases only.

## 4. Process record
- **Neon** implemented the three seams first; I reviewed that work and accepted it.
- Neon's second round was cut off by a provider quota and checkpointed unchanged as `ef770cf`.
  The owner then temporarily retired Neon.
- **Astra** audited and completed the work:
  - `7108657` applied the specified `D > 0` boundary; the WIP had a 1e-12·m safety margin;
  - `6a2d7df` added fail-closed checks for extra mode transitions, missing lock data and
    `checkModel` diagnostics.
  - The cookbook edits are generic, with no pilot leakage [V].

## 5. Findings worth carrying forward
1. **Reusable patterns** (now cookbook §7):
   - load-dependent friction via `Brake` fed by a measured prismatic reaction;
   - nested prismatics for relative motion;
   - the 1-D rolling chain inside a frame tree;
   - a refusal-guard pattern;
   - the general lesson that **a bilateral guide plus a friction state machine can silently hide
     a non-unique unilateral contact**, so load-dependent-N friction needs a derived uniqueness
     indicator.
2. **No library gap was found** for these seams. The pulley-inertia/drum gap (single rope tension
   `T`, zero hub torque) remains a Milestone 4 item, established from source; it was not
   exercised here.
3. **Library hygiene, outside the Phase 2B scope:**
   - `SpringView` lacks `noEvent`;
   - `animateKinematicSpin` adds a solver state;
   - `HeatCapacitor` nominal = 300 K interacts with tolerance (examples now use 1e-11; 1.27.1 run
     time +4–38 %);
   - the qualification harness crashes with a traceback rather than a clean FAIL when given a
     relative `--sollab` path. It still fails closed.
4. **The CS1c-singular probe** refuses only because `D` evaluates to exactly 0.0, which is
   fragile on other compilers. It is an optional probe, and this is documented.

## 6. Exploratory linearize study (non-blocking; Milestone 3 input)
- **Round 1 [V-spot-checked]:** native `linearize` reproduces all small-oscillation frequencies of
  three `PlanarRope` equilibria to < 5e-8 rad/s. `L0(fixed=false)` is harmless. Hazards:
  - non-equilibrium operating points;
  - truncating wrap states;
  - misreading zero modes.
- **Round 2 [R]:**
  - 1.27.1 matches 1.28-dev on the three equilibria.
  - **A real failure near a 0.1 mm rope span.** Finite-difference samples leave the rope's valid
    domain; OMC logs a negative square-root argument and still emits a wrong matrix. A smaller
    differentiation step recovers 20.3508 against 20.3504 rad/s.
  - A locked friction element gives a misleading linearization: it allows drift and misses
    breakaway.
  - A one-page author-guidance draft exists (`astra-linearize/round2/`). It is proposed for
    Milestone 3 and is **not** in the cookbook.

## 7. Open items requiring owner decisions
1. **Held-out authoring pilot.** Pre-registration is frozen (SHA-256 in `OPUS-INTEGRATION-NOTES.md`)
   and all five oracles are independently verified by Opus. It cannot run as registered, because
   the registered subject (fresh Neon) is retired. Options:
   - (A) defer until Neon returns;
   - (B) authorize fresh isolated Astra sessions with blindness controls and a recorded protocol
     deviation;
   - (C) another fresh model.
2. **External acceptance review** of `lab/m2-phase2b` by Pro, before merging to `main`.
3. **Merge to `main`** after acceptance.
4. **Milestone 3 scoping**, informed by the linearize study.
