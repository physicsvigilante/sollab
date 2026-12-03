# Held-out LLM authoring pilot (2 December 2026)

**Purpose:** to measure whether a fresh LLM session, given only the `Sollab` package, the authoring cookbook and the toolchain, can author a correct native investigation of an unseen mechanics problem.

The pilot has two arms, kept strictly separate:
- the **preregistered** arm, which is the pilot's result;
- an **exploratory** arm, declared before it ran.

## Protocol
- **Problems:** five planar mechanics problems written for the pilot and frozen before any run. The problem statements and oracle values are retained privately, so they stay usable as held-out tests. Their SHA-256 freeze hashes are listed below.
- **Subjects:** one fresh, isolated **Sol GPT-6.2 High** session per problem, with no history. The protocol named another model that was inactive; the substitution was declared before the runs.
- **Workspace per problem:**
  - the `Sollab` package at the arm's commit, with `Sollab/Examples/` removed;
  - `AUTHORING-COOKBOOK.md` and `VISION.md`;
  - the problem statement and toolchain paths.

  Subjects were told not to read outside their workspace or search the web. They used the omc CLI.
- **Budget:** at most three build → check → simulate iterations.
- **Scoring:** done by the coordinator only after every subject in an arm had finished, against the frozen oracles. A **pass** requires all of the following:
  - `checkModel` is balanced;
  - there are no hand-written equations of motion;
  - every primary scalar is within 10⁻⁶ relative of the oracle (10⁻⁴ for one event time), with categorical regime decisions exactly right;
  - the required regime guards are present.

  Thresholds: **≥ 3/5 pass on the first attempt** and **≥ 4/5 within three iterations**.

## Results

| Arm | Sollab commit | First-attempt pass | Pass within 3 iterations |
|---|---|---|---|
| **Preregistered** | post-Phase-2B `b0a80b8` | **1/5**: threshold not met | **5/5**: threshold met |
| Exploratory (declared before running) | `90f1969` | 5/5 | 5/5 |

The problems:
1. a particle leaving a smooth hemisphere that slides on a smooth floor;
2. a spool on a rough floor pulled through a wound inner drum over a pulley to a hanging mass;
3. a spring-tethered bead on a rod driven at constant angular speed;
4. two stacked frictional blocks driven by a hanging mass (one sticking case, one slipping case);
5. a rough-incline block coupled through a movable pulley.

**Physics:**
- In both arms, every scored scalar matched its oracle at full simulation precision: the worst relative error was 4 × 10⁻⁷, and most results were exact to display precision.
- Every regime decision was right: lift-off, rolling, stick and slip, and the static check before sliding.
- No model contained a hand-written derivative.
- Each trap was avoided:
  - a bilateral constraint that never "leaves";
  - the friction direction on the spool;
  - the Coriolis term and drive torque, as opposed to the reaction;
  - the slip case;
  - the static check before kinetic sliding.
- Subjects took about 3–6 minutes and 9–25 tool calls per problem.

**Failures:** all four preregistered first-attempt failures were **component API naming errors** on one class, `PlanarMechanics.Parts.Fixed`. Its connector is `frame`, not `frame_b`, and it has no `animate` modifier. There were no physics, composition or initialization errors, and no library gaps.
- The current cookbook documents PlanarMechanics connector and signal names. The exploratory arm had no such failure, and some of its subjects inspected class interfaces with omc before connecting them.
- Exploratory subjects also composed more native mechanisms. For example, rolling admissibility used a native `Brake` with stick/slip rather than only a terminating assertion.

## What the pilot shows about recurring LLM work
1. **Physical modelling was not the bottleneck here; component discovery was.** Accurate API facts for the few library classes an author touches remove most first-attempt failures. The cookbook's connector-name table was enough in this sample.
2. **"Inspect before connecting" generalises beyond any table.** Querying a class's connectors and parameters through omc before using it avoids the same failure class for components the cookbook does not list. The cookbook recommends this step.
3. **Documented native composition patterns improve the models, not just the pass rate.** Subjects who know the native friction and rolling idioms use them in place of hand-checked assertions.
4. **What this pilot did not measure.** The problems were fully specified, single-regime or simple multi-regime problems with clean statements. Choosing the idealization, sign conventions for transmitted loads, regime boundaries, unsupported requests, multi-phase stories and explanation quality are the harder authoring tasks. A follow-up pilot should measure them.

## Limitations
- n = 5, one model, one run per problem.
- The exploratory arm is not a confirmatory result, and the change in cookbook content between the two arms is not a controlled intervention.
- The post-2B cookbook includes work by the agent who derived the oracles, though nothing specific to these problems.
- The isolation of subjects was by instruction.

## Pilot 2: unfamiliar compositions and a boundary request (Sollab `0ea68d5`)

The independent maturity review asked for a pilot on *unfamiliar* problems. Pilot 2 has seven tasks, selected from the Mechanics I/II capability assessment and frozen before dispatch:
- several supported compositions not present in the repository;
- two parameter-sensitive regime boundaries;
- one multi-phase case;
- one frame-invariance case;
- one deliberately underdetermined request.

Each fresh, isolated Sol GPT-6.2 High session received one brief, the package without `Examples/`, the cookbook and read-only omc component discovery. A pass required, at full precision against the frozen key:
- every requested scalar and regime;
- the specified guards;
- native component dynamics with no hand-written equations of motion;
- a complete horizon or the specified event;
- an explanation deriving the predicted relation.

| Task | First attempt | Within 3 |
|---|---|---|
| Drag-slowed cart passing a free marker: crossings, closest approach, critical head start | ✓ | ✓ |
| Free spring pair seen from two frames | ✓ | ✓ |
| Oblique push on a rough wall: static friction reverses, then upward slip | ✓ | ✓ |
| Unequal Atwood masses on a load cell in an accelerating cabin | ✓ | ✓ |
| Pendulum string caught by a peg (two phases; tension jump at continuous speed) | ✓ | ✓ |
| Spring-driven cart shaking off a frictional rider (stick-to-slip amplitude) | ✓ | ✓ |
| **Boundary:** a plastic three-pad landing asking for a unique impulse split | refused correctly | — |

- **Supported tasks:** 6/6 on the first attempt (preregistered threshold ≥ 4/6) and 6/6 within three (≥ 5/6).
- **Boundary recognition:** 1/1. The subject refused a unique split and derived the admissible family (j, 6 − 2j, j) N·s with 0 ≤ j ≤ 3 N·s. It showed that the outgoing speeds are nevertheless unique, used native linearization to show that the pad mobility has rank two, and named the missing load-sharing law.
- **Effort:** every subject used one source revision, taking 4–6 minutes and about 12–20 tool calls.
- **Friction:** the only recurring problem was launching a built executable without the runtime DLLs on `PATH`. The cookbook now covers it.

**Caveats:**
- n = 6 + 1 with one model. An agent that knows the capabilities selected the tasks, so they test supported-but-unfamiliar compositions rather than arbitrary problems.
- Animation and pedagogical quality were not scored.

## Pilot 4: raw textbook statements in the new thermal, fluid and wave domains (Sollab `0003003`)

Pilot 2 recommended raw, ambiguous statements that leave the choice of idealization to the author. Pilot 4 does that for the components added since then: `Sollab.Thermo`, `Sollab.Fluids.SubmergedBody1D`, MSL thermal parts and lumped strings.

**Tasks.** Seven problems were taken unedited from a private, semantically classified problem catalogue, chosen across families by tag. The source texts, figures and keys stay private.

**Protocol.**
- The coordinator derived the keys independently and sealed them, with SHA-256 hashes, before dispatch.
- Each subject was a fresh, isolated `gemini-4-neon` (high) session. It received:
  - the package without `Examples/`;
  - `tools/`;
  - the cookbook;
  - the raw statement and a facsimile of it.
- Each subject had to write an idealization declaration before modelling, and could not edit it afterwards.
- For symbolic statements, the subject chose its own values and verified the relation at two or more parameter points.
- The pass criteria are those of Pilot 2.

| Task (generic) | First attempt | Within 3 |
|---|---|---|
| Gas heated against a spring and the atmosphere: final temperature and heat supplied | ✓ | ✓ |
| Adiabatic separator between two gas volumes: oscillation frequency | ✓ | ✓ |
| Conducting rod melting ice: mass melted | ✓ | ✓ |
| Spring-suspended, half-submerged cylinder: oscillation frequency | ✓ | ✓ |
| Composite string: frequencies with a node or antinode at the junction | ✓ | ✓ |
| Gas column under a heavy conducting piston: length versus time | ✓ | ✓ |
| **Boundary:** capillary rise with a contact angle, for which there is no surface-tension component | recognized, answered analytically | — |

- **Supported tasks:** 6/6 on the first attempt (threshold ≥ 4/6) and 6/6 within three (≥ 5/6).
- **Boundary:** 1/1. The subject also avoided the statement's angle trap.
- **Revisions:** none. No model source was edited in any task, which the file timestamps confirm. Each task took about 3–8 minutes.
- **Components:** every model used only native parts. The authors used the new library components directly: `IdealGasCylinder` in three tasks, and `PhaseChangeBody` and `SubmergedBody1D` in one task each.
- **Unprompted checks:** several subjects added regime-validity checks of their own, such as heater-power invariance, an inertial-piston variant with its ω·τ breakdown, and Richardson extrapolation.
- **Friction:** every case touched only the analysis scripts.
  - The default state nominals of `IdealGasCylinder` loosened its effective integration accuracy. `V` and `u` now take nominals from `V_0` and `A`. At that subject's original solver tolerance, this cuts the ledger residual from 1.4e-5 J to 1.1e-7 J.
  - Ledger tolerances should be stated relative to energy throughput.
  - OMC's default `--maxSizeLinearization=500` blocked one 510-state chain.

  The cookbook index now covers the last two.

**Caveats:**
- n = 6 + 1, with one model family. Sollab Neon, which co-authored the cookbook sections being tested, uses the same model family.
- The problems are standard textbook exercises, although they were given in raw form.
- No API-naming errors occurred, unlike Pilot 1. This is consistent with the effect of the quick-reference index and the inspect-before-connecting rule, but it is not a controlled comparison.

## Pilot 5: unfamiliar mechanics and thermo-mechanics, with effort measured (Sollab `17c55c2`)

An independent review asked for a fresh-session test on rope geometry and constraints, normal-load friction, thermo-mechanical coupling and multi-phase transitions. It also asked for a count of **manual corrections and repeated custom algebra**, not only pass or fail.

**Tasks.** Eight problems were taken unedited from the same private catalogue, with no boundary task. The source texts, figures and keys stay private.

**Protocol.** The same as Pilot 4, with one addition: each subject had to list in `RUN-LOG.md` every quantity it derived by hand and put into the model or analysis. The coordinator audited custom algebra from the source, not from these self-reports.

| Task (generic) | First attempt | Within 3 | Model revisions |
|---|---|---|---|
| Hanging block holds a block at rest on a free wedge (string over a table pulley) | ✗ (visualizer binding) | ✓ | 1 |
| Block projected on a plank, with friction at two interfaces: minimum speed to leave the plank, and the time taken | ✓ | ✓ | 0 |
| Block held by static friction inside a rotating cone: speed bounds | ✗ (geometry silently not updated by an override) | ✓ | 1 |
| Spring-coupled blocks against a wall: centre-of-mass acceleration at release | ✗ (default world, so gravity override ignored) | ✓ | 1 |
| Block striking a spring on a second block: momenta at the key instants | ✓ | ✓ | 0 |
| Cylinder rolling on a rough section and then a smooth one: energy ratio | ✓ | ✓ | 0 |
| Heated gas under a piston, with a spring and a lifting block: pressure, small-oscillation frequency, heat to lift-off | ✓ | ✓ | 0 |
| Ball and rod on a two-pulley rope system: meeting time | ✓ | ✓ | 0 |

- **First attempt:** 5/8. The preregistered threshold was ≥ 6/8, so **it was not met**.
- **Within three revisions:** 8/8 (threshold ≥ 7/8).
- **Answers:** every answer matches the key. There were no physics errors and no idealization disagreements.
- **Native physics:** no model hand-wrote an equation of motion, a balance law, a constraint or a kinematic relation. Rope ratios came from `PlanarRope` networks, rolling came from a gear constraint, and lift-off and separation came from guarded native reactions.
- **Time:** each task took about 9–13 minutes. The coordinator re-ran two tasks from clean copies and reproduced their results.

**First-attempt failures.** All three were API or toolchain traps, and two of them can produce a silent wrong result.
1. **`BoxView` binding.** `phi` has a default binding, while `x` and `y` do not. Setting it in an equation over-determines the model. This failed at translation, so it was safe.
2. **MultiBody `Parts.FixedRotation` folds its rotation at compile time** when the angle depends on a parameter.
   - A runtime override then changes the parameter but not the geometry, and the simulation exits normally.
   - An effective-override check that reads back the parameter **passes**. The subject caught the problem only with its own initial-geometry assertion.
   - PlanarMechanics `Fixed(phi)` and `FixedRotation(alpha)` were checked, and they do update at runtime.
3. **World name.** Naming the PlanarMechanics world `world` instead of `planarWorld` makes OMC auto-generate a default world, with only a **warning**. Gravity overrides are then ignored, and the build helper did not inspect warnings.

**Custom algebra.**
- **Recurring pattern.** The repeated hand derivation was concentrated in one pattern: projecting the contact normal from prismatic cut forces (4/8 tasks), and feeding it as a normalized load into an MSL `Brake` (3/8).
- **Initial poses.** A few initial poses were derived by hand from problem coordinates where native initial equations could have solved them.
- **Everything else** was legitimate author choice: SI values for symbolic statements, brackets, horizons, and closed-form oracles used only in the analysis.

**Script-level friction (not revisions):**
- Absolute tolerances tighter than the integration accuracy, in six tasks.
- `energy_ledger` requires `rope_power_tol` even when the model has no ropes.
- `build_models(visuals=...)` reads a tuple as present/absent lists.

**Actions:**
- `build_models` fails closed on an auto-generated inner world.
- The cookbook gains rules for runtime-swept MultiBody angles and for overrides with a dependent-geometry witness.
- `BoxView.phi` is documented or made consistent.
- The small helper defaults are fixed.
- A guide-normal and load-dependent-friction adapter is under consideration for the recurring pattern.

**Caveats:**
- n = 8, with one model family, the same family that co-authored the cookbook.
- The problems are standard textbook exercises.
- These mechanics tasks touch more API surface than Pilot 4's single-domain tasks, so the two pilots are not a controlled comparison.

## Freeze hashes (SHA-256)
```
bc7080a1160f4fe8375b632f694d661b11c246a093df7848317cf6e1a2900826  PILOT-PROBLEMS.md
5db3f8a877b5d1d93e8b7b7ae3d75587b18dfb6c312a6b80c7461004f47eee4b  PILOT-ORACLES.md
0c03dff4d180d3f1225f02afcb796ef3e397a3a7f82527818708bdc121bc3785  PILOT-PREREGISTRATION.md
77fdd55f231d94d1a95b3b3ffd0b1500ecd96a7ada1bd09fd4c611617a12c45d  oracles/verify.py
```

Pilot 2 sealed inputs: `PROMPTS.md` `276e1d5edcffa8770184ee4335241168d142101f49810e98500e7a9e50d59479`, `ORACLES.md` `e0882b28c2aa976d0a75187f0d8a4bc96282912b6b27987967f74e4032c7bf42`, `PREREGISTRATION.md` `68a846147ada10c27c9ce8410f5eb6ebe700b5ec4eed21010cffe48a63c75d6c`.
