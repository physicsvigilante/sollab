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

## Freeze hashes (SHA-256)
```
bc7080a1160f4fe8375b632f694d661b11c246a093df7848317cf6e1a2900826  PILOT-PROBLEMS.md
5db3f8a877b5d1d93e8b7b7ae3d75587b18dfb6c312a6b80c7461004f47eee4b  PILOT-ORACLES.md
0c03dff4d180d3f1225f02afcb796ef3e397a3a7f82527818708bdc121bc3785  PILOT-PREREGISTRATION.md
77fdd55f231d94d1a95b3b3ffd0b1500ecd96a7ada1bd09fd4c611617a12c45d  oracles/verify.py
```
