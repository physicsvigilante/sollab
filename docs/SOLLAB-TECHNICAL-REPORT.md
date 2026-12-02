# Sollab: Comprehensive Technical Report for the `mech_sb` Team

**Date:** 2026-12-02  
**Repository:** `https://github.com/physicsvigilante/sollab` (`BSD-3-Clause`)  
**Reported Baseline:** `Sollab v0.1.0` — Milestone 1 (`013f97c`), Milestone 2 Phase 2A (`4506c34`), and WebAssembly Browser Compatibility Investigation (`eed1d89`)  
**Audience:** Engineering team of `mech_sb` (`https://github.com/physicsvigilante/mech_sb`)  
**Purpose:** Self-contained technical account of Sollab's evolution, architectural decisions, experimental evidence, achieved capabilities, failed/superseded approaches, genuine limitations, and comparative insights — written to inform independent architectural judgment without prescribing a particular relationship between the two projects.

---

## 1. Executive Summary

**Sollab** began with the same broad aspiration as **`mech_sb`**: building a scientifically reliable, composable, interactive, and LLM-authorable environment for classical mechanics (using JEE-level physics problems as an initial demanding proving ground, without limiting the architecture to textbook exercises). Where `mech_sb` pursued a **from-first-principles Python + SymPy exact symbolic architecture** (currently ~170 Python modules, ~10.3 MB Python + 2.3 MB JS, ~9,162 tests, explicit symbolic/dyadic rational certificates, explicit hybrid mode state machines, immutable binary64 snapshots, and dedicated web replay pages), **Sollab took the opposite architectural bet**:

> **Maximize reuse of an existing industrial acausal modeling ecosystem — Modelica, the Modelica Standard Library (`MSL 4.1.0`), `PlanarMechanics 1.7.0`, and OpenModelica (`OMC` / `OMEdit`) — and add custom Modelica components only when experiments prove a recurring gap.**

After a month of systematic experiments (including several illuminating dead-ends with custom viewers, UI automation, and JSON specs), here is what that bet actually produced:

1. **Extreme implementation leverage:** The entire reusable `Sollab` library is **27 pure Modelica `.mo` files totaling 120,819 bytes (118.0 KB, ~46 KB zipped)** — with **zero** custom compiler, **zero** custom DAE/ODE solver, **zero** custom 3D renderer, **zero** custom JSON authoring DSL, and **zero** custom MCP bridge.
2. **Genuine acausal multi-domain composability:** Standard `PlanarMechanics` frames (`Frame_a`/`Frame_b`), MSL translational/rotational/thermal/electrical connectors, and one reusable `Sollab.Ropes.PlanarRope` component compose arbitrary fixed/moving inclines, wedges, multi-pulley oblique routes, springs, four-bar linkages, DC-motor crank-sliders, stick-slip rolling cylinders, falling rods, and bounded elastic impacts — with the Modelica compiler performing symbolic index reduction (Pantelides), equation tearing, and C/WASM code generation automatically.
3. **High numerical accuracy with fail-closed qualification:** **29/29** Milestone 1 checks (`Q01–Q29` + 12 harness self-tests) and **7/7** Milestone 2 Phase 2A checks (`M2-01..M2-07` + 7 self-tests) pass with **0 warnings** across two independent desktop OpenModelica runtimes (`1.27.1` stable and `1.28.0-dev.2213`), matching analytical/RK4 oracles and `mech_sb` benchmark specifications to `1e-8 .. 1e-16`.
4. **Unexpectedly strong LLM authorability & interactivity:** Authoring plain `.mo` source directly in 2 MCP calls (`createClass` + `setSourceCode`) beat both custom JSON specs and GUI-click automation. Exposing scalar top-level parameters without `Evaluate = true` enables **camera-preserving warm `resimulate` in ~0.24–0.30 s without recompilation** on both desktop and browser OMEdit, updating both physics trajectories and bound 3D geometry live.
5. **Zero-edit browser portability via official OpenModelica WebAssembly:** In an independent investigation on `playground.openmodelica.org/1.28/` (`v1.28.0-dev.2223`), **10/10 unchanged `Sollab.Examples` models** compiled via `wasm-jit` in **`0.066 s – 1.93 s`** (3×–10× faster than desktop GCC!), matched desktop numbers to `1e-9 .. 1e-16`, rendered native Qt Quick 3D WebGL animations (including true 3D helical springs) in browser `OMEdit-qt`, and ran warm `resimulate` in **`240 ms`**. The exact working browser build (`91.3 MB`) and pinned MSL/PlanarMechanics zips are self-hostable and now physically preserved with verified SHA-256 checksums.
6. **Clear, demonstrated hard boundaries (where `mech_sb`'s approach has real advantages):** Modelica/OpenModelica does **not** give you exact symbolic/rational proof certificates, general unilateral/multi-impact contact engines, guaranteed zero-bug compiler backends (we hit a real upstream OMC `der(atan2)` bug `#18553`, a `1.27.1` `when`-assert suppression quirk, and a live `2.0.0-dev` WASM `rt_host_lin_solve` regression), or effortless hybrid `reinit` + `PartialFriction` transitions. Its 3D visualizers also dominate large-scene compilation (`88%` of equations and `45×` of `SimCode` time on a 14,588-equation 4-assembly system), and full browser `OMEdit-qt` (`158.5 MB` uncompressed WASM) is desktop/landscape-tablet class rather than phone-friendly.

---

## 2. Development History & Architectural Evolution

Sollab did **not** start with its current clean architecture. It converged there through five distinct empirical phases preserved across branches in `physicsvigilante/sollab`:

```text
Phase 0 (CI + MSL Probes)
  smoke, 01-electromechanical, 02-stick-slip, 03-cylinder-plank (Linux Docker OMC 1.27.1)
      │
      ▼
Phase 1 (Native Visual Export & Custom Viewer Detours)
  04-05 (-d=visxml) ─► 06 (Rerun) ─► 07 (JSXGraph) ─► 08 (Extracted Three.js WASM)
  ─► jsxgraph-omc-workbench / wedge-spring-pulley-rerun ─► 09-15 (narrow pulley viewers + cache)
      │  [Lesson: building custom viewers/adapters creates high maintenance with weaker fidelity]
      ▼
Phase 2 (Native Desktop OMEdit + PlanarMechanics + MCP Pivot)
  native-model-edit-discovery ─► planarmechanics-omedit ─► Track A (Windows UIA)
  ─► Isolated OMEdit 1.28-dev (Qt Quick 3D + MCP port 3001 + camera-preserving resimulate)
      │  [Lesson: native OMEdit + direct .mo MCP authoring eliminates UIA, JSON DSLs & custom viewers]
      ▼
Phase 3 (Approved Vision + Standard Modelica Package: Milestones 0 → 1 → 2A)
  3ed114d (Vision) ─► e00ac11 (M0 cleanup + OMC #18553) ─► 86cea80..013f97c (M1 PlanarRope + Visualizers + Geometry)
  ─► 32343f8..4506c34 (M2 Phase 2A: rolling/slip-to-roll, falling rods, elastic impact -> slip-to-roll)
      │
      ▼
Phase 4 (Official OpenModelica WebAssembly Browser Discovery)
  research/wasm-browser-compat (706429c..eed1d89): 10/10 unchanged WASM parity, OMEdit-qt 3D,
  offline archival bundle preservation, tablet/mobile audit, 14.6k-eq scaling, built-in Assistant audit
```

### Key Turning Points

- **Phase 0 (`experiments/smoke`, `01`–`03`, headless Linux Docker `OMC 1.27.1`):** Proved native MSL components already solved coupled electromechanical systems, Coulomb `SupportFriction` stick-slip, and rolling/slip-to-roll on a moving plank (`03-cylinder-plank`, `f90155d`: exact analytical match to `< 1.1e-12`, momentum residual `<= 3.6e-15`, thermal calorimeter heat accounting via `heatPort`). Crucially revealed that native MSL does *not* infer finite surface boundaries — finite plank exit must be authored explicitly.
- **Phase 1 (`04`–`15`, `jsxgraph-omc-*`, `wedge-spring-pulley-rerun`):** Investigated how to turn Modelica simulations into interactive visuals without duplicating physics. Discovered OpenModelica's native `-d=visxml` scene export (`04-native-visual-xml`, `05-native-visual-primitives`), then tested three external presentation paths: Rerun 0.26.2 (`06`, `wedge-spring-pulley-rerun`), JSXGraph 1.14.3 (`07`, `jsxgraph-omc-workbench`), and extracting OpenModelica's standalone Three.js browser animation modules (`08`–`15`). This phase taught us what *not* to build (Section 3).
- **Phase 2 (`lab/native-model-edit-discovery`, `planarmechanics-omedit`, `OMEdit 1.28-dev`):** Pivoted to testing OpenModelica's own native GUI (`OMEdit`), `PlanarMechanics 1.7.0`, and OMEdit's built-in MCP server (`http://127.0.0.1:3001/mcp`). Key breakthroughs:
  1. `PlanarMechanics 1.7.0` provided native 2D multibody frames, joints, bodies, and visualizers far cleaner than 3D `Modelica.Mechanics.MultiBody` for planar mechanics.
  2. Upgrading desktop OMEdit from `1.27.1` (OSG) to isolated `1.28-dev` (Qt Quick 3D + MCP) unlocked **camera-preserving MCP `resimulate`** in `~0.3 s` with live 3D geometry updates (`993f5c1`).
  3. Direct `.mo` authoring (`createClass` + `setSourceCode`) proved simpler, faster, and less error-prone than JSON specs or step-by-step GUI automation (`a2b1b39`, `90fc28d`).
- **Phase 3 (Approved Vision `3ed114d`, Milestones 0, 1, 2A):** Formalized Sollab as a clean, standard BSD-3-Clause Modelica package (`Sollab/`), filed upstream OMC compiler bug [#18553](https://github.com/OpenModelica/OpenModelica/issues/18553), built and dual-runtime qualified `Sollab.Ropes.PlanarRope` (reusing verified mathematical invariants from `mech_sb` `6a677d8`), added parameter-coupled geometry helpers (`placeTangentNode`, `framePoint`) and zero-load native visualizers (`BoxView`, `SpringView`, `DiskView`, `SheaveView`, `ArcWrapView`, `RodView`, `WeightView`), and implemented Milestone 2 Phase 2A (`CylinderOnMovingPlank`, `FallingRodBaseComparison`, `ElasticImpactSlipToRoll`).
- **Phase 4 (`research/wasm-browser-compat`, `eed1d89`):** Independently tested the unchanged `Sollab` package in official browser OpenModelica (`playground.openmodelica.org/1.28/`), establishing zero-edit browser portability, physically archiving the working WASM build + library zips, characterizing tablet/mobile ergonomics, profiling scalability to `14,588` equations, and auditing the built-in LLM Assistant / WebMCP surface.

---

## 3. What We Learned from Unsuccessful and Superseded Approaches

A major benefit of sharing Sollab's history with `mech_sb` is making clear **which detours looked appealing up front and why we abandoned them**:

| Superseded Approach | Branch / Experiment | What Actually Happened | Concrete Lesson |
|---|---|---|---|
| **Rerun 3D SDK adapter (`0.26.2`)** | `lab/06-rerun-viewer-probe`, `lab/wedge-spring-pulley-rerun` | Required normalizing native XML/MAT array IDs into Rerun entity paths; springs/gears degraded to schematic lines; nanosecond duration timelines hid duplicate-timestamp event rows unless indexed by integer sample sequence; added external SDK + glue code to maintain. | External general-purpose visualization SDKs recreate the exact geometry/event-alignment burden native OMEdit already solves. |
| **JSXGraph 2D browser viewer (`1.14.3`) & custom Python-OMC workbench** | `lab/07-jsxgraph-probe`, `lab/jsxgraph-omc-workbench`, `lab/jsxgraph-omc-spring` | Fast 2D SVG rendering (`~0.96 ms/sample`) and exact recorded-row scrubbing, *but* hit deferred SVG fill updates from JSXGraph's default 100 ms CSS transitions at stick-slip events, required hand-authoring per-scene 2D projections/bindings and a local Python server, and offered no 3D/native IDE workflow. | Building a custom 2D web workbench around OMC duplicates presentation plumbing for every new mechanism class. |
| **Extracting OpenModelica's standalone Three.js animation WASM (`anim/animation.js`)** | `lab/08-native-web-viewer-probe` through `lab/15-runtime-cache` | Verified byte-exact loading of `-d=visxml` + MAT (`10,014` shape-frame checks, max error `2.6e-7 m`), **but exposed three upstream limitations:** (1) `spring`, `pipe`, `pipecylinder`, and `gearwheel` all collapse to solid cylinders, (2) time-based lookup miscolored 8 pre-event rows on duplicate-timestamp transitions, and (3) elementwise rotation interpolation had up to `0.0062` orthogonality error between frames. | Extracting partial viewer fragments gave *worse* fidelity than native `OMEdit` (both desktop and browser `OMEdit-qt` WASM use full Qt Quick 3D, where springs render as true helices). |
| **Windows UI Automation (`Track A`) to drive OMEdit clicks** | `experiments/planarmechanics-omedit/track-a/` (`63b857e`) | Successfully automated `Simulate with Animation` button clicks, window discovery, and verification, *but* UIA scripts were OS-specific, brittle to window focus/DPI/dialogs, and solved a problem better handled by a single manual user click (`Simulation → Simulate with Animation`) followed by MCP `resimulate`. | Do not automate desktop GUI chrome when a one-click human handoff + programmatic `resimulate` is cleaner, cross-platform, and zero-maintenance. |
| **OPC UA (`-embeddedServer=opc-ua`) & FMU 2.0 Interactive Control for live parameter + 3D sweeps** | `experiments/planarmechanics-omedit/physics-lab/PHYSICS-LAB.md` | **OPC UA** allowed live parameter edits in Variables Browser (only on unwrapped component params), *but* updated **2D plots only — not OMEdit's 3D animation window**. **FMU 2.0 ME (`-d=visxml`)** drove real-time 3D animation, *but* OMEdit's Interactive Control panel exposed **continuous states only — not tunable parameters** (mass, length, stiffness). | Neither OPC UA nor FMU Interactive Control delivers live parameter-to-3D exploration in OMEdit; **warm MCP `resimulate`** (~0.24–0.30 s, camera-preserving, zero recompile) was the native mechanism that actually worked. |
| **Hand-written scalar ODE rope prototypes & raw `atan2` inside differentiated constraints** | `SollabRope.mo` (`90fc28d`) | Scalar vertical-only ODEs lacked `PlanarMechanics` frame connectors (couldn't compose with moving wedges/inclines), used modulo-$2\pi$ `wrapAngle` vulnerable to branch jumps near lift-off, and exposed a silent **OpenModelica `1.28-dev` Old Backend compiler bug** ([OpenModelica#18553](https://github.com/OpenModelica/OpenModelica/issues/18553)) where `der(atan2(y, x))` evaluates to `0` when `x` crosses `0`. | Never differentiate raw `atan2`; use connector-based acausal `Frame_a` ports plus a continuous lifted angle state (`der(wrap)`) paired with an independent geometric `(cos, sin)` guard. |
| **Authoring via JSON intermediate specs or custom Modelica code generators** | `track-a/specs/`, `native-model-edit-discovery` | Adding a JSON schema + translator doubled maintenance without preventing Modelica physics mistakes (sign conventions, `StateSelect`, initialization balance). Direct `.mo` authoring via `createClass` + `setSourceCode` (backed by concise cookbook rules) was both shorter and more expressive. | For LLMs, Modelica itself is already a clean declarative language; a concise cookbook beats a closed JSON DSL. |

---

## 4. Current Architecture & Implementation (`Sollab v0.1.0`)

### 4.1 Codebase Footprint & Dependency Hygiene

Sollab depends **only** on two BSD-3-Clause open-source libraries — **`Modelica 4.1.0`** (`4.1.0+maint.om`) and **`PlanarMechanics 1.7.0`** (`8cfd91913caf663ee4b7918790165a266f477f95`, DLR / Dirk Zimmer) — declared cleanly via standard `uses(...)` in `Sollab/package.mo`. No commercial libraries, external C/Fortran binaries, or OS-specific calls exist anywhere in `Sollab/`.

| Subpackage | Files | Total Size | Purpose |
|---|---:|---:|---|
| `Sollab/package.mo` | 1 | `0.7 KB` | Package root, `version = "0.1.0"`, pinned `uses(Modelica 4.1.0, PlanarMechanics 1.7.0)` |
| `Sollab.Geometry` | 5 | `8.9 KB` | `signedTangent`, `wrapSweep`, `placeTangentNode`, `framePoint` (pure Modelica geometric functions) |
| `Sollab.Ropes` | 2 | `22.7 KB` | `PlanarRope` (452 LOC) — massless, taut, ideal, explicitly routed acausal planar rope |
| `Sollab.Visualizers` | 8 | `15.8 KB` | Zero-load native 3D primitives: `BoxView`, `SpringView`, `DiskView`, `SheaveView`, `ArcWrapView`, `RodView`, `WeightView` |
| `Sollab.Examples` | 11 | `69.9 KB` | 10 qualified end-to-end physics models covering M1 ropes/wedges/inclines and M2A rolling/falling-rods/impact |
| **Total (`Sollab/`)** | **27 `.mo` files** | **118.0 KB** | **100% pure standard Modelica (desktop `1.27.1`, desktop `1.28-dev`, and browser WASM `1.28`)** |

### 4.2 `Sollab.Ropes.PlanarRope` — Acausal Connector Design & Reused `mech_sb` Mathematics

`Sollab.Ropes.PlanarRope` (`Sollab/Ropes/PlanarRope.mo`) is the centerpiece reusable physical component. It demonstrates how verified mathematical formulations from `mech_sb` (reused with owner approval and explicit attribution from `mech_sb` commit `6a677d8`: `local_geometry.py`, `_planar_string_producer.py`, `planar_string_routes.py`) translate cleanly into acausal Modelica:

- **Standard connectors only:** Exposes `PlanarMechanics.Interfaces.Frame_a frame_start`, `frame_end`, and `frame_pulley[nPulleys]` — zero custom connectors. It plugs directly into any `PlanarMechanics` body, moving wedge, eccentric rotating carrier, prismatic rail, or fixed anchor.
- **Exact algebraic tangent kernel (`signedTangent`):** Computes each straight span's unit tangent `u[i, 1:2]` and length `L_seg[i]` from pairwise center displacements and signed radii `(R_a, s_a)`, `(R_b, s_b)` with zero hand-derived trig.
- **Continuous angle lift (immune to OMC `#18553`):** Instead of differentiating `atan2(sin_wrap, cos_wrap)`, each pulley's wrap angle `wrap[k]` is a continuous lifted state (`stateSelect = StateSelect.always`) evolved by the exact unit-circle differential identity `der(wrap[k]) = (cos_wrap[k]*der(sin_wrap[k]) - sin_wrap[k]*der(cos_wrap[k])) / (cos_wrap[k]^2 + sin_wrap[k]^2)`, initialized once at `t = 0` via `wrapSweep` and continuously cross-checked against geometric `(cos_wrap, sin_wrap)` via `phaseResidual[k]`.
- **Exact virtual-work force balance:** Applies scalar uniform tension `T` along outgoing/incoming tangents at every connected frame with zero reaction torque (`t = 0`) on frictionless pulley hubs, guaranteeing zero net virtual work (`totalPower == 0`) to machine precision — including on eccentric rotating carriers (`EccentricCarrierRope`) and translating/accelerating wedges (`WedgeMultiPulleySprings`).
- **Dual initialization modes without redundant equations:**
  - Default `useInitialLength = true`: declares `parameter SI.Length L0(fixed = false);` and imposes `L_total = L0;` in `equation` so OMC automatically infers `L0` from the `t = 0` pose — preserving warm `-override`/`resimulate` geometry sweeps without singular init matrices.
  - Explicit `useInitialLength = false`: imposes `L_total = L_fixed;` and solves for one free dependent initial coordinate.
- **Fail-closed geometric & physical admissibility:**
  - Enforces positive tension (`T > 0`), minimum straight leg length (`L_seg >= minLegLength`), wrap domain `wrap in (minWrap, 2*pi - minWrap)` (catching both lift-off and full-wrap), same-plane pulley disk separation (`d_jk > R_j + R_k - clearanceTol`, with explicit `pulleyPlane` opt-out for coaxial/offset planes), and nonincident span-to-pulley clearance (with narrow `startMountPulley`/`endMountPulley` hub exemptions).
  - **Dual-runtime safety latch:** Because OpenModelica `1.27.1` can suppress `assert(false)` placed *only* inside a `when` block during event-search retries (`Found event, previous asserts are ignored`), `PlanarRope` latches `discrete Boolean` flags inside `when` and asserts outside `when` — guaranteeing fail-closed aborts on both `1.27.1` and `1.28-dev` (with an explicit `stopAtDomainBoundary = true` opt-in for controlled `terminate()`).

### 4.3 Parameter-Coupled Geometric Authoring & Zero-Load Visualizers

Early models suffered from hand-written `cos(theta)` / `sin(theta)` errors and visual gaps (blocks floating on ramps, springs misrouted to eccentric rope eyes, or ramp rods overlapping pulleys when `R1` was swept). Sollab resolved this with two minimal geometric helpers and seven zero-load visualizers:

- **`Sollab.Geometry.framePoint(x, y, phi, {u, v, z})`** and **`placeTangentNode(pFrom, RFrom, sFrom, RNext, sNext, dir, length)`:** Combined with native `PlanarMechanics` frame trees (`Fixed(phi = theta)` → `Prismatic(r = {1, 0})` → `FixedTranslation`), authors declare contact datums and local attachment ports once. Sweeping incline angle `theta`, pulley radii `R1..R4`, or clearances dynamically re-seats every ramp, block, spring, bracket, and tangent span with zero manual trig (verified in `InclineFourPulleySpring` to `1.11e-16` tangent error across a 7-parameter warm sweep).
- **Zero-load visualizers (`BoxView`, `SpringView`, `DiskView`, `SheaveView`, `ArcWrapView`, `RodView`, `WeightView`):** Driven directly by world/local pose scalars `(x, y, phi)` or endpoints `(A[3], B[3])` with **no `outer PlanarWorld` requirement** and **zero physical wrench**, so toggling `if animate;` is mathematically guaranteed not to alter physics (`anim_diff <= 1e-13`, verified by qualification predicates).
  - `SpringView` maps `coilRadius -> width`, `wireRadius -> height`, `widthDirection = {0, 0, 1}` — matching both OpenModelica `1.27.1` OSG and `1.28-dev` / browser `OMEdit-qt` Qt Quick 3D helical spring generators.
  - `DiskView` renders cylinders at exact physical outer radius with a contrasting radial spoke (capped at `0.50 * R` so the far corner stays strictly inside the rim down to `R = 0.02 m`, because Qt Quick 3D ignores cylinder `extra` spin stripes).

### 4.4 Milestone 2 Phase 2A Mechanics Patterns

Three distinct JEE mechanics archetypes were implemented and qualified in `Sollab.Examples`:

1. **Rolling & slip-to-roll on a moving finite plank (`CylinderOnMovingPlank`, M01/M04):** Composes native MSL `Trans.Mass` (cylinder & plank) + `Rot.Inertia` + **`Rot.IdealGearR2T(ratio = +1/R, useSupportT = true)`** + **`Trans.SupportFriction(useSupport = true, useHeatPort = true)`** + `Heat.HeatCapacitor`. Crucially, `IdealGearR2T` acts purely as a kinematic/power map (`v_contact = v_cyl + R*omega`, `tau = R*f`) — it **never** imposes no-slip during slipping; pure rolling emerges natively when `SupportFriction` locks (`mode == 0`). Finite plank exit is enforced via `terminate()` / fail-closed latch on geometric contact coordinate `x_cyl - x_plank in [0, plankLength]`, and signed public `frictionForce = -contact.f` matches `m_cyl * a_cyl` in both directions.
2. **Falling uniform rods — pivoted vs. freely sliding base (`FallingRodBaseComparison`, M08):** Pure `PlanarMechanics` composition (`Fixed`, `Revolute`, `Prismatic`, `FixedTranslation`, `Body`) with **zero hand-written equations of motion**. Demonstrates the classic analytical result that the sliding-base rod hits the floor significantly faster (`theta_slide = 89.94°` vs `theta_piv = 57.25°` at `t = 0.5904 s`), its COM drops strictly vertically (`x_slideCom` invariant to `1.4e-8 m`), and the pivoted base horizontal reaction `H_piv` reverses sign mid-fall (`+5.52 N -> -2.68 N`).
3. **Elastic impact followed by slip-to-roll (`ElasticImpactSlipToRoll`, M07):** Exposes an important OpenModelica hybrid boundary. Because MSL `SupportFriction` stays stuck if `reinit()` jumps `v_relfric` out of `Stuck` mode without an external drive exceeding `f0_max`, `ElasticImpactSlipToRoll` uses `IdealGearR2T` + an explicit 3-mode `slipDir in {-1, 0, +1}` updated in `when ... elsewhen` for unforced horizontal disks, with `reinit()` applying line-of-centers restitution `e in (0, 1]` at collision while preserving angular velocities across the frictionless impact. Enforces strict single-separating-impact domain guards (`e > 0`, `impactCount <= 1`, `not nonSeparatingImpact`, `gap >= -1e-5`), refusing both `e = 0` sustained contact and `e = 0.1` secondary recontact.

---

## 5. Scientific Verification & Dual-Runtime Qualification Evidence

Sollab treats compilation and `LOG_SUCCESS` as **necessary but never sufficient**. Both qualification suites (`tests/m1_planar_rope/qualify_m1.py` and `tests/m2_jee_mechanics/qualify_m2.py`) include fail-closed self-tests (`--self-test`) verifying that the harness itself rejects synthetic `NaN`/`Inf`, truncated trajectories, duplicate-timestamp padding, non-monotonic time grids, build errors masquerading as refusals, corrupted reactions, and wrong-sign friction.

### 5.1 Milestone 1 Suite (`tests/m1_planar_rope/` — 29/29 PASS on Both Runtimes + 12/12 Self-Tests)

| Category | Checks | Verified Results (`1.27.1` & `1.28.0-dev.2213`, 0 warnings) |
|---|---|---|
| **Geometry primitives** | `Q01`, `Q27` | `signedTangent`, `wrapSweep`, `placeTangentNode`, `framePoint` round-trips `<= 4.44e-16`; invalid `(R=1, s=0)` refused |
| **`mech_sb` exact analytical & snapshot oracles** | `Q02–Q11`, `Q24` | Direct tether (`1.07e-14`), Atwood transverse bias (`3.55e-15`), external/internal unequal-radius common tangents (`1.4e-14..2.8e-14`), eccentric rotating carrier (`3.55e-15`), translating wedge + separation refusal (`8.88e-16`), 2 ropes on 1 hub (exact), 2 grooves 1 carrier + Galilean boost (`8.88e-16`), 4-pulley self-anchor (`ThreeMovablePulley`, `7.11e-15`), redirected movable pulley + spring (`5 s err <= 1.8e-7`), 2-rope compound Atwood (`7.11e-15`) |
| **Independent polar-RK4 transient oracles** | `Q12`, `Q13` | 129 samples over `0.125 s`: `max |dq| <= 1.24e-11`, `|dT| <= 4.47e-11` (both primary & mounted) |
| **Long-horizon drift & independent geometric length** | `Q14`, `Q15` | `TwoPulleyOblique` `100 s` (`2,002` rows): `|dE| <= 2.20e-6 J`, independent pure-Python polar-circle length drift `<= 1.08e-7 m`, `phaseRes <= 1.97e-7`; `SixPulleyOblique`: `|dE|/E <= 5.66e-8`, `1.90 s` 0 warns (vs legacy scalar `9.71 s` 39 warn lines) |
| **Fail-closed domain boundaries & geometric admissibility** | `Q16–Q21`, `Q25`, `Q26` | Lift-off across `tol = 1e-4, 1e-8, 1e-10` (`1.0856–1.0863 s`), upper `2*pi` wrap (`1.8672 s`), grazing dip (`0.31868 s` exact), dynamic slackness (`y = 0.500000`), degenerate leg (`L1 = 0.05000`), fixed-length infeasible refusal, same-plane overlapping disk refusal + `pulleyPlane` exemption, nonincident span-pulley obstruction refusal + narrow hub exemption |
| **Warm sweeps, `BoxView`/`SpringView` seating & `animate` invariance** | `Q22`, `Q28`, `Q29` | `InclineFourPulleySpring` (`12/12` changeable params, `sha_same = True`, `anim_diff <= 2.1e-14`, `dir <= 6.7e-16`, `seat <= 1.9e-16 m`, `sp <= 1.1e-15 m`, `G1` & footprint refused); `WedgeMultiPulleySprings` (`2 s`, `|dE| <= 2.10e-6 J`, `seat_gap <= 9.7e-16 m`, `spring_err <= 1.3e-15 m`) |

### 5.2 Milestone 2 Phase 2A Suite (`tests/m2_jee_mechanics/` — 7/7 PASS on Both Runtimes + 7/7 Self-Tests)

| ID | Archetype / Check | Verified Results (`1.27.1` & `1.28.0-dev.2213`, 0 warnings) |
|---|---|---|
| **M2-01 / 02 / 03** | `CylinderOnMovingPlank` nominal, 4 warm `-override` sweeps (incl. reversed slip, `V=10/L=40`, solid sphere `k=0.4`, tiny `R=0.02` rim containment), edge & `startOffset` refusals | `t_exit = 2.74220 s`, `traj <= 2.2e-13`, signed `f = ±3.924 N` exact (`0.0`), `heat = 2.2500 J`, `dP <= 1.8e-15`, `dE <= 4.0e-9 J`, `10/10` changeable (`sha_same = True`), `anim = 0.0`, `seat = 0.0`, refusals PASS |
| **M2-04 / 05** | `FallingRodBaseComparison` nominal + warm sweep (`theta0=0.55, L=2.6, m=3.5`) against exact analytical `H_piv`, `N_piv`, `N_slide(theta)`, vertical COM invariant + refusals | `t_hit = 0.5904 s` (`0.6102 s` sweep), `H_piv` reversal verified, `H <= 8.3e-9`, `N_piv <= 5.6e-9`, `N_slide <= 5.2e-8`, `xCOM <= 1.4e-8 m`, `5/5` changeable (`sha_same = True`), `anim = 0.0`, refusals PASS |
| **M2-06 / 07** | `ElasticImpactSlipToRoll` direct event-side impulse invariants (`p`, restitution, spin conservation), 6 warm sweeps (incl. `e=0.5`, sphere, unequal masses, zero-slip post-impact) + F1 refusals (`e=0`, `e=0.1`) | `t_imp = 0.40000 s`, pre/post event pair exact (`0`), `t_roll = 0.90968 s`, `v = (1, 2)`, `heat = (3, 3) J`, `dL <= 9.5e-14`, `11/11` changeable (`sha_same = True`), `e=0` init refusal & `e=0.1` second-impact refusal PASS |

---

## 6. Native OpenModelica Capabilities & LLM Authorability

One of Sollab's central research questions was: **how authorable is native Modelica by an LLM without inventing a custom domain language?**

### Empirical Findings on LLM Authorability

1. **Direct `.mo` source authoring (2 MCP calls) is the sweet spot:** Using OMEdit's native MCP server (`createClass` + `setSourceCode`), an LLM can author a complete 100–250 line physically coupled, 3D-animated Modelica system in two calls, then immediately call `checkModel` (getting exact equation/variable balance diagnostics) and `simulate`.
2. **Native introspection replaces hand-maintained registries:** `getClassNames`, `listConnectors`, `listComponentParameters`, and `getSourceCode` let an agent discover exact connector names and parameters from `MSL 4.1.0`, `PlanarMechanics 1.7.0`, and `Sollab` at runtime — eliminating the need for a manually maintained component metadata database.
3. **Fast, camera-preserving parameter exploration (`~240–300 ms`):** When an author exposes scalar top-level `parameter`s without `Evaluate = true` and binds both physics and visual dimensions to them, MCP `resimulate(className, variables={...})` (or editing spinboxes in OMEdit's Variables Browser) re-runs the compiled binary without recompiling and updates the open 3D animation window in place while preserving camera angle. *(Limitation: MCP `resimulate` overrides model variables only, not `StopTime`.)*
4. **A compact cookbook removes ~90% of recurring LLM Modelica mistakes:** Nearly all LLM authoring errors we encountered clustered into ~15 concrete idioms documented in [`docs/AUTHORING-COOKBOOK.md`](AUTHORING-COOKBOOK.md) (e.g., `PlanarWorld.constantGravity` instead of `g`; terminating open `FixedTranslation` trees with `Body(m=0, I=0)` to satisfy `PartialTwoFrames`; `PlanarMechanics.Parts.Spring` is Cartesian, not radial; `StateSelect.always` on driven cranks / lifted wraps; `Evaluate = true` on structural branches; no `der(atan2)`). Once documented in a ~100-line cookbook, LLM authoring reliability jumped dramatically.
5. **Standard Modelica portability:** Every authored model is an ordinary `.mo` file that opens and runs in desktop OMEdit, headless `omc`, CI Docker, or browser `OMEdit-qt` with zero Sollab runtime daemon.

---

## 7. Browser OpenModelica (WebAssembly) Discoveries & Limitations

An independent browser investigation ([`docs/WASM-BROWSER-COMPATIBILITY.md`](WASM-BROWSER-COMPATIBILITY.md), branch `research/wasm-browser-compat`) tested the unchanged `Sollab` library (`4506c34`) on official OpenModelica WebAssembly (`https://playground.openmodelica.org/`).

### 7.1 Headline Discoveries

- **10/10 unchanged `Sollab.Examples` PASS in `playground.openmodelica.org/1.28/` (`v1.28.0-dev.2223+g5793e15599.rust`):**
  - Compiled via `wasm-jit` with **0 warnings** in **`0.066 s – 1.93 s`** total (3×–10× faster than desktop GCC!).
  - Numerical parity with desktop `1.28-dev` / `1.27.1` held to `1e-9 .. 1e-16` across all 10 models, warm `-override` / `resimulate` (`240 ms` warm on `CylinderOnMovingPlank`), `terminate()` exits, `SupportFriction` stick-slip, `when`/`reinit` impacts, and fail-closed refusals.
- **Exact dependency parity & one-step ZIP import:** `Modelica 4.1.0+maint.om` auto-installs; `installPackage(PlanarMechanics, "1.7.0")` pulls the exact desktop commit `8cfd9191`. Opening `Sollab.zip` directly via `OMEdit-qt` → `File → Open Model/Library File(s)` extracts `/uploads/Sollab/Sollab/package.mo` and automatically loads `PlanarMechanics 1.7.0` via `uses(...)`.
- **Full Qt Quick 3D WebGL animations in browser `OMEdit-qt`:** Verified visually on `InclineFourPulleySpring`, `CylinderOnMovingPlank`, `FallingRodBaseComparison`, and `ElasticImpactSlipToRoll`. Every Sollab visualizer — including true 3D helical `SpringView` coils — rendered identically to desktop `1.28-dev` with interactive playback, camera presets, and scrubbing on `_res.arrow`.
- **Self-hostable archival preservation verified & executed:** The official `OpenModelicaCompiler-web-1.28.zip` (`91.3 MB`, 261 entries) contains **zero** hardcoded `playground.openmodelica.org` URLs and ships with its own official `coi_server.py` and Apache/HTTPS COOP/COEP guide. All four actual archives (`OpenModelicaCompiler-web-1.28.zip`, `OpenModelica-MSL-4.1.0+maint.om-8df0769a.zip`, `PlanarMechanics-1.7.0-8cfd9191.zip`, and `Sollab-0.1.0-4506c34.zip`) are physically preserved locally with verified SHA-256 checksums (`Section 3.1` of `WASM-BROWSER-COMPATIBILITY.md`).

### 7.2 Browser Scalability Benchmarks (Larger Composable Systems, `1.28/` `omc-terminal` with `-d=visxml`)

| System | `animate` | Equations (Trivial) | `_visual.xml` | Backend | **SimCode** | Simulation | **Total Time** |
|---|---|---:|---:|---:|---:|---:|---:|
| `Chain2` → `Chain40` (serially coupled links + `DiskView`) | `true` | `1,286` → **`11,318`** | — | `0.13` → `1.48 s` | `0.04` → `2.05 s` | `0.06` → **`0.14 s`** | `0.32` → **`4.22 s`** |
| `1× InclineFourPulleySpring` | `true` | `3,647` (`2,952`) | `106.5 KB` (`77` shapes) | `0.59 s` | `0.30 s` | `0.048 s` | **`1.15 s`** |
| `2× MultiInclineLab2` | `true` | `7,294` (`5,904`) | `~220 KB` (`154` shapes) | `1.28 s` | `1.27 s` | `0.120 s` | **`3.10 s`** |
| `4× MultiInclineLab4` | `true` | **`14,588`** (`11,808`) | `443.2 KB` (`308` shapes) | `2.75 s` | **`6.27 s`** | **`0.232 s`** | **`10.21 s`** |
| `4× MultiInclineLab4` | **`false`** | **`1,760`** (`980`) | — | `0.98 s` | **`0.14 s`** | `0.106 s` | **`1.53 s`** |
| `TenPulleySerpentine` (`nPulleys=10`, 5 movable masses) | `true` | `8,433` (`6,802`) | `250.4 KB` | `1.43 s` | `2.05 s` | `0.117 s` | **`4.06 s`** |
| `TenPulleySerpentine` (`nPulleys=10`, 5 movable masses) | **`false`** | `1,781` (`1,074`) | `34.1 KB` | `0.87 s` | `0.10 s` | `0.095 s` | **`1.25 s`** |

**Critical scaling discovery:** WASM runtime integration stays sub-second (`48–232 ms`) even at `14,588` equations, while `SimCode` scales super-linearly (`~O(N^2)`) above ~10k equations — and **88% of equations (`14,588 -> 1,760`) and 45× of `SimCode` time (`6.27 s -> 0.14 s`) come from 3D visualizer shapes**, not physics.

### 7.3 Browser Limitations & Built-in LLM Assistant / WebMCP Audit

- **Live upstream regression on `/latest/` (`v2.0.0-dev.12`, 2026-12-02):** Global WASM-JIT `LinkError` (`Import #0 "env" "rt_host_lin_solve": function import requires a callable`) breaks all models including `BouncingBall` and `ChuaCircuit`. Highlights the necessity of pinning/archiving known-working WASM bundles rather than tracking moving upstream `/latest/` URLs.
- **Renderer asymmetry (`OMEdit-qt` vs. `Simulator`):** Standalone web `Simulator` (`anim/animation.js`) renders `spring`/`pipe`/`pipecylinder`/`gearwheel` as solid cylinders; full helical `SpringView` fidelity requires `OMEdit-qt`.
- **Android & tablet usability** *(Chromium viewport/CSS/memory audit; physical Android/iOS hardware untested)*: Landscape large tablets (`1366×1024`) can run `OMEdit-qt` (best with stylus/keyboard and Assistant collapsed); portrait tablets (`820×1180`) are cramped (`415 px` left for OMEdit when the `400 px` Assistant is open because the `@media (max-width: 760px)` overlay breakpoint does not trigger at `820 px`); phones (`412×915`) are impractical for Qt6 `OMEdit-qt` (`158.5 MB` uncompressed WASM across `OMEdit-qt.wasm` `77.8 MB` + `OpenModelicaCompiler_bg.wasm` `80.7 MB`) and better served by responsive `Simulator` (`@media (max-width: 820px)` + `OrbitControls` touch).
- **Built-in LLM Assistant (`assistant.js`, 1,123 lines) & WebMCP (`navigator.modelContext`):**
  - Supports **OpenAI-compatible** (Ollama, llama.cpp, LM Studio, vLLM) and **Anthropic** (`anthropic-dangerous-direct-browser-access: true`), SSE streaming, reasoning `<think>` folding, `MAX_STEPS = 30`, `MAX_TOOL_TEXT = 60,000` chars, `38` tools in Assistant with vision (`classDiagram`, `iconDiagram`, `showPlot`), and `35` text-only tools in WebMCP (origin-trial gated in default Chromium).
  - Every `Sollab` `.mo` file (`3.4–22.2 KB`) fits well under `60,000` chars, **but** `getSimulationResultVariables` truncates on large animated models (`InclineFourPulleySpring` `3,647` vars `~250 KB`, mitigated by reading names from `getSourceCode` or toggling `animate = false` → `440` vars). Even with `admin: true`, **0 file/library/reset/3D-animation tools** are exposed — loading `Sollab.zip`, installing `PlanarMechanics 1.7.0`, saving `.mo` files, and clicking `Simulate with Animation` remain user GUI actions.

---

## 8. What Remains Difficult (Honest Technical Boundaries of Sollab's Approach)

For the `mech_sb` team, the most useful part of Sollab's evidence may be an unvarnished account of **what Modelica + OpenModelica still makes genuinely hard**:

1. **Unilateral contact, multi-body collisions, impact-to-sustained-contact, and hybrid mode switching:**
   - Standard Modelica excels at smooth DAEs and simple bilateral/stick-slip events (`SupportFriction`). It has **no** built-in general rigid-body unilateral contact/LCP/impact solver.
   - As `ElasticImpactSlipToRoll` demonstrated, MSL `SupportFriction` breaks across `reinit()` state jumps out of `Stuck` mode, forcing a bounded problem-specific 3-mode `slipDir` model valid **only** for unforced horizontal disks undergoing at most one separating impact (`e > 0`). Zero-restitution (`e = 0`) impact-to-sustained-contact handoff, multi-contact cascades, and arbitrary tipping/rebound/chattering remain fundamentally outside standard MSL/PlanarMechanics out-of-the-box.
2. **Numerical tolerances vs. exact symbolic/rational proof certificates:**
   - OpenModelica compiles models to floating-point DAE/ODE executables (`DASSL`/`IDA`). Even when residuals are `1e-12..1e-16`, every run is a numerical verification over a specific parameter point and horizon — not an exact symbolic/rational proof of algebraic branch rank, domain feasibility, or exact zero residual across parameter space.
3. **Compiler & upstream toolchain dependency risk:**
   - Relying on OpenModelica gives enormous leverage, *but* makes you vulnerable to upstream compiler subtleties: the Old Backend `der(atan2)` bug (`#18553`), Pantelides dynamic state selection (`$STATESET`) failures when `StateSelect` annotations are omitted on coupled loops or 10-pulley ropes, `1.27.1`'s suppression of `assert(false)` inside `when`, and nightly regressions like `/latest/`'s `rt_host_lin_solve` WASM `LinkError`. Mitigating these requires dual-runtime qualification and archival pinning.
4. **Explicitly authored topology & admissibility (no automatic spatial routing or collision engine):**
   - `PlanarRope` requires the author to declare the ordered pulley route `frame_pulley[1..n]` and wrap senses `s[1..n]`. It verifies same-plane clearance and refuses violations fail-closed, but it does **not** perform automatic route discovery, dynamic wrap-around of new obstacles, or slack-to-taut whip re-engagement.
5. **Visualizer-driven `SimCode` compile scaling (`O(N^2)` above ~10k equations):**
   - Native Modelica visualizers emit equations into the same DAE system as physics. At `300+` shapes (`14.6k` eqs), `SimCode` takes `6.3 s` in WASM (vs `0.14 s` with `animate = false`). Very large animated scenes (hundreds of visual primitives) face compile-time friction unless `animate` is toggled or visualizers are kept lean.
6. **Fragmented 3D rendering & GUI handoff across OpenModelica clients:**
   - Desktop `1.27.1` (OSG), desktop `1.28-dev` / browser `OMEdit-qt` (Qt Quick 3D), and web `Simulator` (Three.js `anim/animation.js`) do not share identical shape rendering (e.g., `SpringView` helix vs cylinder, Qt Quick 3D ignoring cylinder `extra` spin stripes). Furthermore, OMEdit MCP still lacks a `simulateWithAnimation` tool and browser MCP lacks file load/save tools.
7. **Mobile phone usability:**
   - Full browser `OMEdit-qt` (`158.5 MB` uncompressed WASM, dense Qt6 desktop docks) is practical on desktops and large landscape tablets, not smartphones.

---

## 9. Comparative Lens: Sollab and `mech_sb`

The table below compares the two projects objectively based on inspection of both repositories (`sollab` `eed1d89` and `mech_sb` `master` as of 2026-12-02) — without assuming convergence, replacement, or a fixed future division of labor.

| Dimension | `Sollab` (Modelica + OpenModelica + `PlanarMechanics`) | `mech_sb` (`Physics Sandbox`: Python + SymPy + Custom Web Replay) |
|---|---|---|
| **Core Architecture** | Thin standard Modelica library (`27` `.mo` files, `118 KB`) extending `MSL 4.1.0` + `PlanarMechanics 1.7.0` on external `OMC` / `OMEdit` toolchain | Self-contained Python + SymPy symbolic mechanics engine (`~170` modules, `~10.3 MB` Python + `2.3 MB` JS), custom RK4/event integrators, immutable JSON snapshots, custom local webapp |
| **Mathematical Exactness & Epistemic Rigor** | Floating-point DAE integration (`DASSL`/`IDA`) validated against independent analytical/RK4 Python oracles (`1e-8..1e-16`), fail-closed `assert` / `terminate` guards | Exact symbolic / dyadic rational equations (`SymPy`), sealed bound certificates with exact zero-residual checks, explicit branch/domain predicates, lossless binary64 snapshot validation (`~9,162` tests) |
| **Composability & Breadth of Physics** | High out-of-the-box breadth via acausal connectors: planar/3D multibody, closed 4-bar/crank-slider loops, springs, dampers, stick-slip, thermal calorimeters, DC motors (`RotationalEMF`), routed ropes (`PlanarRope`) | Deep, rigorously certified coverage of targeted planar/spatial mechanics domains (constrained dynamics, planar contact/rolling, impact, impact-to-sustained-contact handoff, massive-pulley incline, stop-stick-reverse), each carefully bounded and admitted |
| **Unilateral Contact, Impact & Hybrid Transitions** | **Weak point** beyond simple stick-slip (`SupportFriction`) or narrow single-impact `reinit` prototypes; no general impact-to-sustained-contact or multi-contact solver | **Major strength:** explicit impact laws (`smooth`, `tangential_arrest`, `sliding_±`), exact impulse-cone selection, impact-to-sustained-contact (`ICA29`), stop/stick/reverse successor handoffs (`MIS35`), explicit incoming/outgoing event-side records |
| **Engineering Maintenance Cost** | Very low codebase size (`118 KB` Modelica + two focused qualification scripts), *traded for* external dependency on OpenModelica compiler/UI behavior | Full vertical ownership & determinism (only `sympy` runtime dependency), *traded for* substantial code volume and per-archetype solver + animation adapter + web page engineering |
| **Authoring & LLM Leverage** | Fast 2-call `.mo` authoring via OMEdit MCP (desktop & browser Assistant) + cookbook; warm `~240–300 ms` `resimulate` sweeps with live 3D geometry updates | Explicit Python API / relational scene graph / authoring compiler with strict structured refusal codes; every new physical feature or display view requires curated schema/adapter/page engineering |
| **Visualization & Interactivity** | Native 3D Qt Quick 3D (`OMEdit` desktop & browser WASM) automatically generated from `-d=visxml` for any composed model; live Variables Browser + `resimulate`; limited per-event-side UI inspection | Dedicated per-archetype 2D web replay pages with exact uninterpolated stored samples, explicit Incoming/After-impulse/Contact-entry event jump controls, strict snapshot integrity checks; no general 3D scene editor or live re-solver in browser |
| **Browser Deployment** | Runs entire compiler + solver + 3D IDE client-side in browser via official `OpenModelicaCompiler-web-1.28.zip` (`91 MB` static archive, `0.07–1.9 s` sim); desktop & landscape-tablet class | Lightweight Python local webapp (`http://127.0.0.1:8000`) serving immutable precomputed JSON snapshots to pure JS players (zero heavy WASM download, instant replay, no client-side solver) |

### Opportunities & Open Questions Revealed by Comparing Both Projects

Rather than prescribing a single architecture, our evidence highlights several concrete opportunities the `mech_sb` team may find valuable to weigh:

1. **Cross-Project Scientific Oracles (Already Proven Valuable):** Reusing `mech_sb`'s mathematical invariants and benchmark specifications (`6a677d8`) directly accelerated Sollab's `PlanarRope` and rolling qualification (`Q03–Q11`, `Q24–Q26`), while Sollab's independent DAE simulations offer a fast, independent numerical cross-check on coupled multibody systems (such as `InclineFourPulleySpring`, `WedgeMultiPulleySprings`, `FallingRodBaseComparison`, and `TenPulleySerpentine`).
2. **Where Exact Symbolic Proof Matters Most vs. Where Acausal Compilation Excels:** Sollab's struggles with `SupportFriction + reinit`, `e = 0` sustained-contact handoffs, and compiler-backend edge cases confirm *why* `mech_sb`'s explicit hybrid-event and exact-certificate machinery exists — those problems genuinely are hard and poorly served by black-box DAE tools. Conversely, for smooth acausal multibody composition, multi-domain coupling (springs + pulleys + linkages + motors + heat), rapid parameter sweeps, and automatic 3D visualization, native Modelica/OpenModelica delivers an order-of-magnitude reduction in custom code.
3. **Browser-Side Execution vs. Precomputed Replay:** Sollab's WASM investigation shows that **client-side browser compilation + simulation + 3D animation is no longer hypothetical** — official `wasm-jit` solves 3,600-equation mechanical systems in ~1 s and warm sweeps in 240 ms inside a static self-hostable bundle, while `mech_sb`'s lightweight precomputed snapshot player wins decisively on mobile/phone memory footprint, exact uninterpolated event-side inspection, and zero upstream compiler risk.
4. **LLM Authoring Ergonomics:** Sollab's experience strongly suggests that **concise domain-idiom cookbooks + native compiler balance diagnostics + fast interactive resimulation** are more effective for LLM physics authoring than elaborate JSON intermediate grammars — an insight that may inform how `mech_sb` approaches scene authoring and LLM workflows regardless of backend.
5. **Visualizer-Physics Decoupling:** Sollab's `14.6k`-equation scaling benchmark (`animate = true` vs `false`) demonstrates a universal lesson for any physics environment: embedding dense display-geometry equations inside the solver's symbolic pipeline creates severe compilation overhead (`45×` in `SimCode`), validating `mech_sb`'s strict architectural separation between native physics state generation and downstream display projection.

---

## 10. Source & Evidence Index

All evidence cited in this report is preserved in `https://github.com/physicsvigilante/sollab`:

- **Approved Vision & Governance:** [`docs/VISION.md`](VISION.md), [`docs/REUSE-AND-ATTRIBUTION.md`](REUSE-AND-ATTRIBUTION.md), [`LICENSE`](../LICENSE) (`BSD-3-Clause`)
- **Authoring Cookbook & Adopted Browser-Portability Guidelines:** [`docs/AUTHORING-COOKBOOK.md`](AUTHORING-COOKBOOK.md)
- **Browser WebAssembly Investigation & Offline Archive Manifest:** [`docs/WASM-BROWSER-COMPATIBILITY.md`](WASM-BROWSER-COMPATIBILITY.md) (branch `research/wasm-browser-compat`, commit `eed1d89`; physically preserved local offline bundle `archives/openmodelica-web-1.28-2026-12-01/` with `SHA256SUMS.txt` and `MANIFEST.md`)
- **Standard Modelica Package (`Sollab v0.1.0`):** [`Sollab/package.mo`](../Sollab/package.mo)
  - Core rope: [`Sollab/Ropes/PlanarRope.mo`](../Sollab/Ropes/PlanarRope.mo)
  - Geometry helpers: [`Sollab/Geometry/signedTangent.mo`](../Sollab/Geometry/signedTangent.mo), [`wrapSweep.mo`](../Sollab/Geometry/wrapSweep.mo), [`placeTangentNode.mo`](../Sollab/Geometry/placeTangentNode.mo), [`framePoint.mo`](../Sollab/Geometry/framePoint.mo)
  - Native visualizers: [`Sollab/Visualizers/`](../Sollab/Visualizers/package.mo) (`BoxView`, `SpringView`, `DiskView`, `SheaveView`, `ArcWrapView`, `RodView`, `WeightView`)
  - Representative examples: [`InclineFourPulleySpring.mo`](../Sollab/Examples/InclineFourPulleySpring.mo), [`WedgeMultiPulleySprings.mo`](../Sollab/Examples/WedgeMultiPulleySprings.mo), [`CylinderOnMovingPlank.mo`](../Sollab/Examples/CylinderOnMovingPlank.mo), [`FallingRodBaseComparison.mo`](../Sollab/Examples/FallingRodBaseComparison.mo), [`ElasticImpactSlipToRoll.mo`](../Sollab/Examples/ElasticImpactSlipToRoll.mo)
- **Dual-Runtime Qualification Suites (`1.27.1` + `1.28-dev`):**
  - Milestone 1 (`29/29` + `12/12` self-tests): [`tests/m1_planar_rope/README.md`](../tests/m1_planar_rope/README.md), [`qualify_m1.py`](../tests/m1_planar_rope/qualify_m1.py)
  - Milestone 2 Phase 2A (`7/7` + `7/7` self-tests): [`tests/m2_jee_mechanics/README.md`](../tests/m2_jee_mechanics/README.md), [`qualify_m2.py`](../tests/m2_jee_mechanics/qualify_m2.py)
- **Historical & Superseded Exploration Records:**
  - Headless MSL & visual-XML probes: [`experiments/03-cylinder-plank/FINDINGS.md`](../experiments/03-cylinder-plank/FINDINGS.md), [`experiments/04-native-visual-xml/FINDINGS.md`](../experiments/04-native-visual-xml/FINDINGS.md), [`experiments/05-native-visual-primitives/FINDINGS.md`](../experiments/05-native-visual-primitives/FINDINGS.md)
  - Desktop OMEdit, MCP, OPC UA, FMU, and Track A records: [`experiments/planarmechanics-omedit/physics-lab/PHYSICS-LAB.md`](../experiments/planarmechanics-omedit/physics-lab/PHYSICS-LAB.md), [`track-a/TRACK-A.md`](../experiments/planarmechanics-omedit/track-a/TRACK-A.md)
  - Archived exploratory remote branches: `lab/06-rerun-viewer-probe`, `lab/07-jsxgraph-probe`, `lab/08-native-web-viewer-probe`, `lab/jsxgraph-omc-workbench`, `lab/wedge-spring-pulley-rerun`, `lab/09-native-multipulley` through `lab/15-runtime-cache`, `lab/native-model-edit-discovery`
- **Upstream Compiler Issue Filed:** [OpenModelica#18553](https://github.com/OpenModelica/OpenModelica/issues/18553) (`der(atan2(y, x))` zero-derivative bug in Old Backend `Differentiate.mo:2111-2121`)
