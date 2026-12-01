# Sollab Authoring Cookbook (Modelica + PlanarMechanics + OMEdit)

Concise reference for LLM agents and human authors composing physics models in Sollab with minimal round trips.

---

## 1. Default Authoring & Animation Loop (Active Desktop: OMEdit 1.28-dev)

1. **Author directly as plain `.mo` source (2 MCP calls on `http://127.0.0.1:3001/mcp`):**
   - `createClass(className="<Model>")` → `setSourceCode(className="<Model>", code=...)`.
   - Save the `.mo` file to disk for reproducibility. Omit `Placement`/`Line` diagram annotations unless a 2D schematic is specifically requested.
   - Use `getModelInstance` / `getClassNames` / `listComponentParameters` for unfamiliar library classes instead of guessing parameter names.
2. **Validate & check:** Call `checkModel` and `simulate`; inspect `_res.mat` (via `getSimulationResultPath`) for energy, momentum, constraint, and admissibility checks.
3. **Animate manually in OMEdit:** Leave `<Model>` active. Click **Modeling** → double-click the specific `model` (not a `package` tab!) → **Simulation → Simulate with Animation**. Control camera, zoom, and playback manually.
4. **Fast parameter sweeps (~0.3 s, zero recompilation, camera preserved):**
   - Expose top-level scalar `parameter`s **without** `Evaluate = true` or structural array dependencies, and bind both physics and visual dimensions to them.
   - Call MCP `resimulate(className="<Model>", variables={...})` or edit values in OMEdit's **Variables Browser → Re-simulate**.
   - **Changing duration (`StopTime`) without recompiling:** CLI executables accept `-stopTime=<val>` and `-stepSize=<val>` (note: `-override=stopTime=...` is ignored by OMC binaries). In OMEdit GUI, change Stop Time in **Simulation Setup**; MCP `resimulate` currently overrides model variables only.

---

## 2. Proven `PlanarMechanics 1.7.0` + MSL 4.1.0 Idioms & Gotchas

| Pattern / Pitfall | Rule to Follow |
|---|---|
| **`PlanarWorld` gravity** | `PlanarWorld.g` is a variable bound to `constantGravity`. Modify **`constantGravity = {0, -9.81}`**, never `g = ...`. |
| **Open rigid frames (`PartialTwoFrames`)** | `PlanarMechanics.Interfaces.PartialTwoFrames` asserts `cardinality(frame_b) > 0`. To draw rigid triangles/wedges/spokes without closing an overconstrained kinematic loop, build an open tree of `FixedTranslation` rods and terminate free `frame_b` ends with `PlanarMechanics.Parts.Body(m = 0, I = 0)`. |
| **Cartesian vs. radial springs** | `PlanarMechanics.Parts.Spring` applies **world-aligned Cartesian forces** (`c_x`, `c_y`) — exact for horizontal springs and fixed-angle guides, **NOT radial** on rotating links with nonzero rest length! For rotating radial springs (elastic pendulum, slider on rotating rod), compose `Revolute` + `Prismatic(useFlange = true)` + `Modelica.Mechanics.Translational.Components.Spring` (note: a single `Revolute`+`Prismatic` couples relative orientation; add a second `Revolute` at the far end if both bodies rotate independently). |
| **Rolling without slipping on a moving surface** | `PlanarMechanics.Joints.IdealRolling` and `DryFrictionBasedRolling` roll only on the fixed world x-axis (`y = R`). For rolling on a moving plank, compose `Prismatic(useFlange = true)` + `Revolute(useFlange = true)` + `Modelica.Mechanics.Rotational.Components.IdealGearR2T(ratio = -1 / R)` (leave the dependent revolute's `phi.fixed`/`w.fixed` unset). Always add **finite-surface exit** (`when {s <= 0, s >= L_plank} then terminate(...); end when;`) and **contact admissibility** checks (`N > 0`, `mu_s * N - |f| >= 0`). |
| **Closed planar loops (4-bar, crank-slider)** | Set `stateSelect = StateSelect.always` on the driven crank `Revolute` and supply consistent `phi.start` guesses on passive joints. |
| **MSL 4.1.0 electrical drive** | Use `Modelica.Electrical.Analog.Basic.RotationalEMF` (not `Basic.EMF`) connected to a `Revolute(useFlange = true)` flange. |
| **Auto-solving initial invariants (`L0`)** | Declare `parameter SI.Length L0(fixed = false);` and impose `L_total = L0;` in `equation` — **never** duplicate `L0 = L_total` in `initial equation` (causes a singular 2×2 init matrix), and never duplicate the geometry in a separate `computeLength(...)` function. Leave one dependent velocity `fixed = false` (and one position `fixed = false` when `L0` is prescribed explicitly). |
| **OpenModelica `der(atan2)` compiler bug** | In OMC `1.28.0-dev` Old Backend (`Differentiate.mo:2111-2121`, upstream [OpenModelica#18553](https://github.com/OpenModelica/OpenModelica/issues/18553)), `der(atan2(y, x))` silently evaluates to `0` whenever `x(t)` crosses `0` with `dx/dt != 0` and `y != 0`. Never put raw `atan2` inside a differentiated constraint; use a continuous angle lift (`der(theta) = (x*der(y) - y*der(x))/(x^2 + y^2)`) or explicit `annotation(derivative = ...)`. |
| **Structural branches & `Evaluate = true`** | Any `Boolean`/`Integer` parameter that changes which equations are active (or array sizes / route signs) must carry `annotation(Evaluate = true)` so Pantelides does not create a dynamic structural singularity. |
| **Fail-closed `when` assertions on OMC 1.27.1** | On OpenModelica `1.27.1`, `assert(false, ...)` placed *only* inside a `when` clause can be ignored during event-search retries (`Found event, previous asserts are ignored.`). Always latch a `discrete Boolean exited(start=false, fixed=true)` inside `when` and place `assert(not exited, ...)` outside `when`. |
| **`PlanarRope` state selection on moving carriers** | Keep `stateSelect = StateSelect.always` on continuous angle lifts (`wrap[k]`), and avoid setting `StateSelect.always` on all bodies coupled by a rope constraint (leave one dependent joint/body at `StateSelect.default` or `avoid` so Pantelides can eliminate it cleanly). |
| **`PlanarRope` same-plane admissibility & exemptions** | By default all pulleys share `pulleyPlane = fill(1, nPulleys)` and `PlanarRope` enforces same-plane pulley disk separation and nonincident span-to-pulley clearance. For intentional 2D projections of axially offset/coaxial sheaves, assign distinct `pulleyPlane` IDs (e.g., `pulleyPlane = {1, 2}`). When `frame_start` or `frame_end` attaches directly to a nonincident pulley's hub (e.g., `ThreeMovablePulley`), set `startMountPulley = k` or `endMountPulley = k` to exempt only that endpoint span against pulley `k`. |
| **Auto-`L0` vs. fixed-length (`L_fixed`) sweeps** | Under default `useInitialLength = true`, warm `-override` / `resimulate` changes to `R[k]` or initial positions keep the `t = 0` pose fixed and recompute `L0`. To keep material rope length constant across sweeps, set `useInitialLength = false`, specify `L_fixed`, and leave one coupled position coordinate `fixed = false` with a close `start` guess. |
| **`Advanced.Shape` box placement** | For an unrotated `Shape(shapeType = "box")` (`lengthDirection = {1,0,0}`, `widthDirection = {0,1,0}`), `r` is the center of the left face (`x_min`, `y_center`, `z_center`). Its top face is **`r[2] + width / 2`** — so to hang a box from `yTop`, set `r = {x - length/2, yTop - width/2, 0}`. |

---

## 3. Verification Discipline (Right-Sized, Fail-Closed)

- **Every new physical component or non-trivial model:** Verify against an independent analytical or numerical oracle (energy conservation, momentum conservation, constraint residual, reaction signs, and `animate = false` physical invariance).
- **Domain admissibility:** Never trust `LOG_SUCCESS` alone. Assert positive tension (`T > 0`) for taut ropes, positive normal (`N > 0`) and static friction reserve (`mu_s * N >= |f|`) for rolling/resting contacts, and explicit termination/refusal at finite-surface edges or wrap boundaries.
- **No unnecessary infrastructure:** Keep verification scripts lightweight and problem-local; do not build JSON schemas, custom solvers, or desktop UI automation.
